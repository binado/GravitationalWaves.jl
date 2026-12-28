# SPDX-License-Identifier: GPL-3.0-or-later
# Equations of motion, initial conditions and stopping rule of pySEOBNR 0.3.7; see ../NOTICE.md.

# The state is (r, φ, pr, L) in units of the total mass and of the reduced mass.
function equations_of_motion(u, p, t)
    r, _, pr, L = u
    (; H, modes) = p
    dHdr, dHdpr, omega = hamiltonian_gradient(H, SVector(r, pr, L))
    omega_circular = circular_frequency(H, r, L)
    energy = H.nu * H(r, pr, L)
    Fr, Fphi = radiation_reaction(modes, H.nu, pr, L, omega, omega_circular, energy)
    xi = metric(H, r).xi
    return SVector(xi * dHdpr, omega, -xi * dHdr + Fr, Fphi)
end

# Circular orbit with a given frequency: dH/dL equals it and dH/dr vanishes.
function circular_residual(u, p)
    r, L = u
    dHdr, _, omega = hamiltonian_gradient(p.H, SVector(r, zero(r), L))
    return SVector(omega - p.omega, dHdr)
end

# Radial velocity minus the one that follows the circular orbits as the angular momentum is lost.
function inspiral_residual(pr, p)
    (; H, modes, r, L) = p
    dHdr_r, _, dHdL_r = gradient_rate(H, SVector(r, pr, L), SVector(1, 0, 0))
    dLdr = -dHdr_r / dHdL_r
    rdot, _, _, Ldot = equations_of_motion(SVector(r, zero(r), pr, L), (; H, modes), 0.0)
    return Ldot / dLdr - rdot
end

# Root in `u` of `f(u, p)`. The search uses plain values. The final Newton step leaves the root in
# place and gives it the first derivatives of `p`.
function newton_root(f, guess, p)
    fixed = map(primal, p)
    solution = solve(
        NonlinearProblem{false}(f, guess, fixed),
        NewtonRaphson();
        abstol = 1.0e-13,
        reltol = 1.0e-13,
    )
    SciMLBase.successful_retcode(solution) ||
        error("EOB initial conditions did not converge: $(solution.retcode)")
    u = solution.u
    return u - slope(Base.Fix2(f, fixed), u) \ f(u, p)
end
slope(f, u::Real) = ForwardDiff.derivative(f, u)
slope(f, u::SVector) = ForwardDiff.jacobian(f, u)

function circular_orbit(H, omega)
    r_newton = primal(omega)^(-2 / 3)
    guess = SVector(r_newton, sqrt(r_newton))
    return newton_root(circular_residual, guess, (; H, omega))
end

function initial_state(H, modes, omega)
    r, L = circular_orbit(H, omega)
    # Solved after the circular orbit: together, some Newton steps leave the physical range.
    pr = newton_root(inspiral_residual, 0.0, (; H, modes, r, L))
    return SVector(r, zero(r), pr, L)
end

# Positive during the inspiral and plunge. The evolution ends at the first zero below r = 6: at `r_stop`,
# at a maximum of the orbital frequency or of |pr|, or where the orbit turns around.
function plunge_margin(u, p)
    (; H, r_stop) = p
    r, _, pr, L = u
    r > 6 && return one(r)
    du = equations_of_motion(u, p, 0.0)
    omega_rate = gradient_rate(H, SVector(r, pr, L), du[SVector(1, 3, 4)])[3]
    margin = min(r - r_stop, omega_rate, -du[1], -du[3])
    return r < 3 ? min(margin, 1 - circular_frequency(H, r, L)) : margin
end
plunge_margin(u, t, integrator) = plunge_margin(u, integrator.p)

radius_excess(u, p) = u[1] - p.r
function frequency_excess(u, p)
    r, _, pr, L = u
    return orbital_frequency(p.H, r, pr, L) - p.omega
end

# Event function `f(u, p)` along the solution, without derivatives.
struct PrimalEvent{F, S}
    f::F
    solution::S
end
(e::PrimalEvent)(t, p) = primal(e.f(e.solution(t), p))

# Root in time of `f(solution(t), p)`, bracketed by `span`.
function crossing_time(f, solution, span, p)
    root = solve(IntervalNonlinearProblem(PrimalEvent(f, solution), span, p), ITP())
    return newton_step(f, solution, root.u, p)
end

# Final Newton step at the root `t`, which leaves it in place and gives it the derivatives of `p` and
# of the solution. The slope needs no derivatives, since it multiplies a residual that vanishes.
function newton_step(f, solution, t, p)
    u = solution(t)
    return t - f(u, p) / time_slope(f, primal(u), primal(p))
end

# The function `f(u, p)` as `u` moves away with constant velocity.
struct Displaced{F, U, P}
    f::F
    u::U
    velocity::U
    p::P
end
(d::Displaced)(t) = d.f(d.u + t * d.velocity, d.p)

function time_slope(f, u, p)
    return ForwardDiff.derivative(Displaced(f, u, equations_of_motion(u, p, 0.0), p), 0.0)
end

"""
    evolve(m1, m2, chi1, chi2, g::SEOBNRv5HM)

The inspiral and plunge from the starting frequency of `g`, in units of the total mass. Returns the
binary, its Hamiltonian and multipoles, the postadiabatic `inspiral` or `nothing`, the `solution` of the
equations of motion after it, the time `t_attach` where the merger-ringdown is attached and the
orbital phase `phi_ref` at the reference frequency.
"""
function evolve(m1, m2, chi1, chi2, g)
    binary = AlignedBinary(m1, m2, chi1, chi2)
    H = AlignedHamiltonian(binary)
    modes = multipoles(binary)
    frequency_unit = π * (m1 + m2) * MTSUN_SI
    omega_ref = frequency_unit * g.fref
    # Upstream starts no closer than r = 10.
    omega_start = min(frequency_unit * g.fmin, 10^(-3 / 2))
    r_isco = isco_radius(final_spin(binary))
    inspiral = g.postadiabatic ?
        postadiabatic_inspiral(H, modes, omega_start, switch_radius(binary, r_isco)) :
        nothing
    t0, u0 = isnothing(inspiral) ?
        (0.0, initial_state(H, modes, omega_start)) :
        fixed_time_state(inspiral, -1.0)

    delay = attachment_delay(binary)
    r_stop = delay > 0 ? 0.98 * r_isco : oftype(r_isco, 1.4)
    # Twice the Newtonian time to coalescence.
    duration = 10 / 256 / primal(H.nu) * primal(omega_start)^(-8 / 3)
    solution = solve(
        ODEProblem{false}(
            equations_of_motion,
            u0,
            (t0, t0 + duration),
            (; H, modes, r_stop),
        ),
        Vern7();
        reltol = g.reltol,
        abstol = g.abstol,
        callback = ContinuousCallback(plunge_margin, terminate!;
            # Look for a sign change only between the ends of a step.
            interp_points = 0,
            save_positions = (false, false),
        ),
        maxiters = 10^7,
    )
    solution.retcode == SciMLBase.ReturnCode.Terminated ||
        error("EOB evolution did not reach the plunge: $(solution.retcode)")

    # The derivatives of the time found by the callback are only good to about 1e-5.
    p = (; H, modes, r_stop, r = r_isco, omega = omega_ref)
    t_end = newton_step(plunge_margin, solution, primal(solution.t[end]), p)
    # Like upstream, fall back to the end where the evolution stops before the remnant's ISCO or
    # before the attachment.
    t_isco = PrimalEvent(radius_excess, solution)(primal(t_end), p) < 0 ?
        crossing_time(radius_excess, solution, (t0, primal(t_end)), p) :
        t_end
    t_attach = min(t_isco - delay, t_end)

    phi_ref = if omega_start < omega_ref
        PrimalEvent(frequency_excess, solution)(primal(t_attach), p) > 0 ||
            throw(ArgumentError("`fref` lies above the highest frequency of the inspiral"))
        if PrimalEvent(frequency_excess, solution)(t0, p) < 0
            solution(crossing_time(
                frequency_excess,
                solution,
                (t0, primal(t_attach)),
                p,
            ))[2]
        else
            crossing_phase(inspiral, p)
        end
    else
        zero(r_isco)
    end
    return (; binary, H, modes, inspiral, solution, t_attach, phi_ref)
end
