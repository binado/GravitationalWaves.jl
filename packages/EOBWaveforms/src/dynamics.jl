# SPDX-License-Identifier: GPL-3.0-or-later
# Equations of motion, initial conditions and stopping rule of pySEOBNR 0.3.7; see ../NOTICE.md.

# The state is (r, φ, pr, L) in units of the total mass and of the reduced mass.
function equations_of_motion(u, p, t)
    r, _, pr, L = u
    (; H, modes) = p
    dHdr, dHdpr, omega = gradient(GRADIENT, H, SVector(r, pr, L))
    omega_circular = circular_frequency(H, r, L)
    energy = H.nu * H(r, pr, L)
    Fr, Fphi = radiation_reaction(modes, H.nu, pr, L, omega, omega_circular, energy)
    xi = metric(H, r).xi
    return SVector(xi * dHdpr, omega, -xi * dHdr + Fr, Fphi)
end

# Circular orbit with a given frequency: dH/dL equals it and dH/dr vanishes.
function circular_residual(u, p)
    r, L = u
    H = AlignedHamiltonian(p[1], p[2], p[3], p[4])
    dHdr, _, omega = gradient(GRADIENT, H, SVector(r, zero(r), L))
    return SVector(omega - p[5], dHdr)
end

# Radial velocity minus the one that follows the circular orbits as the angular momentum is lost.
function inspiral_residual(pr, p)
    r, L = p[6], p[7]
    H = AlignedHamiltonian(p[1], p[2], p[3], p[4])
    curvature = gradient_rate(H, SVector(r, pr, L), SVector(1, 0, 0))
    dLdr = -curvature[1] / curvature[3]
    rates = equations_of_motion(
        SVector(r, zero(r), pr, L),
        (; H, modes = multipoles(H)),
        0.0,
    )
    return rates[4] / dLdr - rates[1]
end

# Root in `u` of `f(u, p)`. The search uses plain values. The final Newton step leaves the root in
# place and gives it the first derivatives of `p`.
function newton_root(f, guess, p)
    solution = solve(
        NonlinearProblem{false}(f, guess, primal.(p)),
        NewtonRaphson();
        abstol = 1.0e-13,
        reltol = 1.0e-13,
    )
    SciMLBase.successful_retcode(solution) ||
        error("EOB initial conditions did not converge: $(solution.retcode)")
    u = solution.u
    return u - slope(Base.Fix2(f, primal.(p)), u) \ f(u, p)
end
slope(f, u::Real) = derivative(OUTER, f, u)
slope(f, u::SVector) = ForwardDiff.jacobian(f, u)

function initial_state(m1, m2, chi1, chi2, omega)
    p = SVector(promote(m1, m2, chi1, chi2, omega)...)
    r_newton = primal(omega)^(-2 / 3)
    r, L = newton_root(circular_residual, SVector(r_newton, sqrt(r_newton)), p)
    pr = newton_root(inspiral_residual, 0.0, SVector(p..., r, L))
    return SVector(r, zero(r), pr, L)
end

# Rates that change sign where the plunge ends: the growth of the orbital frequency and of |pr|.
function frequency_rate(t, p)
    u = p.solution(t)
    return frequency_rate(u, equations_of_motion(u, p, t), p.H)
end
function frequency_rate(u, du, H)
    r, _, pr, L = u
    return gradient_rate(H, SVector(r, pr, L), du[SVector(1, 3, 4)])[3]
end
momentum_rate(t, p) = equations_of_motion(p.solution(t), p, t)[3]

# The evolution stops below r = 6 at the first step past `r_stop`, past a maximum of the orbital
# frequency or of |pr|, or where the orbit turns around.
struct PlungeEnd{T}
    r_stop::T
end
function (stop::PlungeEnd)(u, t, integrator)
    r, _, _, L = u
    r > 6 && return false
    r <= stop.r_stop && return true
    H = integrator.p.H
    du = equations_of_motion(u, integrator.p, t)
    return du[1] > 0 ||
        du[3] > 0 ||
        frequency_rate(u, du, H) <= 0 ||
        (r < 3 && circular_frequency(H, r, L) > 1)
end

# Root in time of `f(t, p)`, bracketed by `span`. The search uses plain values. The final Newton step
# leaves the root in place and gives it the derivatives of `p`.
struct Primal{F}
    f::F
end
(g::Primal)(t, p) = primal(g.f(t, p))

function crossing_time(f, span, p)
    solution = solve(IntervalNonlinearProblem(Primal(f), span, p), ITP())
    t = solution.u
    return t - f(t, p) / derivative(OUTER, Base.Fix2(f, p), t)
end

radius_excess(t, p) = p.solution(t)[1] - p.r
function frequency_excess(t, p)
    r, _, pr, L = p.solution(t)
    return orbital_frequency(p.H, r, pr, L) - p.omega
end

# The last step overshoots the maximum that stopped the evolution. Upstream ends exactly there.
function plunge_end(p)
    t = p.solution.t
    span = (t[end - 1], t[end])
    crosses(f) = f(span[1], p) * f(span[2], p) < 0
    crosses(frequency_rate) && return crossing_time(frequency_rate, span, p)
    crosses(momentum_rate) && return crossing_time(momentum_rate, span, p)
    return zero(p.H.nu) + t[end]
end

# Derivatives do not steer the solver, so waveforms are the same with and without them.
state_norm(u, t) = norm(primal.(u)) / sqrt(length(u))

"""
    evolve(m1, m2, chi1, chi2, g::SEOBNRv5HM)

Integrate the inspiral and plunge from the starting frequency of `g`, in units of the total mass.
Returns the solution, the time `t_attach` where the merger-ringdown is attached and the orbital phase
`phi_ref` at the reference frequency.
"""
function evolve(m1, m2, chi1, chi2, g)
    H = AlignedHamiltonian(m1, m2, chi1, chi2)
    modes = multipoles(H)
    frequency_unit = π * (m1 + m2) * MTSUN_SI
    omega_ref = frequency_unit * g.fref
    # Upstream starts no closer than r = 10.
    omega_start = min(frequency_unit * g.fmin, 10^(-3 / 2))
    u0 = initial_state(m1, m2, chi1, chi2, omega_start)

    r_isco = isco_radius(final_spin(H))
    delay = attachment_delay(H)
    stop = DiscreteCallback(
        PlungeEnd(delay > 0 ? 0.98 * r_isco : oftype(r_isco, 1.4)),
        terminate!;
        save_positions = (false, false),
    )
    # Twice the Newtonian time to coalescence.
    duration = 10 / 256 / primal(H.nu) * primal(omega_start)^(-8 / 3)
    solution = solve(
        ODEProblem{false}(equations_of_motion, u0, (0.0, duration), (; H, modes)),
        Vern7();
        reltol = g.reltol,
        abstol = g.abstol,
        callback = stop,
        internalnorm = state_norm,
        maxiters = 10^7,
    )
    solution.retcode == SciMLBase.ReturnCode.Terminated ||
        error("EOB evolution did not reach the plunge: $(solution.retcode)")

    p = (; solution, H, modes)
    t_end = plunge_end(p)
    # Like upstream, fall back to the end where the evolution stops before the remnant's ISCO or
    # before the attachment.
    t_isco = radius_excess(primal(t_end), (; solution, r = r_isco)) < 0 ?
        crossing_time(radius_excess, (0.0, primal(t_end)), (; solution, r = r_isco)) :
        t_end
    t_attach = min(t_isco - delay, t_end)

    phi_ref = if omega_start < omega_ref
        reference = (; solution, H, omega = omega_ref)
        frequency_excess(primal(t_attach), reference) > 0 ||
            throw(ArgumentError("`fref` lies above the highest frequency of the inspiral"))
        solution(crossing_time(frequency_excess, (0.0, primal(t_attach)), reference))[2]
    else
        zero(r_isco)
    end
    return (; H, modes, solution, t_attach, t_end, phi_ref)
end
