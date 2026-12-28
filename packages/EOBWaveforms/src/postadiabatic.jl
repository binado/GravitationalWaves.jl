# SPDX-License-Identifier: GPL-3.0-or-later
# Postadiabatic inspiral, after pySEOBNR 0.3.7 and arXiv:2105.06983; see ../NOTICE.md.

# Far from the merger the orbit shrinks slowly, and L and pr follow from r alone: circular orbits first,
# then corrections for the loss of angular momentum and energy. They are smooth functions of log(r), held
# here at Chebyshev points `x` from 1 (the start) to -1 (the switch to the numerical integration).
const POSTADIABATIC_ORDER = 8

# Every differentiation amplifies roundoff by the square of the number of points, so take no more than
# the range of log(r) needs.
function chebyshev_points(r_start, r_switch)
    n = ceil(Int, 8 + 7 * log(r_start / r_switch))
    return [cospi(k / n) for k in 0:n]
end

barycentric_weights(points) = [
    (-1.0)^k * (abs(x) == 1 ? 0.5 : 1.0)
    for (k, x) in pairs(points)
]

function differentiation_matrix(x)
    w = barycentric_weights(x)
    D = [
        xi == xj ? 0.0 : wj / wi / (xi - xj)
        for (xi, wi) in zip(x, w), (xj, wj) in zip(x, w)
    ]
    return D - Diagonal(vec(sum(D; dims = 2)))
end

# Integral from the first point of a function with the values `rate`: solves D f = rate with f = 0 there.
function integrate_from_start(D, rate)
    inner = 2:lastindex(rate)
    return vcat(zero(eltype(rate)), D[inner, inner] \ rate[inner])
end

function interpolate(x, points, values)
    exact = findfirst(==(x), points)
    isnothing(exact) || return values[exact]
    c = barycentric_weights(points) ./ (x .- points)
    return sum(c .* values) / sum(c)
end

# The times, states and velocities at the Chebyshev points.
struct PostadiabaticInspiral{T <: Real}
    points::Vector{Float64}
    times::Vector{T}
    states::Vector{SVector{4, T}}
    velocities::Vector{SVector{4, T}}
end
(inspiral::PostadiabaticInspiral)(x) = interpolate(x, inspiral.points, inspiral.states)

function PostadiabaticInspiral(H, modes, r_start, r_switch, order = POSTADIABATIC_ORDER)
    points = chebyshev_points(primal(r_start), primal(r_switch))
    D = differentiation_matrix(points)
    half_width = log(r_start / r_switch) / 2
    r = r_start .* exp.(half_width .* (points .- 1))
    L = [circular_momentum(H, s) for s in r]
    pr = zero(L)
    scale = 1 ./ (half_width .* r) # dx/dr
    # Each order corrects either pr or L, with a Newton step whose slope leaves out the radiation reaction.
    for k in 1:order
        if isodd(k)
            pr = radial_correction.(Ref(H), Ref(modes), r, pr, L, scale .* (D * L))
        else
            L = angular_correction.(Ref(H), Ref(modes), r, pr, L, scale .* (D * pr))
        end
    end
    velocities = equations_of_motion.(SVector.(r, zero(r), pr, L), Ref((; H, modes)), 0.0)
    slowness = 1 ./ (scale .* first.(velocities)) # dt/dx
    times = integrate_from_start(D, slowness)
    phases = integrate_from_start(D, slowness .* getindex.(velocities, 2))
    return PostadiabaticInspiral(points, times, SVector.(r, phases, pr, L), velocities)
end

function circular_momentum(H, r)
    return newton_root(circular_force, sqrt(primal(r)), (; H, r))
end
circular_force(L, p) = hamiltonian_gradient(p.H, SVector(p.r, zero(p.r), L))[1]

# pr for which the orbit shrinks as fast as the angular momentum L(r) is lost.
function radial_correction(H, modes, r, pr, L, dLdr)
    rdot, _, _, Ldot = equations_of_motion(SVector(r, zero(r), pr, L), (; H, modes), 0.0)
    slope = metric(H, r).xi * gradient_rate(H, SVector(r, pr, L), SVector(0, 1, 0))[2]
    return pr + (Ldot / dLdr - rdot) / slope
end

# L for which the radial momentum pr(r) changes as the orbit shrinks.
function angular_correction(H, modes, r, pr, L, dprdr)
    rdot, _, prdot, _ = equations_of_motion(SVector(r, zero(r), pr, L), (; H, modes), 0.0)
    slope = metric(H, r).xi * gradient_rate(H, SVector(r, pr, L), SVector(0, 0, 1))[1]
    return L + (prdot - dprdr * rdot) / slope
end

# The time at `x` as a plain number, and the state at that time. The state has the derivatives at fixed
# time, while those of the inspiral are at fixed `x`.
function fixed_time_state(inspiral, x)
    t = interpolate(x, inspiral.points, inspiral.times)
    velocity = interpolate(x, inspiral.points, inspiral.velocities)
    return primal(t), inspiral(x) + velocity * (primal(t) - t)
end

# Orbital phase at the reference frequency.
function crossing_phase(inspiral, p)
    root = solve(
        IntervalNonlinearProblem(PrimalEvent(frequency_excess, inspiral), (-1.0, 1.0), p),
        ITP(),
    )
    u = inspiral(root.u)
    # The frequency at fixed `x` carries derivatives. Move along the orbit until it does not.
    dt = -frequency_excess(u, p) / time_slope(frequency_excess, primal(u), primal(p))
    return u[2] + dt * orbital_frequency(p.H, u[1], u[3], u[4])
end

# Points `x` between which cubic Hermite interpolation in time loses the same phase everywhere, 1e-6 at
# the default refinement of 2. It follows from the Newtonian phase, r^(5/2) / 32ν before the merger, and
# time, which is proportional to r^4.
function inspiral_points(inspiral, nu, refinement)
    r_start, r_switch = primal.(first.(inspiral.states[[begin, end]]))
    density = (0.016e6 / nu)^(1 / 4) * refinement / 2
    ends = r_start^(5 / 8), r_switch^(5 / 8)
    n = ceil(Int, 8 / 5 * density * (first(ends) - last(ends)))
    r = range(ends...; length = n + 1).^(8 / 5)
    return clamp.(1 .+ 2 .* log.(r ./ r_start) ./ log(r_start / r_switch), -1, 1)
end

# Where the numerical integration starts, and the postadiabatic inspiral before it. That is nothing where
# it would be short. The integration then starts from the postadiabatic state at the frequency `omega`,
# so that the waveform hardly jumps as the parameters cross this limit. Such a start can be close to the
# last stable orbit, where high orders diverge, so take the second order over a short range of radii.
function postadiabatic_start(H, modes, omega, r_switch)
    r_start = first(circular_orbit(H, omega))
    if r_start > 1.15 * r_switch
        inspiral = PostadiabaticInspiral(H, modes, r_start, r_switch)
        return inspiral, fixed_time_state(inspiral, -1.0)...
    end
    start = PostadiabaticInspiral(H, modes, r_start, r_start / 1.02, 2)
    return nothing, fixed_time_state(start, 1.0)...
end

# Like upstream, leave the postadiabatic approximation at r = 10 or further out for large final orbits.
function switch_radius(b::AlignedBinary, r_isco)
    chi_effective = b.X_1 * b.chi_1 + b.X_2 * b.chi_2
    return max(10, (2.7 + chi_effective * (1 - 4 * b.nu)) * r_isco)
end
