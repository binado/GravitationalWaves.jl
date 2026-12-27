"""
    DynamicsSurrogate(params, settings, t, fits, omega_ref_max)

Dynamics surrogate of the precessing models: it evolves the 11-variable state
`y = (q0, qx, qy, qz, ϕ, χA…, χB…)` (coprecessing-frame quaternion, orbital phase and the two
spin vectors in the coprecessing frame). `fits` holds nine parametric fits per node of the time
grid `t`, in the order `Ω⁰`, `Ω¹` (the coorbital-frame orbital angular velocity components), `ω`,
`χ̇A` (3), `χ̇B` (3).
"""
struct DynamicsSurrogate{P}
    params::P
    settings::FitSettings
    t::Vector{Float64}
    fits::FitSet
    omega_ref_max::Float64

    function DynamicsSurrogate(
        params::P,
        settings::FitSettings,
        t::Vector{Float64},
        fits::FitSet,
        omega_ref_max::Real,
    ) where {P}
        length(fits) == 9 * length(t) ||
            throw(DimensionMismatch("expected nine fits per node"))
        return new{P}(params, settings, t, fits, omega_ref_max)
    end
end

"Times at which [`dynamics`](@ref) samples the state: the nodes of the model."
output_times(s::DynamicsSurrogate) = s.t

const State = SVector{11}

# Common element type of a tuple or array. `eltype` of a tuple mixing, say, dual numbers and plain
# floats is an abstract union, which would make the state type abstract and slow by orders of
# magnitude, so promote the element types instead.
element_type(x::Tuple) = mapreduce(typeof, promote_type, x)
element_type(x::AbstractArray) = eltype(x)

# Fit inputs: q and the spins rotated into the coorbital frame by the orbital phase.
@inline function ds_fit_x(q, y)
    sp = sin(y[5])
    cp = cos(y[5])
    return (
        q,
        y[6] * cp + y[7] * sp,
        -1 * y[6] * sp + y[7] * cp,
        y[8],
        y[9] * cp + y[10] * sp,
        -1 * y[9] * sp + y[10] * cp,
        y[11],
    )
end

# Fit parameters and filled power table at the state `y`.
@inline function ds_fit_powers!(powers, s::DynamicsSurrogate, q, y)
    x = ds_fit_x(q, y)
    fp = fit_params(s.params, x[1], (x[2], x[3], x[4]), (x[5], x[6], x[7]))
    return fit_powers!(powers, s.settings, fp)
end

"""
    node_derivative(s, node, q, y, powers)

Time derivative of the state `y` from the fits of the 0-based grid node `node` (the ODE
right-hand side). `powers` is a buffer of length `n_fit_powers(s.settings)`.
"""
function node_derivative(s::DynamicsSurrogate, node::Integer, q, y, powers)
    ds_fit_powers!(powers, s, q, y)
    f = 9 * node
    r1 = s.fits(f + 1, powers)
    r2 = s.fits(f + 2, powers)
    r3 = s.fits(f + 3, powers)
    r4 = s.fits(f + 4, powers)
    r5 = s.fits(f + 5, powers)
    r6 = s.fits(f + 6, powers)
    r7 = s.fits(f + 7, powers)
    r8 = s.fits(f + 8, powers)
    r9 = s.fits(f + 9, powers)
    cp = cos(y[5])
    sp = sin(y[5])
    # Rotate the coorbital-frame quantities to the coprecessing frame.
    ox = r1 * cp - r2 * sp
    oy = r1 * sp + r2 * cp
    return State(
        (-0.5) * y[2] * ox - 0.5 * y[3] * oy,
        (-0.5) * y[4] * oy + 0.5 * y[1] * ox,
        0.5 * y[4] * ox + 0.5 * y[1] * oy,
        0.5 * y[2] * oy - 0.5 * y[3] * ox,
        r3,
        r4 * cp - r5 * sp,
        r4 * sp + r5 * cp,
        r6,
        r7 * cp - r8 * sp,
        r7 * sp + r8 * cp,
        r9,
    )
end

"Orbital frequency `ω` of the fits of 0-based node `node` at the state `y`."
function node_omega(s::DynamicsSurrogate, node::Integer, q, y, powers)
    ds_fit_powers!(powers, s, q, y)
    return s.fits(9 * node + 3, powers)
end

# Natural cubic spline through four knots, evaluated at `x`; the data are vectors.
@inline function interp4(t1, t2, t3, t4, u1, u2, u3, u4, x)
    h1 = t2 - t1
    h2 = t3 - t2
    h3 = t4 - t3
    r2 = 6 * ((u3 - u2) / h2 - (u2 - u1) / h1)
    r3 = 6 * ((u4 - u3) / h3 - (u3 - u2) / h2)
    a22 = 2 * (h1 + h2)
    a33 = 2 * (h2 + h3)
    det = a22 * a33 - h2 * h2
    m2 = (r2 * a33 - h2 * r3) / det
    m3 = (a22 * r3 - h2 * r2) / det
    z = zero(m2)
    return if x >= t3
        cubic_segment(t3, t4, u3, u4, m3, z, x)
    elseif x >= t2
        cubic_segment(t2, t3, u2, u3, m2, m3, x)
    else
        cubic_segment(t1, t2, u1, u2, z, m2, x)
    end
end

# Cubic through the segment [tlo, thi] with end values `ulo`, `uhi` and second derivatives `mlo`, `mhi`.
@inline function cubic_segment(tlo, thi, ulo, uhi, mlo, mhi, x)
    h = thi - tlo
    a = (thi - x) / h
    b = (x - tlo) / h
    return a * ulo + b * uhi + ((a^3 - a) * mlo + (b^3 - b) * mhi) * (h^2 / 6)
end

"""
    time_derivative(s, t, q, y, powers)

State derivative at an arbitrary time `t` in the node range: the derivatives at the four
nearest nodes (all evaluated at `y`) interpolated with a natural cubic spline, as in
`gwsurrogate`.
"""
function time_derivative(s::DynamicsSurrogate, t, q, y, powers)
    tn = s.t
    n = length(tn)
    i0 = 1
    best = abs(tn[1] - t)
    for i in 2:n
        d = abs(tn[i] - t)
        if d < best
            best = d
            i0 = i
        end
    end
    imin = ifelse(t > tn[i0], i0 - 1, i0 - 2)
    imin = min(max(1, imin), n - 3)
    d1 = node_derivative(s, imin - 1, q, y, powers)
    d2 = node_derivative(s, imin, q, y, powers)
    d3 = node_derivative(s, imin + 1, q, y, powers)
    d4 = node_derivative(s, imin + 2, q, y, powers)
    return interp4(tn[imin], tn[imin + 1], tn[imin + 2], tn[imin + 3], d1, d2, d3, d4, t)
end

"""
    normalize_state(y, normA, normB)

Renormalize the quaternion to unit length and the spin vectors to the magnitudes `normA` and
`normB` of the initial spins. Zero spins are left unchanged ([`rescale_to_norm`](@ref)).
"""
@inline function normalize_state(y, normA, normB)
    quat_norm = sqrt(y[1] * y[1] + y[2] * y[2] + y[3] * y[3] + y[4] * y[4])
    cA = rescale_to_norm((y[6], y[7], y[8]), normA)
    cB = rescale_to_norm((y[9], y[10], y[11]), normB)
    return State(
        y[1] / quat_norm,
        y[2] / quat_norm,
        y[3] / quat_norm,
        y[4] / quat_norm,
        y[5],
        cA[1],
        cA[2],
        cA[3],
        cB[1],
        cB[2],
        cB[3],
    )
end

# Component of `v` orthogonal to `axis` (`v` itself when `axis` is zero).
@inline function reject(v, axis)
    s = sum(abs2, axis)
    return v - axis * (sum(v .* axis) / ifelse(s > zero(s), s, one(s)))
end

const SPIN_A = SVector(6, 7, 8)
const SPIN_B = SVector(9, 10, 11)

# The fitted spin derivatives do not conserve the spin magnitudes. Without the component along the
# spins they do, which the fits need: they are only trained for the magnitudes of the binary.
@inline function conserve_spins(dy, y)
    dA = reject(dy[SPIN_A], y[SPIN_A])
    dB = reject(dy[SPIN_B], y[SPIN_B])
    return State(dy[1], dy[2], dy[3], dy[4], dy[5], dA..., dB...)
end

# Right-hand side for the solver. At a node, the fits of that node are the derivative.
function equations_of_motion(u, p, t)
    (; s, q, normA, normB, powers) = p
    y = normalize_state(u, normA, normB)
    i = searchsortedfirst(s.t, t)
    dy = i <= lastindex(s.t) && s.t[i] == t ?
        node_derivative(s, i - 1, q, y, powers) :
        time_derivative(s, t, q, y, powers)
    return conserve_spins(dy, y)
end

# States at the nodes from `start` to `stop`, in that order. The steps end at the nodes: the solver
# reuses the derivatives of the previous ones, so only its first steps evaluate the fits elsewhere.
function evolve_nodes(p, y0::State{T}, start, stop) where {T}
    start == stop && return [y0]
    t = p.s.t
    solution = solve(
        ODEProblem{false}(equations_of_motion, y0, (t[start], t[stop]), p),
        VCABM4();
        adaptive = false,
        dt = t[stop] - t[start],
        tstops = t[range(start, stop; step = cmp(stop, start))],
        dense = false,
    )
    return solution.u::Vector{State{T}}
end

"""
    evolve(s, x, i) -> Matrix

States at all nodes (one per column) of the binary `x = (q, y...)`, where `y` is the state at node `i`.
Reverse-mode backends take its derivatives from [`evolve_jacobian`](@ref).
"""
function evolve(s::DynamicsSurrogate, x::AbstractVector{T}, i::Integer) where {T}
    y0 = State{T}(ntuple(k -> x[k + 1], Val(11)))
    normA = guarded_sqrt(sum(abs2, y0[SPIN_A]))
    normB = guarded_sqrt(sum(abs2, y0[SPIN_B]))
    powers = Vector{T}(undef, n_fit_powers(s.settings))
    p = (; s, q = x[1], normA, normB, powers)
    before = evolve_nodes(p, y0, i, firstindex(s.t))
    after = evolve_nodes(p, y0, i, lastindex(s.t))
    states = vcat(reverse(before), after[2:end])
    return stack(normalize_state(y, normA, normB) for y in states)
end

"""
    evolve_jacobian(s, x, i) -> (states, jacobian)

[`evolve`](@ref) and the derivatives of `vec(states)` with respect to `x`. The evolution depends on these
twelve numbers only, so one forward pass gives all of them.
"""
function evolve_jacobian(s::DynamicsSurrogate, x::Vector{Float64}, i::Integer)
    seeded = [
        ForwardDiff.Dual{typeof(evolve)}(x[k], ntuple(j -> Float64(j == k), Val(12)))
        for k in eachindex(x)
    ]
    states = evolve(s, seeded, i)
    jacobian = [ForwardDiff.partials(v, j) for v in vec(states), j in 1:12]
    return ForwardDiff.value.(states), jacobian
end

# Rotate the (x, y) components of a spin about z by `phase` (`rotate_spin`).
@inline function rotate_spin(chi, phase)
    sp = sin(phase)
    cp = cos(phase)
    return (chi[1] * cp + chi[2] * sp, chi[2] * cp - chi[1] * sp, chi[3])
end

function initial_state(q, chiA0, chiB0, init_orbphase, init_quat, extra...)
    a = rotate_spin(chiA0, -init_orbphase)
    b = rotate_spin(chiB0, -init_orbphase)
    T = promote_type(
        typeof(q),
        element_type(a),
        element_type(b),
        typeof(init_orbphase),
        element_type(init_quat),
        map(typeof, extra)...,
        Float64,
    )
    return State{T}(
        init_quat[1],
        init_quat[2],
        init_quat[3],
        init_quat[4],
        init_orbphase,
        a...,
        b...,
    )
end

"""
    t_ref_from_omega(s, omega_ref, q, chiA0, chiB0; init_orbphase = 0, init_quat = (1, 0, 0, 0))

Reference time at which the orbital frequency of the given state reaches `omega_ref`. The frequency
is a natural cubic spline through the nodes, so the time has continuous first derivatives.
"""
function t_ref_from_omega(
    s::DynamicsSurrogate,
    omega_ref,
    q,
    chiA0,
    chiB0;
    init_orbphase = 0.0,
    init_quat = (1.0, 0.0, 0.0, 0.0),
)
    omega_ref <= s.omega_ref_max ||
        throw(ArgumentError(
            "omega_ref = $omega_ref exceeds the model limit $(s.omega_ref_max)",
        ))
    y = initial_state(q, chiA0, chiB0, init_orbphase, init_quat)
    powers = Vector{eltype(y)}(undef, n_fit_powers(s.settings))
    ds_fit_powers!(powers, s, q, y)
    omega = [s.fits(9 * (i - 1) + 3, powers) for i in eachindex(s.t)]
    omega_ref >= omega[1] ||
        throw(ArgumentError("omega_ref = $omega_ref is below omega_0 = $(omega[1])"))
    i = findfirst(>(omega_ref), omega)
    i === nothing && throw(ArgumentError("the orbit does not reach omega_ref = $omega_ref"))
    # Newton steps from the linear interpolation between the nodes around the crossing. Their number is
    # fixed so that the last ones carry the derivatives of the root.
    spline = NaturalCubicSpline(s.t, omega)
    slope = (omega[i] - omega[i - 1]) / (s.t[i] - s.t[i - 1])
    t = s.t[i - 1] + (omega_ref - omega[i - 1]) / slope
    for _ in 1:6
        t -= (spline(t) - omega_ref) / derivative(spline, t)
    end
    return t
end

# One explicit midpoint step of size `h` from the time `t`.
function midpoint_step(s::DynamicsSurrogate, t, h, q, y, powers)
    half = y + h / 2 * conserve_spins(time_derivative(s, t, q, y, powers), y)
    return y + h * conserve_spins(time_derivative(s, t + h / 2, q, half, powers), half)
end

"""
    dynamics(s, q, chiA0, chiB0; init_quat = (1, 0, 0, 0), init_orbphase = 0, t_ref = nothing)

Evolve the dynamics surrogate from the initial conditions at the reference time `t_ref`
(default: the first node). `chiA0`, `chiB0` are the spin 3-vectors in the LAL source frame at
the reference epoch. Returns a named tuple `(t, quat, orbphase, chiA, chiB)` sampled at
the times `t = `[`output_times`](@ref): `quat` is `(n, 4)`, the spins are `(n, 3)` in the coprecessing frame.

The nodes are the steps of a variable-step Adams–Bashforth–Moulton solver. If `t_ref` is not a node, one
midpoint step to the nearest node is taken first. The spin magnitudes are conserved.

The nodes are too coarse to integrate from the ringdown back through the merger: a `t_ref` after the
merger gives phase errors of up to about half a radian in the inspiral.
"""
function dynamics(
    s::DynamicsSurrogate,
    q,
    chiA0,
    chiB0;
    init_quat = (1.0, 0.0, 0.0, 0.0),
    init_orbphase = 0.0,
    t_ref = nothing,
)
    y = initial_state(q, chiA0, chiB0, init_orbphase, init_quat, something(t_ref, 0.0))
    normA = guarded_sqrt(sum(abs2, y[SPIN_A]))
    normB = guarded_sqrt(sum(abs2, y[SPIN_B]))
    max(normA, normB) <= 1.001 ||
        throw(ArgumentError("spin magnitude $(max(normA, normB)) exceeds 1"))
    y = normalize_state(y, normA, normB)
    i = firstindex(s.t)
    if t_ref !== nothing
        s.t[1] <= t_ref <= s.t[end] || throw(ArgumentError("t_ref outside the time domain"))
        i = argmin(abs.(s.t .- t_ref))
        powers = Vector{eltype(y)}(undef, n_fit_powers(s.settings))
        y = midpoint_step(s, t_ref, s.t[i] - t_ref, q, y, powers)
        y = normalize_state(y, normA, normB)
    end
    states = evolve(s, vcat(q, collect(y)), i)
    return (
        t = output_times(s),
        quat = permutedims(states[1:4, :]),
        orbphase = states[5, :],
        chiA = permutedims(states[6:8, :]),
        chiB = permutedims(states[9:11, :]),
    )
end
