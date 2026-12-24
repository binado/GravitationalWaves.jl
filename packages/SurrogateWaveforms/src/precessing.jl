"""
    PrecessingSurrogate(dynamics, coorbital)

A complete precessing surrogate: the [`DynamicsSurrogate`](@ref) that evolves the coprecessing
frame and the spins, and the [`CoorbitalSurrogate`](@ref) that gives the waveform modes in the
coorbital frame. [`inertial_modes`](@ref) combines them into the inertial-frame modes.
"""
struct PrecessingSurrogate{P}
    dynamics::DynamicsSurrogate{P}
    coorbital::CoorbitalSurrogate{P}
end

"Largest `ell` of the model."
ell_max(s::PrecessingSurrogate) = s.coorbital.ell_max

"""
    PrecessingSurrogate(model::Symbol; download = true) -> PrecessingSurrogate

Load `:NRSur7dq4` or `:NRSur7dq4v2` (see [`data_path`](@ref) for where the data comes from).
"""
function PrecessingSurrogate(model::Symbol; download::Bool = true)
    return PrecessingSurrogate(data_path(model; download), MODEL_FILES[model].params)
end

"""
    PrecessingSurrogate(path, params) -> PrecessingSurrogate

Load the surrogate from the HDF5 file `path` with the fit-parameter convention `params`
([`NRSur7dq4Params`](@ref) or `NRSur7dq4v2Params`).
"""
function PrecessingSurrogate(path::AbstractString, params)
    return PrecessingSurrogate(DynamicsSurrogate(path, params), CoorbitalSurrogate(path, params))
end

# Hamilton product of quaternions (w, x, y, z), `multiplyQuats` in gwsurrogate.
@inline function quat_multiply(a, b)
    return (
        a[1] * b[1] - a[2] * b[2] - a[3] * b[3] - a[4] * b[4],
        a[3] * b[4] - b[3] * a[4] + a[1] * b[2] + b[1] * a[2],
        a[4] * b[2] - b[4] * a[2] + a[1] * b[3] + b[1] * a[3],
        a[2] * b[3] - b[2] * a[3] + a[1] * b[4] + b[1] * a[4],
    )
end

# Rotate the coorbital-frame modes `h` (n_times × n_modes) into the inertial frame:
# h_inertial[ell, m′] = Σ_m D^ell_{m′ m}(R) h[ell, m] with the rotor R of each time.
function rotate_modes(h::AbstractMatrix, quat, ell_max::Integer)
    out = zeros(promote_type(eltype(h), eltype(quat)), size(h))
    return rotate_into!(out, h, quat, ell_max)
end

# Same, but reuses `h` for the result when its element type can hold it (otherwise it allocates), so
# `h` must not be used afterwards. Use the returned array.
function rotate_modes!(h::AbstractMatrix, quat, ell_max::Integer)
    promote_type(eltype(h), eltype(quat)) === eltype(h) || return rotate_modes(
        h,
        quat,
        ell_max,
    )
    return rotate_into!(h, h, quat, ell_max)
end

# Couple spin (n-1)/2 to spin 1/2, whose matrix is [a conj(b); -b conj(a)].
# With zero-based row i and column j, remove one of the n-i spin-down factors:
# sqrt(n-i) D[i,j] = sqrt(n-j) a prev[i,j] + sqrt(j) conj(b) prev[i,j-1].
# For i <= n/2 the denominator stays away from zero. Reflect the other rows
# by D[n-i,n-j] = (-1)^(i-j) conj(D[i,j]).
const SPIN_ROOTS = sqrt.(ntuple(identity, 10))

function advance_wigner!(D, prev, n, a, b)
    for i in 0:(n ÷ 2)
        u = a / SPIN_ROOTS[n - i]
        v = conj(b) / SPIN_ROOTS[n - i]
        D[i + 1, 1] = SPIN_ROOTS[n] * u * prev[i + 1, 1]
        for j in 1:(n - 1)
            D[i + 1, j + 1] = SPIN_ROOTS[n - j] * u * prev[i + 1, j + 1] +
                SPIN_ROOTS[j] * v * prev[i + 1, j]
        end
        D[i + 1, n + 1] = SPIN_ROOTS[n] * v * prev[i + 1, n]
        if 2i < n
            for j in 0:n
                d = conj(D[i + 1, j + 1])
                D[n - i + 1, n - j + 1] = iseven(i - j) ? d : -d
            end
        end
    end
    return nothing
end

function rotate_into!(out, h, quat, ell_max::Integer)
    2 <= ell_max <= 5 || throw(ArgumentError("ell_max must be in 2:5"))
    width = 2ell_max + 1
    D = Matrix{complex(eltype(quat))}(undef, width, width)
    half = similar(D)
    block = Vector{eltype(out)}(undef, width)
    for k in axes(h, 1)
        a = complex(quat[k, 1], quat[k, 4])
        b = complex(quat[k, 3], quat[k, 2])
        D[1, 1] = one(a)
        for l in 1:ell_max
            advance_wigner!(half, D, 2l - 1, a, b)
            advance_wigner!(D, half, 2l, a, b)
            l == 1 && continue
            # Read the whole block before overwriting any modes when out === h.
            first = mode_column(l, -l)
            for i in 1:(2l + 1)
                acc = zero(eltype(out))
                for j in 1:(2l + 1)
                    acc += D[i, j] * h[k, first + j - 1]
                end
                block[i] = acc
            end
            for i in 1:(2l + 1)
                out[k, first + i - 1] = block[i]
            end
        end
    end
    return out
end

"""
    inertial_modes(s, q, chiA0, chiB0; kwargs...) -> (t, modes)

Inertial-frame waveform modes `h_{ℓm}(t)` of the precessing surrogate in dimensionless units
(`G = c = M = 1`, `M` the total mass). `chiA0`, `chiB0` are the spin 3-vectors of the heavier and
lighter black hole at the reference epoch in the LAL source frame (`z` along the orbital angular
momentum, `x` from the lighter to the heavier hole). `modes` is complex `(n_times, n_modes)` with
columns `(2, -2), …, (2, 2), (3, -3), …` up to `ell_max`.

The reference epoch is set either by `t_ref` (preferred when differentiating) or by the
reference orbital frequency `f_ref` (in cycles/M, the orbital frequency `ω = π f_ref`), see
[`t_ref_from_omega`](@ref); without either the first node is used. The waveform starts at the time
where `ω = π f_low` when `f_low > 0`.

The output grid is the sparse model grid by default, a uniform grid of step `dt` starting at the
start time, or the explicit `times` (which must not start before the `f_low` start time). Specify at most one of `dt`, `times`; `init_orbphase` and
`init_quat` give the orbital phase and the coprecessing-to-inertial rotation at the reference epoch.
"""
function inertial_modes(
    s::PrecessingSurrogate,
    q,
    chiA0,
    chiB0;
    ell_max::Integer = SurrogateWaveforms.ell_max(s),
    f_ref = nothing,
    f_low = nothing,
    t_ref = nothing,
    dt = nothing,
    times = nothing,
    init_orbphase = 0.0,
    init_quat = (1.0, 0.0, 0.0, 0.0),
)
    2 <= ell_max <= SurrogateWaveforms.ell_max(s) ||
        throw(ArgumentError("ell_max must be in 2:$(SurrogateWaveforms.ell_max(s))"))
    (dt === nothing || times === nothing) ||
        throw(ArgumentError("specify at most one of dt and times"))
    use_f_ref = f_ref !== nothing && f_ref != 0
    (t_ref === nothing || !use_f_ref) ||
        throw(ArgumentError("specify at most one of t_ref and f_ref"))
    dyn = s.dynamics
    coorb = s.coorbital
    t_coorb = coorb.t

    chiA_norm = guarded_sqrt(chiA0[1]^2 + chiA0[2]^2 + chiA0[3]^2)
    chiB_norm = guarded_sqrt(chiB0[1]^2 + chiB0[2]^2 + chiB0[3]^2)

    omega_ref = use_f_ref ? π * f_ref : nothing
    if omega_ref !== nothing
        t_ref = t_ref_from_omega(dyn, omega_ref, q, chiA0, chiB0; init_orbphase, init_quat)
    end
    t_low = nothing
    if f_low !== nothing && f_low != 0
        omega_low = π * f_low
        t_low = if omega_ref !== nothing && abs(omega_low - omega_ref) < 1.0e-10
            t_ref
        else
            t_ref_from_omega(dyn, omega_low, q, chiA0, chiB0; init_orbphase, init_quat)
        end
    end

    d = dynamics(dyn, q, chiA0, chiB0; init_quat, init_orbphase, t_ref)

    # Interpolate to the coorbital time grid, where the coorbital spins oscillate faster than the
    # coprecessing ones, and rebuild the frame quantities. All columns share the knots, so they go
    # through one call: spins A and B, orbital phase, quaternion.
    resampled = spline_columns(t_coorb, dyn.tds, hcat(d.chiA, d.chiB, d.orbphase, d.quat))
    chiA_copr = view(resampled, :, 1:3)
    chiB_copr = view(resampled, :, 4:6)
    orbphase = view(resampled, :, 7)
    quat = view(resampled, :, 8:11)
    n = length(t_coorb)
    for k in 1:n
        a = rescale_to_norm((chiA_copr[k, 1], chiA_copr[k, 2], chiA_copr[k, 3]), chiA_norm)
        b = rescale_to_norm((chiB_copr[k, 1], chiB_copr[k, 2], chiB_copr[k, 3]), chiB_norm)
        chiA_copr[k, :] .= a
        chiB_copr[k, :] .= b
    end
    for k in 1:n
        nq = sqrt(quat[k, 1]^2 + quat[k, 2]^2 + quat[k, 3]^2 + quat[k, 4]^2)
        quat[k, 1] /= nq
        quat[k, 2] /= nq
        quat[k, 3] /= nq
        quat[k, 4] /= nq
    end

    # Spins in the coorbital frame: rotate about z by the orbital phase.
    T = promote_type(eltype(chiA_copr), eltype(chiB_copr))
    chiA_coorb = Matrix{T}(undef, n, 3)
    chiB_coorb = Matrix{T}(undef, n, 3)
    qfull = Matrix{T}(undef, n, 4)
    for k in 1:n
        sp = sin(orbphase[k])
        cp = cos(orbphase[k])
        chiA_coorb[k, 1] = chiA_copr[k, 1] * cp + chiA_copr[k, 2] * sp
        chiA_coorb[k, 2] = chiA_copr[k, 2] * cp - chiA_copr[k, 1] * sp
        chiA_coorb[k, 3] = chiA_copr[k, 3]
        chiB_coorb[k, 1] = chiB_copr[k, 1] * cp + chiB_copr[k, 2] * sp
        chiB_coorb[k, 2] = chiB_copr[k, 2] * cp - chiB_copr[k, 1] * sp
        chiB_coorb[k, 3] = chiB_copr[k, 3]
        # Frame of the orbit: coprecessing frame rotated by the orbital phase about z.
        qr = (cos(orbphase[k] / 2), zero(T), zero(T), sin(orbphase[k] / 2))
        qq = quat_multiply((quat[k, 1], quat[k, 2], quat[k, 3], quat[k, 4]), qr)
        qfull[k, 1], qfull[k, 2], qfull[k, 3], qfull[k, 4] = qq
    end

    h_coorb = coorbital_modes(coorb, q, chiA_coorb, chiB_coorb; ell_max)
    h = rotate_modes!(h_coorb, qfull, ell_max)

    if dt === nothing && times === nothing
        keep = t_low === nothing ? (1:n) : findall(>=(t_low), t_coorb)
        return (t = t_coorb[keep], modes = h[keep, :])
    end
    t_out = if times !== nothing
        collect(times)
    else
        t0 = t_low === nothing ? t_coorb[1] : t_low
        nt = ceil(Int, (t_coorb[end] - t0) / dt)
        t0 .+ dt .* (0:(nt - 1))
    end
    t_out[end] <= t_coorb[end] + 0.01 ||
        throw(ArgumentError("times extend beyond the end of the model"))
    t_out[1] >= t_coorb[1] ||
        throw(ArgumentError("times start before the start of the model"))
    t_low === nothing ||
        t_out[1] >= t_low ||
        throw(ArgumentError("times start before the f_low start time"))
    return (t = t_out, modes = spline_columns(t_out, t_coorb, h))
end

# ₋₂Y_ℓm(θ, ϕ) = sqrt((2ℓ+1)/4π) d^ℓ_{m,2}(θ) e^{imϕ}, matching `gwtools.harmonics.sYlm`.
sylm_m2(l::Integer, m::Integer, θ, ϕ) = AbstractWaveforms.sylm_m2(l, m, θ, ϕ)

"""
    mode_sum(modes, ell_max, inclination, phi_ref) -> Vector

Complex strain `h = h₊ - i h×` from the mode matrix of [`inertial_modes`](@ref), evaluated on the
sky of the reference frame at polar angle `inclination` and azimuth `π/2 - phi_ref` (the LAL
convention).
"""
function mode_sum(modes::AbstractMatrix, ell_max::Integer, inclination, phi_ref)
    labels = Tuple((l, m) for l in 2:ell_max for m in (-l):l)
    phi = oftype(float(phi_ref), π) / 2 - phi_ref
    return AbstractWaveforms.mode_sum(modes, labels, inclination, phi)
end

# Physical constants of gwtools (SI): solar mass in seconds, speed of light and the parsec.
const MSUN_IN_SECONDS = 4.925491025543576e-6
const SPEED_OF_LIGHT = 299792458.0
const PARSEC = 3.085677581491367e+16

"""
    PrecessingGenerator(surrogate; reference_frequency, minimum_frequency = 0, ell_max,
                        extrapolate = false)

Time-domain waveform generator around a [`PrecessingSurrogate`](@ref): the settings that are
fixed across draws. `reference_frequency` and `minimum_frequency` are the reference and starting
frequencies of the (2, 2) mode in Hz (`minimum_frequency = 0` returns the whole surrogate); the
reference epoch is where the coprecessing-frame orbital frequency equals `reference_frequency / 2`.
Precessing binaries need `reference_frequency > 0`; `reference_frequency = 0` refers aligned spins to
the start of the model.

The surrogates are trained for `mass_1 / mass_2 ≤ 4` and spin magnitudes up to 0.8. Other binaries
throw an `ArgumentError`, unless `extrapolate = true` allows `mass_1 / mass_2 ≤ 6` and any spin
magnitude up to 1, where the model is less accurate.
"""
struct PrecessingGenerator{S <: PrecessingSurrogate} <:
    HigherModesWaveformGenerator{TimeDomain}
    surrogate::S
    ell_max::Int
    reference_frequency::Float64
    minimum_frequency::Float64
    extrapolate::Bool
end

function PrecessingGenerator(
    surrogate::PrecessingSurrogate;
    ell_max::Integer = SurrogateWaveforms.ell_max(surrogate),
    reference_frequency::Real,
    minimum_frequency::Real = 0.0,
    extrapolate::Bool = false,
)
    2 <= ell_max <= SurrogateWaveforms.ell_max(surrogate) ||
        throw(ArgumentError("ell_max out of range"))
    reference_frequency >= minimum_frequency >= 0 ||
        throw(ArgumentError("need reference_frequency >= minimum_frequency >= 0"))
    return PrecessingGenerator(
        surrogate,
        Int(ell_max),
        Float64(reference_frequency),
        Float64(minimum_frequency),
        extrapolate,
    )
end

const NRSur7dq4 = PrecessingGenerator{PrecessingSurrogate{NRSur7dq4Params}}
const NRSur7dq4v2 = PrecessingGenerator{PrecessingSurrogate{NRSur7dq4v2Params}}

"""
    NRSur7dq4(; path = data_path(:NRSur7dq4), reference_frequency, minimum_frequency = 0,
              ell_max = 4, extrapolate = false)
    NRSur7dq4v2(; path = data_path(:NRSur7dq4v2), reference_frequency, minimum_frequency = 0,
                ell_max = 5, extrapolate = false)

Waveform generator of the named model; the settings are those of [`PrecessingGenerator`](@ref).

The default `path` is downloaded once and cached, see [`data_path`](@ref). Every call reads the
whole file and holds its own copy of the model. To build many generators from one copy, pass the
result of [`PrecessingSurrogate`](@ref) to `PrecessingGenerator`.
"""
function NRSur7dq4(;
    path::AbstractString = data_path(:NRSur7dq4),
    reference_frequency::Real,
    kwargs...,
)
    return PrecessingGenerator(read_model(:NRSur7dq4, path); reference_frequency, kwargs...)
end

"See [`NRSur7dq4`](@ref)."
function NRSur7dq4v2(;
    path::AbstractString = data_path(:NRSur7dq4v2),
    reference_frequency::Real,
    kwargs...,
)
    return PrecessingGenerator(
        read_model(:NRSur7dq4v2, path);
        reference_frequency,
        kwargs...,
    )
end

# The files do not name their model, and the fits of one model evaluate with the parameters of the
# other, so tell them apart by their largest `ell`.
function read_model(model::Symbol, path)
    info = MODEL_FILES[model]
    surrogate = PrecessingSurrogate(path, info.params)
    ell_max(surrogate) == info.ell_max ||
        throw(ArgumentError("$path does not contain the data of $model"))
    return surrogate
end

"""
    spherical_modes(t, params, generator) -> (; t, mode_indices, modes)
    spherical_modes(params, generator; dt = nothing) -> (; t, mode_indices, modes)

Inertial-frame modes in SI units (seconds, strain) of the binary `params`: a named tuple with
bilby's names, a `CBCParameters`, or the value `waveform_parameters(generator, params)` returns.
Spins refer to the reference frequency of the generator. Precessing spins need
`reference_frequency > 0`; aligned spins also accept `reference_frequency = 0`, the start of the
model. Tides and eccentricity must be zero.

Time is zero at the peak of the waveform. Pass the times `t` (s), or sample the model span with
the step `dt` (s); the default `dt = nothing` keeps the native, irregular model grid.

The modes are given in the LAL source frame at the reference epoch: `z` along the orbital angular
momentum, `x` from the lighter to the heavier hole. The polarizations are their sum at
`(iota, π/2 - phase)`, where `iota` is the angle between the orbital angular momentum and the line
of sight. For aligned spins `iota = theta_jn` and the modes do not depend on `theta_jn` or `phase`.
For precessing spins they do: bilby's spin angles are relative to the total angular momentum and
the line of sight, so changing `theta_jn` or `phase` changes the Cartesian spins.

Uniform times and the model span `hphc(params, generator; dt)` give a TimeSeries. The matrix form
`AbstractWaveforms.polarizations(times, params, generator)` accepts irregular times.
"""
spherical_modes(t::AbstractVector{<:Real}, params, g::PrecessingGenerator) = physical_modes(
    waveform_parameters(g, params).values,
    g;
    times = t,
)
spherical_modes(params, g::PrecessingGenerator; dt = nothing) = physical_modes(
    waveform_parameters(g, params).values,
    g;
    dt,
)

# `values` are the prepared kernel inputs; the time and strain scales are applied here only.
function physical_modes(values, g; dt = nothing, times = nothing)
    M = values.total_mass
    t_scale = MSUN_IN_SECONDS * M
    amp_scale = M *
        MSUN_IN_SECONDS *
        SPEED_OF_LIGHT /
        (1.0e6 * values.luminosity_distance * PARSEC)
    r = inertial_modes(
        g.surrogate,
        values.mass_ratio,
        values.spin_1,
        values.spin_2;
        ell_max = g.ell_max,
        f_ref = g.reference_frequency * t_scale,
        f_low = g.minimum_frequency * t_scale,
        dt = dt === nothing ? nothing : dt / t_scale,
        times = times === nothing ? nothing : times ./ t_scale,
    )
    mode_indices = Tuple((l, m) for l in 2:g.ell_max for m in (-l):l)
    # inertial_modes returns a fresh owned matrix; scale it without another mode-sized buffer.
    r.modes .*= amp_scale
    return (; t = r.t .* t_scale, mode_indices, modes = r.modes)
end

AbstractWaveforms.approximant(::NRSur7dq4) = "NRSur7dq4"
AbstractWaveforms.approximant(::NRSur7dq4v2) = "NRSur7dq4v2"
AbstractWaveforms.reference_frequency(g::PrecessingGenerator) = g.reference_frequency
AbstractWaveforms.minimum_frequency(g::PrecessingGenerator) = g.minimum_frequency
AbstractWaveforms.maximum_frequency(::PrecessingGenerator) = nothing
AbstractWaveforms.spin_support(::PrecessingGenerator) = :precessing
AbstractWaveforms.is_differentiable(::PrecessingGenerator) = true
