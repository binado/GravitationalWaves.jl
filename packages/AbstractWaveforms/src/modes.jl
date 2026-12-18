"""
    HigherModesWaveformGenerator <: AbstractWaveformGenerator

Generator exposing fixed-frame spin-weight -2 modes through [`waveform_modes_td`](@ref)
or [`waveform_modes_fd`](@ref), inheriting polarization assembly. [`domain`](@ref) selects
the one [`hphc`](@ref) evaluates.
No transform between domains is implied. Backends document their frame and reference phase.
"""
abstract type HigherModesWaveformGenerator <: AbstractWaveformGenerator end

supports_mode_array(::HigherModesWaveformGenerator) = true

"""
    waveform_modes_fd(f, params, generator) -> (; mode_indices, positive, negative)

Distance-normalized, inclination-independent complex modes on the nonnegative uniform grid
`f`. `mode_indices` is an ordered tuple of unique signed `(l,m)` labels with `2 ≤ l ≤ 5`.
Matrices have shape `(length(f), length(mode_indices))`; `positive[i,j]` is h̃ⱼ(f[i])
and `negative[i,j]` is h̃ⱼ(-f[i]), in the same row order. DC entries agree. Both branches
vanish outside configured frequency bounds and intrinsic model support. Reference phase
belongs in the modes by default; a backend may override [`mode_angles`](@ref).
"""
function waveform_modes_fd end

"""
    waveform_modes_td(generator, params; kwargs...) -> (; t, mode_indices, modes)

Fixed inertial/source-frame spherical modes in physical strain, excluding observer inclination.
`t` is a vector of seconds; complex `modes` has shape `(length(t), length(mode_indices))`.
Labels follow [`waveform_modes_fd`](@ref). The backend documents its reference-phase convention.
"""
function waveform_modes_td end

"""
    hphc_td(t::AbstractVector{<:Real}, params, generator; kwargs...) -> Matrix
    hphc_td(generator, params; dt, kwargs...) -> TimeSeries

Time-domain polarizations in seconds and physical strain. The first form samples the
peak-relative times `t`, which may be irregular, and returns a `(length(t), 2)` plus/cross
matrix. The second uses the model's own span with sampling interval `dt` and returns a
`TimeSeries` with channels `(:plus, :cross)`. Callers use [`hphc`](@ref) with a uniform
range or vector of times, or supply `dt` for the model span.

Higher-mode generators evaluate [`waveform_modes_td`](@ref) once and assemble
H = Σ ₋₂Yₗₘ hₗₘ, hplus = real(H), hcross = -imag(H), with angles from [`mode_angles`](@ref).
Times, mode labels and matrix dimensions are assumed to satisfy the [`waveform_modes_td`](@ref)
contract and are not revalidated during assembly.
"""
function hphc_td end

"""
    hphc_td!(out::AbstractMatrix, t::AbstractVector{<:Real}, params, generator; kwargs...) -> out

Write [`hphc_td`](@ref) at the times `t` into the writable, one-based `(length(t), 2)`
matrix `out`. Native backends may write in place; the generic fallback checks the shape,
evaluates [`hphc_td`](@ref) once and copies the result with `copyto!`.
"""
function hphc_td!(
    out::AbstractMatrix,
    t::AbstractVector{<:Real},
    params,
    g::AbstractWaveformGenerator;
    kwargs...,
)
    check_destination(out, length(t))
    copyto!(out, hphc_td(t, params, g; kwargs...))
    return out
end

"""
    mode_angles(params, generator) -> (theta, phi)

Observer angles in the mode frame. Defaults to `(params.theta_jn, 0)`; the reference
phase is included in the modes. Backends may override this convention.
"""
mode_angles(params, ::HigherModesWaveformGenerator) = (
    params.theta_jn,
    zero(params.theta_jn),
)

"""
    mode_sum(modes, mode_indices, theta, phi)

Assemble complex strain H = Σ ₋₂Yₗₘ(theta,phi) hₗₘ from `(sample, mode)` complex
modes. Compute angles once and accumulate without weighted-array intermediates.
Mode labels and matrix dimensions are assumed to satisfy the waveform mode contract.
The azimuth `phi` is the actual mode-frame viewing angle.
"""
function mode_sum(modes::AbstractMatrix, labels, theta, phi)
    theta, phi = promote(float(theta), float(phi))
    coefficients = mode_coefficients(labels, theta, phi)
    return sum_modes(modes, coefficients)
end

function sum_modes(modes, coefficients)
    T = promote_type(eltype(modes), eltype(coefficients))
    h = zeros(T, size(modes, 1))
    for j in eachindex(coefficients)
        y = coefficients[j]
        for k in eachindex(h)
            h[k] += y * modes[k, j]
        end
    end
    return h
end

"""Evaluate plus/cross columns at backend-supported, peak-relative time coordinates."""
function hphc_td(
    t::AbstractVector{<:Real},
    params::NamedTuple,
    g::HigherModesWaveformGenerator;
    kwargs...,
)
    t isa Union{TimeSeries, FrequencySeries} &&
        throw(ArgumentError("hphc_td expects raw time coordinates; pass times(series)"))
    haskey(kwargs, :times) &&
        throw(ArgumentError(
            "pass sample times as a positional argument instead of the times keyword",
        ))
    r = waveform_modes_td(g, params; times = t, kwargs...)
    return assemble_td(r, params, g)
end

function assemble_td(r, params, g)
    theta, phi = mode_angles(params, g)
    h = sum_modes(r.modes, mode_coefficients(r.mode_indices, theta, phi))
    return hcat(real.(h), -imag.(h))
end

function hphc_td(g::HigherModesWaveformGenerator, params::NamedTuple; dt, kwargs...)
    isfinite(dt) && dt > 0 || throw(ArgumentError("dt must be finite and positive"))
    haskey(kwargs, :times) &&
        throw(ArgumentError(
            "pass sample times as a positional argument instead of the times keyword",
        ))
    r = waveform_modes_td(g, params; dt, kwargs...)
    return TimeSeries(
        assemble_td(r, params, g);
        start_time = first(r.t),
        sampling_interval = dt,
        channels = (:plus, :cross),
    )
end

function hphc_fd(
    f::AbstractRange{<:Real},
    params::NamedTuple,
    g::HigherModesWaveformGenerator,
)
    r = waveform_modes_fd(f, params, g)
    theta, phi = mode_angles(params, g)
    coefficients = mode_coefficients(r.mode_indices, theta, phi)
    hp = sum_modes(r.positive, coefficients)
    hn = sum_modes(r.negative, coefficients)
    return hcat((hp .+ conj.(hn)) ./ 2, (im .* (hp .- conj.(hn))) ./ 2)
end
