"""
    AbstractWaveforms

The interface shared by the waveform backends: the supertype
[`AbstractWaveformGenerator`](@ref), the generic functions [`hphc_fd`](@ref),
[`amplitude_phase_fd`](@ref) and [`validate_parameters`](@ref), and the accessors
and capability queries every generator provides. Uses the MIT GWSeries types, so generic code can depend
on it alone.
"""
module AbstractWaveforms

import GWSeries: minimum_frequency, maximum_frequency
using GWSeries: TimeSeries, FrequencySeries, TimeGrid, SpectralGrid, times, channels, frequencies, grid_metadata, epoch, start_time, reference_time, sampling_interval

export AbstractWaveformGenerator, AlignedSpinQuadrupolarWaveformGenerator
export HigherModesWaveformGenerator, waveform_modes_fd, waveform_modes_td, hphc_td
export hphc_fd, hphc_fd!, amplitude_phase_fd, amplitude_phase_fd!, validate_parameters
export approximant, reference_frequency, minimum_frequency, maximum_frequency
export spin_support, supports_mode_array, is_differentiable
export supports_frequency_domain, supports_time_domain, supports_tides, supports_amplitude_phase

# Helpers for backend implementers. See AbstractWaveformsTests for shared contract checks.
public check_frequency_grid, frequency_bounds, mode_angles, mode_sum, sylm_m2

"""
    AbstractWaveformGenerator

Supertype of waveform generators in either domain. Build a generator once and reuse its fixed
configuration across parameter draws. Call `g(coords, params)` on a generator that supports
one domain to obtain a plus/cross matrix. A `SpectralGrid` or `TimeGrid` selects the domain
explicitly and also returns a matrix. Call `g(prototype, params)` with a `FrequencySeries`
or `TimeSeries` to select the domain and obtain a series.

A concrete subtype provides [`hphc_fd`](@ref) or [`hphc_td`](@ref) and declares its domains
through [`supports_frequency_domain`](@ref) and [`supports_time_domain`](@ref). It provides
the accessors [`approximant`](@ref), [`reference_frequency`](@ref), [`minimum_frequency`](@ref)
and [`maximum_frequency`](@ref), and can specialize [`validate_parameters`](@ref).
Aligned-spin quadrupole backends can instead subtype
[`AlignedSpinQuadrupolarWaveformGenerator`](@ref) and implement [`amplitude_phase_fd`](@ref)
to inherit polarization assembly. Higher-mode backends can subtype
[`HigherModesWaveformGenerator`](@ref) and implement modes in either domain.
"""
abstract type AbstractWaveformGenerator end

function (g::AbstractWaveformGenerator)(coords::AbstractVector{<:Real}, params; kwargs...)
    fd = supports_frequency_domain(g)
    td = supports_time_domain(g)
    if fd && td
        throw(ArgumentError("generator supports both domains; use a domain-specific grid, series prototype, hphc_fd, or hphc_td"))
    elseif !fd && !td
        throw(ArgumentError("generator declares neither frequency-domain nor time-domain support"))
    end
    if fd
        isempty(kwargs) || throw(ArgumentError("frequency-domain generator calls take no keyword arguments"))
        return hphc_fd(coords, params, g)
    end
    return hphc_td(coords, params, g; kwargs...)
end

(g::AbstractWaveformGenerator)(grid::SpectralGrid, params) = hphc_fd(parent(grid), params, g)
(g::AbstractWaveformGenerator)(grid::TimeGrid, params; kwargs...) = hphc_td(parent(grid), params, g; kwargs...)
(g::AbstractWaveformGenerator)(prototype::FrequencySeries, params) = hphc_fd(prototype, params, g)
(g::AbstractWaveformGenerator)(prototype::TimeSeries, params; kwargs...) = hphc_td(prototype, params, g; kwargs...)

"""
    AlignedSpinQuadrupolarWaveformGenerator <: AbstractWaveformGenerator

Generator for aligned-spin, quadrupole-only radiation. Implement [`amplitude_phase_fd`](@ref)
with the usual generator accessors to obtain the default [`hphc_fd`](@ref) assembly.
The inclination is `params.theta_jn`, since the orbital and total angular momenta are aligned.
Generators retain fixed configuration; parameter-dependent coefficients are evaluated per call.
"""
abstract type AlignedSpinQuadrupolarWaveformGenerator <: AbstractWaveformGenerator end

"""
    amplitude_phase_fd(f::AbstractRange{Float64}, params,
                    generator::AlignedSpinQuadrupolarWaveformGenerator) -> (; amplitude, phase)

Inclination-independent frequency-domain strain represented as `amplitude .* exp.(im .* phase)`.
Both returned real arrays have `length(f)` entries. Frequencies are in Hz and phase is in radians.
Amplitude is nonnegative and includes luminosity-distance normalization. Phase is analytic and
unwrapped (not restricted to a principal interval), including orbital reference-phase alignment
and any model time shift. It is defined modulo a constant integer multiple of `2π`.

Both arrays are zero at DC, outside the configured frequency bounds, and outside intrinsic model
support. Phase is also zero wherever amplitude vanishes. This is a finite placeholder: phase
and its derivatives there have no physical meaning. Never evaluate singular formulas at DC.

Parameters, grid requirements and host validation follow [`hphc_fd`](@ref). The arrays exclude
inclination factors; changing `theta_jn` does not change their values. Differentiable backends
must support this method under the same conditions as their `hphc_fd` implementation.
"""
function amplitude_phase_fd end

"""
    amplitude_phase_fd!(amplitude, phase, f, params, generator) -> (; amplitude, phase)

Write [`amplitude_phase_fd`](@ref) into two distinct, writable, one-based vectors of
length `length(f)`, including zeros outside waveform support. Use element types that
can represent the waveform's amplitude and phase. Available with native FD generators.
"""
function amplitude_phase_fd! end

"""
    hphc_fd(f::AbstractRange{Float64}, params, generator::AbstractWaveformGenerator) -> Matrix

Frequency-domain plus and cross polarisations on the uniform grid `f` (Hz).

`params` is a `NamedTuple` with bilby's parameter names and units: required `mass_1`, `mass_2`
(detector-frame solar masses, or other mass parameters that convert to them),
`luminosity_distance` (Mpc), `theta_jn`, `phase`; optional (default 0) `a_1`, `a_2`, `tilt_1`,
`tilt_2`, `phi_12`, `phi_jl`, `eccentricity`. Tidal generators also accept dimensionless
`lambda_1` and `lambda_2` (default 0); other generators reject those keys. Backends may also
accept `GWParameterConversion.CBCParameters`, dispatching on its spin, tide and orbit components
so that unsupported physics is a `MethodError`.

Whether `hphc_fd` checks the parameter values is up to the backend. Backends that avoid runtime
checks trust them and leave the checks to [`validate_parameters`](@ref), which
callers run once on the host. The shared polarization assemblers assume valid inputs and
backend outputs without performing runtime validation.

Grid requirements depend on the backend. The zero-start uniform-grid convention is checked
by [`check_frequency_grid`](@ref); backends may also support ranges starting above zero.
The returned matrix has `length(f)` rows and plus/cross columns and is zero outside
`minimum_frequency(generator) ≤ f ≤ maximum_frequency(generator)`, where a `nothing` maximum
means the last grid point ([`frequency_bounds`](@ref)).

For [`AlignedSpinQuadrupolarWaveformGenerator`](@ref), the default calls [`amplitude_phase_fd`](@ref)
once and multiplies `A * exp(im * Φ)` by `(1 + cos(theta_jn)^2)/2` for plus and
`-im * cos(theta_jn)` for cross.
"""
function hphc_fd end

"""
    hphc_fd!(out, f, params, generator) -> out

Write [`hphc_fd`](@ref) into the writable, one-based `(length(f), 2)` matrix `out`, with
plus and cross columns and zeros outside waveform support. Use an element type that can
represent the complex polarizations. Available with native FD generators.
"""
function hphc_fd! end

"""Generate peak-relative polarizations on a prototype's frequency grid; its epoch and channels are ignored."""
function hphc_fd(prototype::FrequencySeries, params, g::AbstractWaveformGenerator)
    data = hphc_fd(frequencies(prototype), params, g)
    # A univariate prototype carries `channel`, which would clash with the output `channels`.
    metadata = Base.structdiff(grid_metadata(prototype), (; channel = nothing))
    return FrequencySeries(data; metadata..., start_time = 0.0, reference_time = 0.0, channels = (:plus, :cross))
end

# `params` only needs a `theta_jn` property here; backends restrict it through `amplitude_phase_fd`.
function assemble_hphc(amplitude, phase, theta_jn)
    cfac = cos(theta_jn)
    pfac = oftype(cfac, 0.5) * (one(cfac) + cfac * cfac)
    T = promote_type(eltype(amplitude), eltype(phase), typeof(cfac), typeof(pfac))
    h = Matrix{Complex{T}}(undef, length(amplitude), 2)
    for i in eachindex(amplitude, phase)
        amp = amplitude[i]
        s, c = sincos(phase[i])
        re = amp * c
        im_part = amp * s
        h[i, 1] = complex(pfac * re, pfac * im_part)
        h[i, 2] = complex(cfac * im_part, -(cfac * re))
    end
    return h
end

function hphc_fd(f::AbstractRange{Float64}, params, g::AlignedSpinQuadrupolarWaveformGenerator)
    a = amplitude_phase_fd(f, params, g)
    return assemble_hphc(a.amplitude, a.phase, params.theta_jn)
end

"""
    validate_parameters(f::AbstractRange{Float64}, params, generator::AbstractWaveformGenerator) -> nothing

Check that `hphc_fd(f, params, generator)` is well defined: the grid, the parameter names, and the
parameter values (positive masses and distance, aligned spins, ...). Throws `ArgumentError` (or
a more specific error) on invalid input and returns `nothing` otherwise.

Meant to run once on the host, before compiling `hphc_fd` or sampling with it, for the backends
whose `hphc_fd` does not check parameter values. The fallback accepts everything.
"""
validate_parameters(f::AbstractRange{Float64}, params, ::AbstractWaveformGenerator) = nothing

"""
    approximant(generator) -> String

Name of the waveform model, as LAL spells it.
"""
function approximant end

"""
    reference_frequency(generator)

Frequency (Hz) at which the orbital phase and spin angles are defined.
"""
function reference_frequency end

"""
    minimum_frequency(generator)

Lower edge (Hz) of the support of the returned waveform.
"""
minimum_frequency

"""
    maximum_frequency(generator)

Upper edge (Hz) of the support of the returned waveform, or `nothing` for the last point of
the frequency grid.
"""
maximum_frequency

"""
    spin_support(generator) -> Symbol

Spin degrees of freedom the model evolves: `:none`, `:aligned` (spins along the orbital angular
momentum) or `:precessing`. Falls back to `:aligned`.
"""
spin_support(::AbstractWaveformGenerator) = :aligned

"""
    supports_mode_array(generator) -> Bool

Whether the generator exposes individual harmonic modes or can restrict the modes it sums.
Higher-mode generators return `true`; aligned-spin quadrupole generators return `false`.
Falls back to `false`.
"""
supports_mode_array(::AbstractWaveformGenerator) = false
supports_mode_array(::AlignedSpinQuadrupolarWaveformGenerator) = false

"""
    supports_frequency_domain(generator) -> Bool

Whether the generator evaluates frequency-domain polarizations through [`hphc_fd`](@ref).
Aligned-spin quadrupole generators return `true`. Falls back to `false`.
"""
supports_frequency_domain(::AbstractWaveformGenerator) = false
supports_frequency_domain(::AlignedSpinQuadrupolarWaveformGenerator) = true

"""
    supports_time_domain(generator) -> Bool

Whether the generator evaluates time-domain polarizations through [`hphc_td`](@ref).
Falls back to `false`.
"""
supports_time_domain(::AbstractWaveformGenerator) = false

"""
    supports_tides(generator) -> Bool

Whether the generator accepts tidal deformabilities. Falls back to `false`.
"""
supports_tides(::AbstractWaveformGenerator) = false

"""
    supports_amplitude_phase(generator) -> Bool

Whether the generator evaluates analytic frequency-domain amplitude and phase through
[`amplitude_phase_fd`](@ref). Aligned-spin quadrupole generators return `true`.
Falls back to `false`.
"""
supports_amplitude_phase(::AbstractWaveformGenerator) = false
supports_amplitude_phase(::AlignedSpinQuadrupolarWaveformGenerator) = true

"""
    is_differentiable(generator) -> Bool

Whether the generator supports automatic differentiation of its allocating waveform
evaluation with respect to waveform parameters. Check the backend for supported AD
engines and parameter coordinates. Grids and generator configuration are held fixed.
Falls back to `false`.
"""
is_differentiable(::AbstractWaveformGenerator) = false

"""
    check_frequency_grid(f; require_dc = true)

Require a nonnegative uniform grid with positive spacing and at least two points.
By default the grid must start at DC.
"""
function check_frequency_grid(f::AbstractRange{Float64}; require_dc = true)
    isfinite(first(f)) && first(f) >= 0 || throw(ArgumentError("invalid starting frequency"))
    require_dc && !iszero(first(f)) && throw(ArgumentError("frequency grid must start at 0, got $(first(f))"))
    df = step(f)
    df > 0 || throw(ArgumentError("frequency grid must have a positive step, got $df"))
    length(f) >= 2 || throw(ArgumentError("frequency grid needs at least two points"))
    return f
end

"""
    frequency_bounds(generator, f) -> (f_min, f_max)

Support `[f_min, f_max]` of the waveform on the grid `f`.
"""
function frequency_bounds(g::AbstractWaveformGenerator, f::AbstractRange{Float64})
    return (minimum_frequency(g), something(maximum_frequency(g), Float64(last(f))))
end

function Base.show(io::IO, g::AbstractWaveformGenerator)
    return print(
        io, nameof(typeof(g)), "(", repr(approximant(g)),
        "; reference_frequency=", reference_frequency(g),
        ", minimum_frequency=", minimum_frequency(g),
        ", maximum_frequency=", maximum_frequency(g), ")"
    )
end

include("spherical_harmonics.jl")
include("modes.jl")

end
