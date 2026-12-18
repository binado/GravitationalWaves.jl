"""
    AbstractWaveforms

The interface shared by the waveform backends includes the supertype
[`AbstractWaveformGenerator`](@ref), the caller entry points [`hphc`](@ref) and
[`hphc!`](@ref), and the opt-in transform wrapper [`FourierTransformed`](@ref). Backend
hooks include [`hphc_fd`](@ref), [`hphc_td`](@ref), [`hphc_fd!`](@ref), [`hphc_td!`](@ref), [`amplitude_phase_fd`](@ref),
[`validate_parameters`](@ref), and the accessors and capability queries every generator
provides. Uses the MIT GWSeries types, so generic code can depend on it alone.
"""
module AbstractWaveforms

import GWSeries: maximum_frequency, minimum_frequency
using GWSeries:
    FrequencySeries,
    SpectralGrid,
    TimeGrid,
    TimeSeries,
    channels,
    frequencies,
    reference_time,
    start_time,
    times
using GWSeries:
    PlanckWindow,
    apply_window,
    nsamples,
    pad,
    time_samples,
    to_frequencydomain,
    to_timedomain

export AbstractWaveformGenerator, AlignedSpinQuadrupolarWaveformGenerator
export HigherModesWaveformGenerator, waveform_modes_fd, waveform_modes_td
export domain, AbstractDomain, TimeDomain, FrequencyDomain
export hphc,
    hphc!,
    FourierTransformed,
    amplitude_phase_fd,
    amplitude_phase_fd!,
    validate_parameters
export approximant, reference_frequency, minimum_frequency, maximum_frequency
export spin_support, supports_mode_array, is_differentiable
export supports_frequency_domain,
    supports_time_domain,
    supports_tides,
    supports_amplitude_phase

# Backend hooks: implemented by backends, called qualified.
public hphc_fd, hphc_td, hphc_fd!, hphc_td!
# Helpers for backend implementers. See AbstractWaveformsTests for shared contract checks.
public check_frequency_grid, frequency_bounds, mode_angles, mode_sum, sylm_m2

"""
    AbstractWaveformGenerator

Supertype of waveform generators in either domain. Build a generator once and reuse its fixed
configuration across parameter draws. Evaluate it with [`hphc`](@ref) or [`hphc!`](@ref); the
generator determines whether coordinates are frequencies in Hz or times in seconds.

A concrete subtype declares its output with [`domain`](@ref) and provides the corresponding
hook [`hphc_fd`](@ref) or [`hphc_td`](@ref). It may
also provide the in-place hooks [`hphc_fd!`](@ref) and [`hphc_td!`](@ref), whose generic
fallbacks allocate and copy. It provides the accessors [`approximant`](@ref),
[`reference_frequency`](@ref), [`minimum_frequency`](@ref) and [`maximum_frequency`](@ref),
and can specialize [`validate_parameters`](@ref).
Aligned-spin quadrupole backends can instead subtype
[`AlignedSpinQuadrupolarWaveformGenerator`](@ref) and implement [`amplitude_phase_fd`](@ref)
to inherit polarization assembly. Higher-mode backends can subtype
[`HigherModesWaveformGenerator`](@ref) and implement modes in the generator's [`domain`](@ref).
"""
abstract type AbstractWaveformGenerator end

"""
    AlignedSpinQuadrupolarWaveformGenerator <: AbstractWaveformGenerator

Generator for aligned-spin, quadrupole-only radiation. Implement [`amplitude_phase_fd`](@ref)
with the usual generator accessors to obtain the default [`hphc_fd`](@ref) assembly.
The inclination is `params.theta_jn`, since the orbital and total angular momenta are aligned.
Generators retain fixed configuration; parameter-dependent coefficients are evaluated per call.
"""
abstract type AlignedSpinQuadrupolarWaveformGenerator <: AbstractWaveformGenerator end

"""
    amplitude_phase_fd(f::AbstractRange{<:Real}, params,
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
    hphc_fd(f::AbstractRange{<:Real}, params, generator::AbstractWaveformGenerator) -> Matrix

Frequency-domain plus and cross polarisations on the uniform grid `f` (Hz).

`params` is a `NamedTuple` with bilby's parameter names and units. The required keys are `mass_1`, `mass_2`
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
    hphc_fd!(out::AbstractMatrix, f::AbstractRange{<:Real}, params, generator) -> out

Write [`hphc_fd`](@ref) into the writable, one-based `(length(f), 2)` matrix `out`, with
plus and cross columns and zeros outside waveform support. Use an element type that can
represent the complex polarizations. Native backends write in place; the generic fallback
checks the shape, evaluates [`hphc_fd`](@ref) once and copies the result with `copyto!`.
"""
function hphc_fd!(
    out::AbstractMatrix,
    f::AbstractRange{<:Real},
    params,
    g::AbstractWaveformGenerator,
)
    check_destination(out, length(f))
    copyto!(out, hphc_fd(f, params, g))
    return out
end

# Explicit, never by broadcasting: a destination must be exactly a one-based (n, 2) matrix.
function check_destination(out::AbstractMatrix, n::Integer)
    out isa Union{TimeSeries, FrequencySeries} &&
        throw(ArgumentError(
            "a series destination supplies its own grid; use hphc!(out, params, generator)",
        ))
    axes(out) == (Base.OneTo(n), Base.OneTo(2)) ||
        throw(DimensionMismatch(
            "polarization destination must be a one-based ($n, 2) matrix, got axes $(axes(out))",
        ))
    return out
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

function hphc_fd(
    f::AbstractRange{<:Real},
    params,
    g::AlignedSpinQuadrupolarWaveformGenerator,
)
    a = amplitude_phase_fd(f, params, g)
    return assemble_hphc(a.amplitude, a.phase, params.theta_jn)
end

"""
    validate_parameters(f, params, generator::AbstractWaveformGenerator) -> nothing

Check that `hphc_fd(f, params, generator)` is well defined: the grid, the parameter names, and the
parameter values (positive masses and distance, aligned spins, ...). Throws `ArgumentError` (or
a more specific error) on invalid input and returns `nothing` otherwise.

Meant to run once on the host, before compiling `hphc_fd` or sampling with it, for the backends
whose `hphc_fd` does not check parameter values. The fallback accepts everything.
"""
validate_parameters(f::AbstractRange{<:Real}, params, ::AbstractWaveformGenerator) = nothing
validate_parameters(
    f::AbstractVector{<:Real},
    params,
    g::AbstractWaveformGenerator,
) = validate_parameters(coordinates(f), params, g)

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

"""Supertype of output domains. Domains are singleton types, so they dispatch and compare by type."""
abstract type AbstractDomain end

"""Time-domain output."""
struct TimeDomain <: AbstractDomain end

"""Frequency-domain output."""
struct FrequencyDomain <: AbstractDomain end

"""
    domain(generator) -> Type{<:AbstractDomain}

Return `TimeDomain` or `FrequencyDomain`. Wrapping the generator in
[`FourierTransformed`](@ref) reverses the output domain.
"""
function domain end
domain(::AlignedSpinQuadrupolarWaveformGenerator) = FrequencyDomain

"""Return whether [`domain(generator)`](@ref domain) is `FrequencyDomain`."""
supports_frequency_domain(g::AbstractWaveformGenerator) = domain(g) == FrequencyDomain

"""Return whether [`domain(generator)`](@ref domain) is `TimeDomain`."""
supports_time_domain(g::AbstractWaveformGenerator) = domain(g) == TimeDomain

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
function check_frequency_grid(f::AbstractRange{<:Real}; require_dc = true)
    isfinite(first(f)) && first(f) >= 0 ||
        throw(ArgumentError("invalid starting frequency"))
    require_dc &&
        !iszero(first(f)) &&
        throw(ArgumentError("frequency grid must start at 0, got $(first(f))"))
    df = step(f)
    isfinite(df) && df > 0 ||
        throw(ArgumentError("frequency grid must have a positive step, got $df"))
    length(f) >= 2 || throw(ArgumentError("frequency grid needs at least two points"))
    return f
end

"""
    frequency_bounds(generator, f) -> (f_min, f_max)

Support `[f_min, f_max]` of the waveform on the grid `f`.
"""
function frequency_bounds(g::AbstractWaveformGenerator, f::AbstractRange{<:Real})
    return (minimum_frequency(g), something(maximum_frequency(g), float(last(f))))
end

function Base.show(io::IO, g::AbstractWaveformGenerator)
    return print(
        io,
        nameof(typeof(g)),
        "(",
        repr(approximant(g)),
        "; reference_frequency=",
        reference_frequency(g),
        ", minimum_frequency=",
        minimum_frequency(g),
        ", maximum_frequency=",
        maximum_frequency(g),
        ")",
    )
end

# Keep the input's number type for both frequency and time coordinates, and preserve
# exact bin arithmetic on uniform ranges.
coordinates(x::AbstractRange{<:Real}) = x isa Union{TimeGrid, SpectralGrid} ? parent(x) : x
coordinates(x::AbstractVector{<:Real}) = uniform_range(x, first(x), last(x))

# The range from `lo` to `hi` that `x` samples, or an error if `x` is not uniformly spaced.
function uniform_range(x, lo, hi)
    x isa Union{TimeSeries, FrequencySeries} &&
        throw(ArgumentError("pass times(series) or frequencies(series)"))
    length(x) >= 2 || throw(ArgumentError("a coordinate vector needs at least two samples"))
    r = range(lo, hi; length = length(x))
    # Allow rounding at the input precision while rejecting discrepancies on the scale of a bin.
    scale = max(abs(float(first(x))), abs(float(last(x))))
    tol = min(abs(step(r)) / 4, 4 * eps(scale))
    for (sample, bin) in zip(x, r)
        abs(sample - bin) <= tol ||
            throw(ArgumentError("waveform coordinates must be uniformly spaced"))
    end
    return r
end

"""
    hphc(x, params, generator; kwargs...)
    hphc(params, generator; dt, kwargs...) -> TimeSeries

Evaluate plus and cross on an increasing uniform range or vector. [`domain`](@ref)
determines the units and result. Frequencies in Hz give a merger-referenced
`FrequencySeries`. Peak-relative times in seconds give a `TimeSeries`. Both have
channels `(:plus, :cross)`. Use `parent(result)` for the sample matrix.

A `TimeGrid` or `SpectralGrid` also states its domain, which must be the generator's,
or `ArgumentError` is thrown. A time result keeps a `TimeGrid`'s reference time. A
`SpectralGrid` supplies `time_samples` (the keyword overrides it) and must have zero
start and reference times, since frequency output is referenced to merger.

For frequency output, `time_samples` optionally records the real FFT length.
For native time output, extra keywords go to the backend. Omit coordinates and
supply `dt` to sample the model's own time span.
"""
function hphc(x::AbstractVector{<:Real}, params, g::AbstractWaveformGenerator; kwargs...)
    check_grid(x, g)
    if domain(g) == FrequencyDomain
        return frequency_waveform(coordinates(x), params, g; grid_keywords(x)..., kwargs...)
    end
    return time_waveform(time_grid(x), params, g; kwargs...)
end

# Typed grids state a domain and carry metadata; plain coordinates do neither.
check_grid(::AbstractVector, g) = nothing
function check_grid(::TimeGrid, g)
    domain(g) == TimeDomain ||
        throw(ArgumentError(
            "a TimeGrid holds times, but the generator evaluates frequencies",
        ))
    return nothing
end
function check_grid(grid::SpectralGrid, g)
    domain(g) == FrequencyDomain ||
        throw(ArgumentError(
            "a SpectralGrid holds frequencies, but the generator evaluates times",
        ))
    iszero(start_time(grid)) && iszero(reference_time(grid)) ||
        throw(ArgumentError(
            "frequency-domain polarizations are referenced to merger; the grid needs start_time = 0 and reference_time = 0, got $(start_time(grid)) and $(reference_time(grid))",
        ))
    return nothing
end

grid_keywords(::AbstractVector) = (;)
grid_keywords(grid::SpectralGrid) = (; time_samples = time_samples(grid))

time_grid(t::AbstractVector) = TimeGrid(coordinates(t))
time_grid(grid::TimeGrid) = grid

function frequency_waveform(f, params, g; time_samples = nothing)
    grid = SpectralGrid(f; time_samples)
    return FrequencySeries(hphc_fd(f, params, g), grid, (:plus, :cross))
end

function time_waveform(grid, params, g; kwargs...)
    return TimeSeries(hphc_td(parent(grid), params, g; kwargs...), grid, (:plus, :cross))
end

function hphc(params, g::AbstractWaveformGenerator; dt, kwargs...)
    domain(g) == TimeDomain ||
        throw(ArgumentError("a frequency-domain generator needs explicit frequencies"))
    return hphc_td(g, params; dt, kwargs...)
end

"""
    hphc!(out::AbstractMatrix, x, params, generator; kwargs...)
    hphc!(out::Union{TimeSeries, FrequencySeries}, params, generator; kwargs...)

Write [`hphc`](@ref) into a one-based `(length(x), 2)` matrix and return it.
A series destination supplies its own coordinates and must match the generator's
domain and polarization channels. A typed grid passed as `x` must match the
generator's domain, as for `hphc`. Frequency destinations must have zero start
and reference times. Transforms allocate a temporary result.
"""
function hphc!(
    out::AbstractMatrix,
    x::AbstractVector{<:Real},
    params,
    g::AbstractWaveformGenerator;
    kwargs...,
)
    check_destination(out, length(x))
    check_grid(x, g)
    if domain(g) == FrequencyDomain
        r = coordinates(x)
        check_frequencies(r; kwargs...)
        hphc_fd!(out, r, params, g)
    else
        r = parent(time_grid(x))
        hphc_td!(out, r, params, g; kwargs...)
    end
    return out
end

# The checks `hphc` gets from building its result grid.
function check_frequencies(f; time_samples = nothing)
    SpectralGrid(f; time_samples)
    return nothing
end

function hphc!(out::FrequencySeries, params, g::AbstractWaveformGenerator)
    domain(g) == FrequencyDomain ||
        throw(ArgumentError("expected a time-domain destination"))
    check_spectral_destination(out)
    hphc!(parent(out), frequencies(out), params, g)
    return out
end

function hphc!(out::TimeSeries, params, g::AbstractWaveformGenerator; kwargs...)
    domain(g) == TimeDomain ||
        throw(ArgumentError("expected a frequency-domain destination"))
    check_polarization_channels(out)
    hphc!(parent(out), times(out), params, g; kwargs...)
    return out
end

function check_polarization_channels(out)
    channels(out) == (:plus, :cross) ||
        throw(ArgumentError(
            "polarization destination needs channels (:plus, :cross), got $(channels(out))",
        ))
    return out
end

function check_spectral_destination(out::FrequencySeries)
    check_polarization_channels(out)
    iszero(start_time(out)) && iszero(reference_time(out)) ||
        throw(ArgumentError(
            "frequency-domain polarizations are referenced to merger; the destination needs start_time = 0 and reference_time = 0, got $(start_time(out)) and $(reference_time(out))",
        ))
    return out
end

include("spherical_harmonics.jl")
include("modes.jl")
include("fourier.jl")

end
