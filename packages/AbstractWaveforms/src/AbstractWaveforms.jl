"""
    AbstractWaveforms

The interface shared by the waveform backends: the supertype
[`AbstractWaveformGenerator`](@ref), whose docstring states the contract, the caller entry
points [`hphc`](@ref) and [`hphc!`](@ref), the optional [`amplitude_phase`](@ref) and
[`spherical_modes`](@ref), and the opt-in transform wrapper [`FourierTransformed`](@ref).
Uses the MIT GWSeries types, so generic code can depend on it alone.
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
export HigherModesWaveformGenerator, spherical_modes
export domain, AbstractDomain, TimeDomain, FrequencyDomain
export hphc,
    hphc!,
    FourierTransformed,
    amplitude_phase,
    amplitude_phase!,
    waveform_parameters
export approximant, reference_frequency, minimum_frequency, maximum_frequency
export spin_support, supports_tides, is_differentiable

# Helpers for backend implementers. See AbstractWaveformsTests for shared contract checks.
public check_frequency_grid, frequency_bounds, mode_angles, mode_sum, sylm_m2
public polarizations, polarizations!

"""Supertype of output domains. Domains are singleton types, so they dispatch and compare by type."""
abstract type AbstractDomain end

"""Time-domain output."""
struct TimeDomain <: AbstractDomain end

"""Frequency-domain output."""
struct FrequencyDomain <: AbstractDomain end

"""
    AbstractWaveformGenerator{D <: AbstractDomain}

Supertype of waveform generators in domain `D` (`FrequencyDomain` or `TimeDomain`). Build a
generator once and reuse its fixed configuration across parameter draws. Callers evaluate it with
[`hphc`](@ref) or [`hphc!`](@ref), which check the grid, call the backend and wrap the result in a
series.

# Interface

Every generator subtypes `AbstractWaveformGenerator{D}` (or one of its subfamilies with `{D}`),
which fixes [`domain`](@ref) to `D`, and defines

- [`waveform_parameters`](@ref), which checks and converts the parameters. There is no fallback;
- [`approximant`](@ref), [`reference_frequency`](@ref), [`minimum_frequency`](@ref),
  [`maximum_frequency`](@ref) and [`spin_support`](@ref);
- the polarization matrix in its domain, by one of these routes:

| Route | Subtype | Implement | Inherited |
| --- | --- | --- | --- |
| Modes | [`HigherModesWaveformGenerator{D}`](@ref) | [`spherical_modes`](@ref) | sum over harmonics |
| Amplitude and phase | [`AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}`](@ref) | [`amplitude_phase`](@ref) | inclination factors |
| Direct | any | [`polarizations`](@ref) | nothing |

where `polarizations` has the domain-appropriate signature:

    AbstractWaveforms.polarizations(f::AbstractRange{<:Real}, params, g::MyGenerator) -> Matrix
    AbstractWaveforms.polarizations(t::AbstractVector{<:Real}, params, g::MyGenerator; kwargs...) -> Matrix

These methods take raw coordinates and return a plain `(length(x), 2)` plus/cross matrix. They
never wrap series and never transform between domains.

Inherited assembly calls `waveform_parameters` once and passes the prepared value to
`spherical_modes`, `amplitude_phase` and [`mode_angles`](@ref).
It reads no field of that value, so a generator whose prepared type has no `theta_jn` property
defines `mode_angles`. Every method a backend implements accepts raw and prepared parameters and
prepares raw ones itself. The grid is checked at evaluation, never during preparation.

A generator may override an inherited method, for example to avoid temporaries. The result must
equal the inherited assembly up to rounding. Modes or amplitude and phase may also accompany a
direct implementation, under the same condition.

Optional methods:

- `AbstractWaveforms.polarizations!(out, x, params, generator; kwargs...)` writes in place. The
  fallback evaluates once and copies.
- `hphc(params, generator; dt)` returns a `TimeSeries` over the model's own span. Time-domain
  generators without one accept explicit times only, and cannot be wrapped in
  [`FourierTransformed`](@ref). Mode generators inherit it from `spherical_modes(params, g; dt)`.
- [`supports_tides`](@ref) and [`is_differentiable`](@ref).

Unsupported parameter types should be a `MethodError`, so restrict the parameter argument of
`waveform_parameters`.
"""
abstract type AbstractWaveformGenerator{D <: AbstractDomain} end

"""
    AlignedSpinQuadrupolarWaveformGenerator{D <: AbstractDomain} <: AbstractWaveformGenerator{D}

Generator for aligned-spin, quadrupole-only radiation in domain `D`. Frequency-domain generators
(`AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}`) implement [`amplitude_phase`](@ref)
with the usual generator accessors to obtain the default [`polarizations`](@ref) assembly.
The default evaluates it once and multiplies `A * exp(im * Φ)` by `(1 + cos(theta_jn)^2)/2` for
plus and `-im * cos(theta_jn)` for cross.
The inclination `theta_jn` is the first angle of [`mode_angles`](@ref),
since the orbital and total angular momenta are aligned. The second angle is not used.
Time-domain quadrupolar generators (`AlignedSpinQuadrupolarWaveformGenerator{TimeDomain}`) supply
their own [`polarizations`](@ref) matrix method.
Generators retain fixed configuration; parameter-dependent coefficients are evaluated per call.
"""
abstract type AlignedSpinQuadrupolarWaveformGenerator{D <: AbstractDomain} <:
    AbstractWaveformGenerator{D} end

"""
    polarizations(x, params, generator; kwargs...) -> Matrix

Evaluate raw plus and cross polarizations as a `(length(x), 2)` matrix without grid checks or
series wrapping. Backends implement this method (or inherit it from [`amplitude_phase`](@ref) or
[`spherical_modes`](@ref)). Frequency-domain generators take `f::AbstractRange{<:Real}`;
time-domain generators take `t::AbstractVector{<:Real}` and may accept irregular times and
keywords.
"""
function polarizations end

"""
    polarizations!(out::AbstractMatrix, x, params, generator; kwargs...) -> out

Write raw plus and cross polarizations into a one-based `(length(x), 2)` matrix `out` and return
it. The fallback checks the destination, evaluates [`polarizations`](@ref) once and copies.
"""
function polarizations! end

"""
    amplitude_phase(f::AbstractRange{<:Real}, params,
                    generator::AlignedSpinQuadrupolarWaveformGenerator) -> (; amplitude, phase)

Inclination-independent frequency-domain strain represented as `amplitude .* exp.(im .* phase)`.
Both returned real arrays have `length(f)` entries. Frequencies are in Hz and phase is in radians.
Amplitude is nonnegative and includes luminosity-distance normalization. Phase is analytic and
unwrapped (not restricted to a principal interval), including orbital reference-phase alignment
and any model time shift. It is defined modulo a constant integer multiple of `2π`.

Both arrays are zero at DC, outside the configured frequency bounds, and outside intrinsic model
support. Phase is also zero wherever amplitude vanishes. This is a finite placeholder: phase
and its derivatives there have no physical meaning. Never evaluate singular formulas at DC.

Parameters and grid requirements follow [`hphc`](@ref). The arrays exclude
inclination factors; changing `theta_jn` does not change their values. Differentiable backends
must support this method under the same conditions as their `hphc` implementation.
"""
function amplitude_phase end

"""
    amplitude_phase!(amplitude, phase, f, params, generator) -> (; amplitude, phase)

Write [`amplitude_phase`](@ref) into two distinct, writable, one-based vectors of
length `length(f)`, including zeros outside waveform support. Use element types that
can represent the waveform's amplitude and phase. Available with native FD generators.
"""
function amplitude_phase! end

# Backends with native kernels write in place; the rest allocate and copy.
function polarizations!(
    out::AbstractMatrix,
    x::AbstractVector{<:Real},
    params,
    g::AbstractWaveformGenerator;
    kwargs...,
)
    check_destination(out, length(x))
    copyto!(out, polarizations(x, params, g; kwargs...))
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

function polarizations(
    f::AbstractRange{<:Real},
    params,
    g::AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain},
)
    p = waveform_parameters(g, params)
    a = amplitude_phase(f, p, g)
    theta_jn, _ = mode_angles(p, g)
    return assemble_hphc(a.amplitude, a.phase, theta_jn)
end

"""
    waveform_parameters(generator, params)

Check `params` and convert them to the values `generator` evaluates. Pass the result to
[`hphc`](@ref), [`hphc!`](@ref), [`amplitude_phase`](@ref) or [`spherical_modes`](@ref) in place of
`params` to skip repeated parameter checks. Both forms give the same waveform.

A prepared value belongs to the generator that made it: preparing it again with the same generator
returns it unchanged, and any other generator configuration is an `ArgumentError`. It holds no
grid, so one value serves many grids, each checked at evaluation. Its type and fields are private
to the backend.

Invalid values and unsupported physics are an `ArgumentError`. Every generator defines this
function; there is no fallback. A [`FourierTransformed`](@ref) wrapper prepares for its inner
generator.
"""
function waveform_parameters end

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
momentum) or `:precessing`. Every generator defines it.
"""
function spin_support end

"""
    domain(generator) -> Type{<:AbstractDomain}

Return `TimeDomain` or `FrequencyDomain`, derived from `AbstractWaveformGenerator{D}`.
Wrapping the generator in [`FourierTransformed`](@ref) reverses the output domain.
"""
domain(::AbstractWaveformGenerator{D}) where {D} = D

"""
    supports_tides(generator) -> Bool

Whether the generator accepts tidal deformabilities. Falls back to `false`.
"""
supports_tides(::AbstractWaveformGenerator) = false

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
    hphc(x, params, generator; kwargs...) -> FrequencySeries or TimeSeries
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

# Parameters

`params` is a `NamedTuple` with bilby's parameter names and units. The required keys are `mass_1`, `mass_2`
(detector-frame solar masses, or other mass parameters that convert to them),
`luminosity_distance` (Mpc), `theta_jn`, `phase`; optional (default 0) `a_1`, `a_2`, `tilt_1`,
`tilt_2`, `phi_12`, `phi_jl`, `eccentricity`. Tidal generators also accept dimensionless
`lambda_1` and `lambda_2` (default 0); other generators reject nonzero values. Backends may also
accept `GWSourceParameters.CBCParameters`. Backends document any other parameter names.

`params` may also be the result of [`waveform_parameters`](@ref) for the same generator. Other
inputs are prepared, and so checked, once per call. The grid is checked on every call.

# Matrix form

To evaluate the backend directly without grid checks or series wrapping, call the unexported public
function `AbstractWaveforms.polarizations(x, params, generator; kwargs...)`, which returns a plain
`(length(x), 2)` plus/cross matrix. This is the method backends implement; see
[`AbstractWaveformGenerator`](@ref). Time-domain backends may accept irregular times here.
Frequency-domain output is zero outside
`minimum_frequency(generator) ≤ f ≤ maximum_frequency(generator)`, where a `nothing` maximum
means the last grid point ([`frequency_bounds`](@ref)). Grid requirements depend on the backend;
[`check_frequency_grid`](@ref) checks the zero-start convention.
"""
function hphc(x::AbstractVector{<:Real}, params, g::AbstractWaveformGenerator; kwargs...)
    check_grid(x, g)
    return hphc_series(x, params, g; kwargs...)
end

hphc_series(
    x,
    params,
    g::AbstractWaveformGenerator{FrequencyDomain};
    kwargs...,
) = frequency_waveform(coordinates(x), params, g; grid_keywords(x)..., kwargs...)
hphc_series(x, params, g::AbstractWaveformGenerator{TimeDomain}; kwargs...) = time_waveform(
    time_grid(x),
    params,
    g;
    kwargs...,
)

# Typed grids state a domain and carry metadata; plain coordinates do neither.
check_grid(::AbstractVector, ::AbstractWaveformGenerator) = nothing
function check_grid(::TimeGrid, ::AbstractWaveformGenerator{FrequencyDomain})
    throw(ArgumentError("a TimeGrid holds times, but the generator evaluates frequencies"))
end
check_grid(::TimeGrid, ::AbstractWaveformGenerator{TimeDomain}) = nothing
function check_grid(::SpectralGrid, ::AbstractWaveformGenerator{TimeDomain})
    throw(ArgumentError(
        "a SpectralGrid holds frequencies, but the generator evaluates times",
    ))
end
function check_grid(grid::SpectralGrid, ::AbstractWaveformGenerator{FrequencyDomain})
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
    return FrequencySeries(polarizations(f, params, g), grid, (:plus, :cross))
end

function time_waveform(grid, params, g; kwargs...)
    h = polarizations(parent(grid), params, g; kwargs...)
    return TimeSeries(h, grid, (:plus, :cross))
end

# Generators with a model span add a method of their own.
function hphc(params, g::AbstractWaveformGenerator{TimeDomain}; dt, kwargs...)
    throw(MethodError(hphc, (params, g)))
end
function hphc(params, ::AbstractWaveformGenerator{FrequencyDomain}; dt, kwargs...)
    throw(ArgumentError("a frequency-domain generator needs explicit frequencies"))
end

"""
    hphc!(out::AbstractMatrix, x, params, generator; kwargs...)
    hphc!(out::Union{TimeSeries, FrequencySeries}, params, generator; kwargs...)

Write [`hphc`](@ref) into a one-based `(length(x), 2)` matrix and return it.
A series destination supplies its own coordinates and must match the generator's
domain and polarization channels. A typed grid passed as `x` must match the
generator's domain, as for `hphc`. Frequency destinations must have zero start
and reference times. Transforms allocate a temporary result.

To write the matrix form directly without grid checks, call
`AbstractWaveforms.polarizations!(out, x, params, generator; kwargs...)`. Backends may implement
that method to write in place; the fallback checks the shape, evaluates once and copies.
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
    hphc_matrix!(out, x, params, g; kwargs...)
    return out
end

function hphc_matrix!(
    out,
    x,
    params,
    g::AbstractWaveformGenerator{FrequencyDomain};
    kwargs...,
)
    r = coordinates(x)
    check_frequencies(r; kwargs...)
    return polarizations!(out, r, params, g)
end
hphc_matrix!(
    out,
    x,
    params,
    g::AbstractWaveformGenerator{TimeDomain};
    kwargs...,
) = polarizations!(out, parent(time_grid(x)), params, g; kwargs...)

# The checks `hphc` gets from building its result grid.
function check_frequencies(f; time_samples = nothing)
    SpectralGrid(f; time_samples)
    return nothing
end

function hphc!(out::FrequencySeries, params, g::AbstractWaveformGenerator{FrequencyDomain})
    check_spectral_destination(out)
    hphc!(parent(out), frequencies(out), params, g)
    return out
end
function hphc!(::FrequencySeries, params, ::AbstractWaveformGenerator{TimeDomain})
    throw(ArgumentError("expected a time-domain destination"))
end

function hphc!(out::TimeSeries, params, g::AbstractWaveformGenerator{TimeDomain}; kwargs...)
    check_polarization_channels(out)
    hphc!(parent(out), times(out), params, g; kwargs...)
    return out
end
function hphc!(
    ::TimeSeries,
    params,
    ::AbstractWaveformGenerator{FrequencyDomain};
    kwargs...,
)
    throw(ArgumentError("expected a frequency-domain destination"))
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
