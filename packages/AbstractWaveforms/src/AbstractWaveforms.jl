"""
    AbstractWaveforms

The interface shared by the waveform backends: the supertype
[`AbstractWaveformGenerator`](@ref), whose docstring states the contract, the caller entry
points [`polarizations`](@ref) and [`polarizations!`](@ref), the optional [`amplitude_phase`](@ref) and
[`spherical_modes`](@ref), the opt-in transform wrapper [`FourierTransformed`](@ref), and the time-domain windows
([`AbstractWindow`](@ref)).
Coordinates and results are plain arrays.
"""
module AbstractWaveforms

using AbstractFFTs: AbstractFFTs, irfft, rfft

export AbstractWaveformGenerator, AlignedSpinQuadrupolarWaveformGenerator
export HigherModesWaveformGenerator, spherical_modes
export domain, AbstractDomain, TimeDomain, FrequencyDomain
export hphc, hphc!
export polarizations, polarizations!, FourierTransformed, amplitude_phase, amplitude_phase!
export amplitude, phase, chirp_time
export approximant, fref, fmin, fmax
export spin_support, supports_tides, isdifferentiable
export AbstractWindow, TophatWindow, HannWindow, SineWindow, PlanckWindow

# Helpers for backend implementers. See AbstractWaveformsTests for shared contract checks.
public check_frequency_grid, frequency_bounds, mode_angles, mode_sum, sylm_m2
public raw_polarizations, raw_polarizations!, window_weight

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
[`polarizations`](@ref) or [`polarizations!`](@ref), which check the grid and call the backend.

# Interface

Every generator subtypes `AbstractWaveformGenerator{D}` (or one of its subfamilies with `{D}`),
which fixes [`domain`](@ref) to `D`, and defines

- [`approximant`](@ref), [`fref`](@ref), [`fmin`](@ref),
  [`fmax`](@ref) and [`spin_support`](@ref);
- the polarization matrix in its domain, by one of these routes:

| Route | Subtype | Implement | Inherited |
| --- | --- | --- | --- |
| Modes | [`HigherModesWaveformGenerator{D}`](@ref) | [`spherical_modes`](@ref) | sum over harmonics |
| Amplitude and phase | [`AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}`](@ref) | [`amplitude_phase`](@ref) | inclination factors |
| Direct | any | [`raw_polarizations`](@ref) | nothing |

where `raw_polarizations` has the domain-appropriate signature:

    AbstractWaveforms.raw_polarizations(f::AbstractRange{<:Real}, params, g::MyGenerator) -> Matrix
    AbstractWaveforms.raw_polarizations(t::AbstractVector{<:Real}, params, g::MyGenerator; kwargs...) -> Matrix

These methods take raw coordinates and return a plain `(length(x), 2)` plus/cross matrix. They
never transform between domains.

Every method takes the parameters as the caller gave them, and checks and converts them itself.
How it does so is private to the backend. Inherited assembly calls `spherical_modes` or
`amplitude_phase` once, and [`mode_angles`](@ref) for the viewing angles, so expensive work that
does not depend on the grid belongs in the former.

A generator may override an inherited method, for example to avoid temporaries. The result must
equal the inherited assembly up to rounding. Modes or amplitude and phase may also accompany a
direct implementation, under the same condition.

`AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}` generators inherit [`amplitude`](@ref)
and [`phase`](@ref) from their `amplitude_phase`, with the same inputs and normalization.

Optional methods:

- [`chirp_time`](@ref) gives a model-specific duration from a starting frequency.
- `AbstractWaveforms.raw_polarizations!(out, x, params, generator; kwargs...)` writes in place. The
  fallback evaluates once and copies.
- `polarizations(params, generator; dt)` returns `(; t, h)` over the model's own span. Time-domain
  generators without one accept explicit times only, and cannot be wrapped in
  [`FourierTransformed`](@ref). Mode generators inherit it from `spherical_modes(params, g; dt)`.
- [`supports_tides`](@ref) and [`isdifferentiable`](@ref).

Invalid values and unsupported physics are an `ArgumentError`, and unsupported parameter types a
`MethodError`.
"""
abstract type AbstractWaveformGenerator{D <: AbstractDomain} end

"""
    AlignedSpinQuadrupolarWaveformGenerator{D <: AbstractDomain} <: AbstractWaveformGenerator{D}

Generator for aligned-spin, quadrupole-only radiation in domain `D`. Frequency-domain generators
(`AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}`) implement [`amplitude_phase`](@ref)
with the usual generator accessors to obtain the default [`raw_polarizations`](@ref) assembly.
The default evaluates it once and multiplies `A * exp(im * Φ)` by `(1 + cos(theta_jn)^2)/2` for
plus and `-im * cos(theta_jn)` for cross.
The inclination `theta_jn` is the first angle of [`mode_angles`](@ref),
since the orbital and total angular momenta are aligned. The second angle is not used.
Time-domain quadrupolar generators (`AlignedSpinQuadrupolarWaveformGenerator{TimeDomain}`) supply
their own [`raw_polarizations`](@ref) matrix method.
Generators retain fixed configuration; parameter-dependent coefficients are evaluated per call.
"""
abstract type AlignedSpinQuadrupolarWaveformGenerator{D <: AbstractDomain} <:
    AbstractWaveformGenerator{D} end

"""
    raw_polarizations(x, params, generator; kwargs...) -> Matrix

Evaluate raw plus and cross polarizations as a `(length(x), 2)` matrix without grid checks. Backends implement this method (or inherit it from [`amplitude_phase`](@ref) or
[`spherical_modes`](@ref)). Frequency-domain generators take `f::AbstractRange{<:Real}`;
time-domain generators take `t::AbstractVector{<:Real}` and may accept irregular times and
keywords.
"""
function raw_polarizations end

"""
    raw_polarizations!(out::AbstractMatrix, x, params, generator; kwargs...) -> out

Write raw plus and cross polarizations into a one-based `(length(x), 2)` matrix `out` and return
it. The fallback checks the destination, evaluates [`raw_polarizations`](@ref) once and copies.
"""
function raw_polarizations! end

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

Parameters and grid requirements follow [`polarizations`](@ref). The arrays exclude
inclination factors; changing `theta_jn` does not change their values. Differentiable backends
must support this method under the same conditions as their `polarizations` implementation.
"""
function amplitude_phase end

"""
    amplitude(f::AbstractRange{<:Real}, params,
              generator::AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain})

Return the distance-normalized amplitude from [`amplitude_phase`](@ref).
Call `amplitude_phase` directly when both components are needed.
"""
amplitude(
    f::AbstractRange{<:Real},
    params,
    g::AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain},
) = amplitude_phase(f, params, g).amplitude

"""
    phase(f::AbstractRange{<:Real}, params,
          generator::AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain})

Return the aligned, unwrapped phase in radians from [`amplitude_phase`](@ref),
including zeros outside waveform support.
"""
phase(
    f::AbstractRange{<:Real},
    params,
    g::AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain},
) = amplitude_phase(f, params, g).phase

"""
    chirp_time(f, params, generator; kwargs...)

Duration in seconds from a positive starting frequency in Hz. The generator
specifies the endpoint convention. This operation is optional.
"""
function chirp_time end

"""
    amplitude_phase!(amplitude, phase, f, params, generator) -> (; amplitude, phase)

Write [`amplitude_phase`](@ref) into two distinct, writable, one-based vectors of
length `length(f)`, including zeros outside waveform support. Use element types that
can represent the waveform's amplitude and phase. Available with native FD generators.
"""
function amplitude_phase! end

# Backends with native kernels write in place; the rest allocate and copy.
function raw_polarizations!(
    out::AbstractMatrix,
    x::AbstractVector{<:Real},
    params,
    g::AbstractWaveformGenerator;
    kwargs...,
)
    check_destination(out, length(x))
    copyto!(out, raw_polarizations(x, params, g; kwargs...))
    return out
end

# Explicit, never by broadcasting: a destination must be exactly a one-based (n, 2) matrix.
function check_destination(out::AbstractMatrix, n::Integer)
    axes(out) == (Base.OneTo(n), Base.OneTo(2)) ||
        throw(DimensionMismatch(
            "polarization destination must be a one-based ($n, 2) matrix, got axes $(axes(out))",
        ))
    return out
end

function quadrupole_polarizations(amplitude, phase, ι)
    cosι = cos(ι)
    A₊ = oftype(cosι, 0.5) * (one(cosι) + cosι * cosι)
    T = promote_type(eltype(amplitude), eltype(phase), typeof(cosι), typeof(A₊))
    h = Matrix{Complex{T}}(undef, length(amplitude), 2)
    for i in eachindex(amplitude, phase)
        amp = amplitude[i]
        s, c = sincos(phase[i])
        re = amp * c
        im_part = amp * s
        h[i, 1] = complex(A₊ * re, A₊ * im_part)
        h[i, 2] = complex(cosι * im_part, -(cosι * re))
    end
    return h
end

function raw_polarizations(
    f::AbstractRange{<:Real},
    params,
    g::AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain},
)
    a = amplitude_phase(f, params, g)
    theta_jn, _ = mode_angles(params, g)
    return quadrupole_polarizations(a.amplitude, a.phase, theta_jn)
end

"""
    approximant(generator) -> String

Name of the waveform model, as LAL spells it.
"""
function approximant end

"""
    fref(generator)

Frequency (Hz) at which the orbital phase and spin angles are defined.
"""
function fref end

"""
    fmin(generator)

Lower edge (Hz) of the support of the returned waveform.
"""
function fmin end

"""
    fmax(generator)

Upper edge (Hz) of the support of the returned waveform, or `nothing` for the last point of
the frequency grid.
"""
function fmax end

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
    isdifferentiable(generator) -> Bool

Whether the generator supports automatic differentiation of its allocating waveform
evaluation with respect to waveform parameters. Check the backend for supported AD
engines and parameter coordinates. Grids and generator configuration are held fixed.
Falls back to `false`.
"""
isdifferentiable(::AbstractWaveformGenerator) = false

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
    return (fmin(g), something(fmax(g), float(last(f))))
end

function Base.show(io::IO, g::AbstractWaveformGenerator)
    return print(
        io,
        nameof(typeof(g)),
        "(",
        repr(approximant(g)),
        "; fref=",
        fref(g),
        ", fmin=",
        fmin(g),
        ", fmax=",
        fmax(g),
        ")",
    )
end

# Keep the input's number type for both frequency and time coordinates, and preserve
# exact bin arithmetic on uniform ranges.
coordinates(x::AbstractRange{<:Real}) = x
coordinates(x::AbstractVector{<:Real}) = uniform_range(x, first(x), last(x))

# The range from `lo` to `hi` that `x` samples, or an error if `x` is not uniformly spaced.
function uniform_range(x, lo, hi)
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

# Coordinates of either domain must increase uniformly; frequencies must also be nonnegative.
check_coordinates(x, ::AbstractWaveformGenerator{FrequencyDomain}) = check_frequency_grid(
    coordinates(x);
    require_dc = false,
)
function check_coordinates(x, ::AbstractWaveformGenerator{TimeDomain})
    t = coordinates(x)
    isfinite(step(t)) && step(t) > 0 ||
        throw(ArgumentError("time step must be finite and positive"))
    isfinite(first(t)) && isfinite(last(t)) ||
        throw(ArgumentError("time coordinates must be finite"))
    return t
end

"""
    polarizations(x, params, generator; kwargs...) -> Matrix
    polarizations(params, generator; dt, kwargs...) -> (; t, h)

Evaluate plus and cross on an increasing uniform range or vector, as the columns of a
`(length(x), 2)` matrix. [`domain`](@ref) determines the units and result: complex,
merger-referenced spectra at frequencies in Hz, or real strains at peak-relative times in seconds.

Omit the coordinates and supply `dt` to sample a time-domain model on its own span; the result
holds the times `t` and the matrix `h`. Extra keywords go to the backend.

# Parameters

`params` is a `NamedTuple` with bilby's parameter names and units. The required keys are `mass_1`, `mass_2`
(detector-frame solar masses, or other mass parameters that convert to them),
`luminosity_distance` (Mpc), `theta_jn`, `phase`; optional (default 0) `a_1`, `a_2`, `tilt_1`,
`tilt_2`, `phi_12`, `phi_jl`, `eccentricity`. Tidal generators also accept dimensionless
`lambda_1` and `lambda_2` (default 0); other generators reject nonzero values. Backends may also
accept `GWSourceParameters.CBCParameters`. Backends document any other parameter names.

Every call checks the parameters and the grid.

# Matrix form

To evaluate the backend directly without grid checks, call the unexported public
function `AbstractWaveforms.raw_polarizations(x, params, generator; kwargs...)`, which returns a plain
`(length(x), 2)` plus/cross matrix. This is the method backends implement; see
[`AbstractWaveformGenerator`](@ref). Time-domain backends may accept irregular times here.
Frequency-domain output is zero outside
`fmin(generator) ≤ f ≤ fmax(generator)`, where a `nothing` maximum
means the last grid point ([`frequency_bounds`](@ref)). Grid requirements depend on the backend;
[`check_frequency_grid`](@ref) checks the zero-start convention.
"""
function polarizations(
    x::AbstractVector{<:Real},
    params,
    g::AbstractWaveformGenerator;
    kwargs...,
)
    return raw_polarizations(check_coordinates(x, g), params, g; kwargs...)
end

# Generators with a model span add a method of their own.
function polarizations(params, g::AbstractWaveformGenerator{TimeDomain}; dt, kwargs...)
    throw(MethodError(polarizations, (params, g)))
end
function polarizations(params, ::AbstractWaveformGenerator{FrequencyDomain}; dt, kwargs...)
    throw(ArgumentError("a frequency-domain generator needs explicit frequencies"))
end

"""
    polarizations!(out::AbstractMatrix, x, params, generator; kwargs...)

Write [`polarizations`](@ref) into a one-based `(length(x), 2)` matrix and return it. Transforms
allocate a temporary result.

To write the matrix form directly without grid checks, call
`AbstractWaveforms.raw_polarizations!(out, x, params, generator; kwargs...)`. Backends may implement
that method to write in place; the fallback checks the shape, evaluates once and copies.
"""
function polarizations!(
    out::AbstractMatrix,
    x::AbstractVector{<:Real},
    params,
    g::AbstractWaveformGenerator;
    kwargs...,
)
    check_destination(out, length(x))
    raw_polarizations!(out, check_coordinates(x, g), params, g; kwargs...)
    return out
end

# Compatibility aliases for the checked interface.
const hphc = polarizations
const hphc! = polarizations!

include("spherical_harmonics.jl")
include("modes.jl")
include("windows.jl")
include("fourier.jl")

end
