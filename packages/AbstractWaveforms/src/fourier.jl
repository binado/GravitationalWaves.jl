"""
    FourierTransformed(generator; taper = nothing) <: AbstractWaveformGenerator

Evaluate `generator` in its single native domain and transform to the domain of the output
grid. `taper = (start_width, end_width)` (seconds, Planck) applies to TD→FD only.

This wrapper is the only way to obtain polarizations in a domain a generator does not
natively support: [`hphc`](@ref) and [`hphc!`](@ref) never transform a bare generator. On a
grid of the inner generator's own domain the wrapper evaluates it natively; otherwise:

- **TD → FD** (`SpectralGrid` or `FrequencySeries`, time-domain `generator`): the model's
  own span is evaluated at `dt = 1/(N df)`, with `N = time_samples(grid)` and `df` the
  frequency spacing, optionally tapered, zero-padded to `N` samples and transformed with the
  physical GWSeries `rfft`. Phases are referenced to merger at `t = 0`, the grid's band is
  sliced out (it may start above DC) and bins outside [`frequency_bounds`](@ref) are zero.
  The grid must record its time length, and the model span must fit in `N` samples.
- **FD → TD** (`TimeGrid` or `TimeSeries`, frequency-domain `generator`): the spectrum is
  evaluated on the DC-based grid dual to the `N` peak-relative times `t`, shifted to the
  first time and inverted with the physical GWSeries `irfft`, so the result is sampled
  exactly on `t`. Content longer than `N dt` wraps around. Keyword arguments are rejected.

Accessors, [`spin_support`](@ref), [`supports_tides`](@ref), [`is_differentiable`](@ref) and
[`validate_parameters`](@ref) forward to `generator`. The wrapper supports both domains, and
neither mode arrays nor amplitude/phase. The backend hooks forward to `generator` in its
own domain and throw `ArgumentError` in the other: hooks never transform. `hphc(params, w;
dt)` uses the model span of a time-domain `generator` and throws for a frequency-domain one.

`generator` must support exactly one domain, so wrappers do not nest; `taper` must be a
2-tuple of finite, nonnegative reals and is refused for a frequency-domain `generator`.
Every FFT runs through GWSeries, so an AbstractFFTs backend such as FFTW must be loaded.
"""
struct FourierTransformed{G <: AbstractWaveformGenerator, T <: Union{Nothing, NTuple{2, Float64}}} <: AbstractWaveformGenerator
    generator::G
    taper::T
    function FourierTransformed(g::AbstractWaveformGenerator; taper = nothing)
        fd, td = supports_frequency_domain(g), supports_time_domain(g)
        fd && td && throw(ArgumentError("$(nameof(typeof(g))) supports both domains; evaluate it directly with hphc"))
        fd || td || throw(ArgumentError("$(nameof(typeof(g))) supports neither domain; FourierTransformed needs a single-domain generator"))
        t = checked_taper(taper, fd)
        return new{typeof(g), typeof(t)}(g, t)
    end
end

checked_taper(::Nothing, ::Bool) = nothing
function checked_taper(taper, frequency_domain::Bool)
    frequency_domain && throw(ArgumentError("taper applies only to time-domain generators (TD → FD)"))
    taper isa Tuple{Real, Real} ||
        throw(ArgumentError("taper must be a (start_width, end_width) tuple of reals, got $(repr(taper))"))
    a, b = taper
    isfinite(a) && isfinite(b) && a >= 0 && b >= 0 ||
        throw(ArgumentError("taper widths must be finite and nonnegative, got $(repr(taper))"))
    return (Float64(a), Float64(b))
end

approximant(w::FourierTransformed) = approximant(w.generator)
reference_frequency(w::FourierTransformed) = reference_frequency(w.generator)
minimum_frequency(w::FourierTransformed) = minimum_frequency(w.generator)
maximum_frequency(w::FourierTransformed) = maximum_frequency(w.generator)
spin_support(w::FourierTransformed) = spin_support(w.generator)
supports_tides(w::FourierTransformed) = supports_tides(w.generator)
is_differentiable(w::FourierTransformed) = is_differentiable(w.generator)
supports_frequency_domain(::FourierTransformed) = true
supports_time_domain(::FourierTransformed) = true
supports_mode_array(::FourierTransformed) = false
supports_amplitude_phase(::FourierTransformed) = false
validate_parameters(f::AbstractRange{Float64}, params, w::FourierTransformed) = validate_parameters(f, params, w.generator)

function Base.show(io::IO, w::FourierTransformed)
    print(io, "FourierTransformed(")
    show(io, w.generator)
    print(io, "; taper=")
    show(io, w.taper)
    return print(io, ")")
end

# The inner generator's single native domain, fixed at construction; the transform
# direction dispatches on it.
struct NativeFrequencyDomain end
struct NativeTimeDomain end
native_domain(w::FourierTransformed) = supports_frequency_domain(w.generator) ? NativeFrequencyDomain() : NativeTimeDomain()

domain_name(::NativeFrequencyDomain) = "frequency domain"
domain_name(::NativeTimeDomain) = "time domain"

# Hooks take raw coordinates and never transform: they reach the inner generator only in its domain.
native_generator(domain, w::FourierTransformed) = native_generator(domain, native_domain(w), w)
native_generator(::D, ::D, w::FourierTransformed) where {D} = w.generator
function native_generator(domain, native, w::FourierTransformed)
    throw(ArgumentError("backend hooks never transform: $(nameof(typeof(w.generator))) is native to the $(domain_name(native)), not the $(domain_name(domain)); call hphc on a typed grid or series instead"))
end

hphc_fd(f::AbstractRange{Float64}, params, w::FourierTransformed) =
    hphc_fd(f, params, native_generator(NativeFrequencyDomain(), w))
hphc_fd!(out::AbstractMatrix, f::AbstractRange{Float64}, params, w::FourierTransformed) =
    hphc_fd!(out, f, params, native_generator(NativeFrequencyDomain(), w))
hphc_td(t::AbstractVector{<:Real}, params, w::FourierTransformed; kwargs...) =
    hphc_td(t, params, native_generator(NativeTimeDomain(), w); kwargs...)
hphc_td!(out::AbstractMatrix, t::AbstractVector{<:Real}, params, w::FourierTransformed; kwargs...) =
    hphc_td!(out, t, params, native_generator(NativeTimeDomain(), w); kwargs...)
hphc_td(w::FourierTransformed, params; dt, kwargs...) =
    hphc_td(native_generator(NativeTimeDomain(), w), params; dt, kwargs...)

spectral_coordinates(grid::SpectralGrid) = (parent(grid), time_samples(grid))
spectral_coordinates(series::FrequencySeries) = (frequencies(series), time_samples(series))
temporal_coordinates(grid::TimeGrid) = parent(grid)
temporal_coordinates(series::TimeSeries) = times(series)

function check_no_keywords(kwargs)
    isempty(kwargs) ||
        throw(ArgumentError("the frequency-to-time transform takes no keyword arguments, got $(Tuple(keys(kwargs)))"))
    return nothing
end

# Allocating entry points. Univariate series are also `AbstractVector`s; their methods
# resolve the ambiguity with the series and untyped-coordinate methods.
hphc(grid::SpectralGrid, params, w::FourierTransformed) = spectral_hphc(native_domain(w), grid, params, w)
hphc(series::FrequencySeries, params, w::FourierTransformed) = spectral_hphc(native_domain(w), series, params, w)
hphc(series::FrequencySeries{<:Any, 1}, params, w::FourierTransformed) = spectral_hphc(native_domain(w), series, params, w)
hphc(grid::TimeGrid, params, w::FourierTransformed; kwargs...) = temporal_hphc(native_domain(w), grid, params, w; kwargs...)
hphc(series::TimeSeries, params, w::FourierTransformed; kwargs...) = temporal_hphc(native_domain(w), series, params, w; kwargs...)
hphc(series::TimeSeries{<:Any, 1}, params, w::FourierTransformed; kwargs...) = temporal_hphc(native_domain(w), series, params, w; kwargs...)
hphc(params, w::FourierTransformed; dt, kwargs...) = span_hphc(native_domain(w), params, w; dt, kwargs...)

spectral_hphc(::NativeFrequencyDomain, x, params, w::FourierTransformed) = hphc(x, params, w.generator)
spectral_hphc(::NativeTimeDomain, grid::SpectralGrid, params, w::FourierTransformed) =
    transformed_fd(spectral_coordinates(grid)..., params, w)
spectral_hphc(::NativeTimeDomain, series::FrequencySeries, params, w::FourierTransformed) =
    polarization_series(series, transformed_fd(spectral_coordinates(series)..., params, w))

temporal_hphc(::NativeTimeDomain, x, params, w::FourierTransformed; kwargs...) = hphc(x, params, w.generator; kwargs...)
function temporal_hphc(::NativeFrequencyDomain, grid::TimeGrid, params, w::FourierTransformed; kwargs...)
    check_no_keywords(kwargs)
    return transformed_td(temporal_coordinates(grid), params, w)
end
function temporal_hphc(::NativeFrequencyDomain, series::TimeSeries, params, w::FourierTransformed; kwargs...)
    check_no_keywords(kwargs)
    return polarization_series(series, transformed_td(temporal_coordinates(series), params, w))
end

span_hphc(::NativeTimeDomain, params, w::FourierTransformed; dt, kwargs...) = hphc(params, w.generator; dt, kwargs...)
function span_hphc(::NativeFrequencyDomain, params, w::FourierTransformed; dt, kwargs...)
    throw(ArgumentError("$(nameof(typeof(w.generator))) is a frequency-domain model without a time span of its own; evaluate the wrapper on a TimeGrid or TimeSeries"))
end

# Mutating entry points: native paths keep the inner generator's in-place hooks; transformed
# paths check the destination first, transform once and copy.
hphc!(out::AbstractMatrix, grid::SpectralGrid, params, w::FourierTransformed) = spectral_hphc!(native_domain(w), out, grid, params, w)
hphc!(out::AbstractMatrix, series::FrequencySeries, params, w::FourierTransformed) = spectral_hphc!(native_domain(w), out, series, params, w)
hphc!(out::AbstractMatrix, grid::TimeGrid, params, w::FourierTransformed; kwargs...) = temporal_hphc!(native_domain(w), out, grid, params, w; kwargs...)
hphc!(out::AbstractMatrix, series::TimeSeries, params, w::FourierTransformed; kwargs...) = temporal_hphc!(native_domain(w), out, series, params, w; kwargs...)

function hphc!(out::FrequencySeries, params, w::FourierTransformed)
    native_domain(w) isa NativeFrequencyDomain && return hphc!(out, params, w.generator)
    check_spectral_destination(out)
    spectral_hphc!(NativeTimeDomain(), parent(out), out, params, w)
    return out
end

function hphc!(out::TimeSeries, params, w::FourierTransformed; kwargs...)
    native_domain(w) isa NativeTimeDomain && return hphc!(out, params, w.generator; kwargs...)
    check_polarization_channels(out)
    temporal_hphc!(NativeFrequencyDomain(), parent(out), out, params, w; kwargs...)
    return out
end

spectral_hphc!(::NativeFrequencyDomain, out::AbstractMatrix, x, params, w::FourierTransformed) = hphc!(out, x, params, w.generator)
function spectral_hphc!(::NativeTimeDomain, out::AbstractMatrix, x, params, w::FourierTransformed)
    f, n = spectral_coordinates(x)
    check_destination(out, length(f))
    copyto!(out, transformed_fd(f, n, params, w))
    return out
end

temporal_hphc!(::NativeTimeDomain, out::AbstractMatrix, x, params, w::FourierTransformed; kwargs...) = hphc!(out, x, params, w.generator; kwargs...)
function temporal_hphc!(::NativeFrequencyDomain, out::AbstractMatrix, x, params, w::FourierTransformed; kwargs...)
    check_no_keywords(kwargs)
    t = temporal_coordinates(x)
    check_destination(out, length(t))
    copyto!(out, transformed_td(t, params, w))
    return out
end

# Phase factor of a time shift by `t`: bin `fk` is multiplied by `exp(2πi fk t)`.
shift_phase(h, fk, t) = h * cis(2π * fk * t)
function shift_phase_in_support(h, fk, t, lo, hi)
    x = shift_phase(h, fk, t)
    return lo <= fk <= hi ? x : zero(x)
end

apply_taper(::Nothing, ht::TimeSeries) = ht
function apply_taper(taper::NTuple{2, Float64}, ht::TimeSeries)
    # Weights depend only on the sample count and the host-constant `dt`, never on dual numbers.
    window = PlanckWindow(ht; start_width = taper[1], end_width = taper[2])
    # Rebuilding a series is inferred as `Union{DimArray, TimeSeries}`; same grid, so a series.
    return apply_window(window, ht)::TimeSeries
end

# TD → FD on the band `f` of an `n`-sample real FFT grid.
function transformed_fd(f::AbstractRange{Float64}, n::Union{Nothing, Integer}, params, w::FourierTransformed)
    n === nothing &&
        throw(ArgumentError("transforming a time-domain model needs the time length of the frequency grid; build it with time_samples"))
    df = step(f)
    dt = inv(n * df)
    ht = hphc_td(w.generator, params; dt)
    m = nsamples(ht)
    m <= n || throw(ArgumentError("the model spans $m samples at dt = $dt, more than the $n time samples of the frequency grid"))
    # Re-grid on host constants: a parameter-dependent start time must not reach the FFT scaling.
    samples = TimeSeries(parent(ht); sampling_interval = dt, channels = channels(ht))
    spectrum = parent(to_frequencydomain(pad(apply_taper(w.taper, samples); after = n - m)))
    offset = round(Int, first(f) / df)
    band = spectrum[(offset + 1):(offset + length(f)), :]
    lo, hi = frequency_bounds(w, f)
    # Reference phases to merger at t = 0 instead of the first model sample.
    return shift_phase_in_support.(band, f, -start_time(ht), lo, hi)
end

# FD → TD sampled exactly on the peak-relative times `t`.
function transformed_td(t::AbstractRange{<:Real}, params, w::FourierTransformed)
    n = length(t)
    n >= 2 || throw(ArgumentError("the frequency-to-time transform needs at least two time samples, got $n"))
    df = Float64(inv(n * step(t)))
    f = range(0.0; step = df, length = n ÷ 2 + 1)
    shifted = shift_phase.(hphc_fd(f, params, w.generator), f, first(t))
    spectrum = FrequencySeries(shifted; frequency_spacing = df, channels = (:plus, :cross), time_samples = n)
    return parent(to_timedomain(spectrum))
end
