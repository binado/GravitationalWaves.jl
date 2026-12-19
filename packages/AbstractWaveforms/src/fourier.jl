"""
    FourierTransformed(generator; taper = nothing) <: AbstractWaveformGenerator{D}

Reverse the output domain of `generator`. Load an AbstractFFTs backend such as FFTW.

For a time-domain model, `hphc(f, params, wrapper; time_samples)` samples its own
span at `dt = 1/(time_samples * step(f))`, optionally applies a Planck taper
`(start_width, end_width)` in seconds, pads and transforms with GWSeries. The model
must fit in the transform. The returned band is referenced to merger and masked to
the model's frequency bounds. `time_samples` is required, as a keyword or recorded in
a `SpectralGrid`: a band alone does not determine the sampling rate.

For a frequency-domain model, `hphc(t, params, wrapper)` evaluates the dual spectrum
from DC, shifts to the first time and inverts with GWSeries. Content longer than
`length(t) * step(t)` wraps around.

Wrappers cannot nest. `taper` must be a tuple of two finite, nonnegative widths and
applies only to time-domain models. A wrapper has a [`domain`](@ref) but is the
exception to the interface of [`AbstractWaveformGenerator`](@ref): it has no matrix form
`polarizations(x, params, wrapper)`, no model span, and no modes or amplitude and phase.
"""
struct FourierTransformed{
    D <: AbstractDomain,
    G <: AbstractWaveformGenerator,
    T <: Union{Nothing, NTuple{2, Float64}},
} <:
    AbstractWaveformGenerator{D}
    generator::G
    taper::T

    function FourierTransformed(
        g::AbstractWaveformGenerator{FrequencyDomain};
        taper = nothing,
    )
        g isa FourierTransformed &&
            throw(ArgumentError("FourierTransformed wrappers cannot nest"))
        t = checked_taper(taper, true)
        return new{TimeDomain, typeof(g), typeof(t)}(g, t)
    end

    function FourierTransformed(g::AbstractWaveformGenerator{TimeDomain}; taper = nothing)
        g isa FourierTransformed &&
            throw(ArgumentError("FourierTransformed wrappers cannot nest"))
        t = checked_taper(taper, false)
        return new{FrequencyDomain, typeof(g), typeof(t)}(g, t)
    end
end

checked_taper(::Nothing, ::Bool) = nothing
function checked_taper(taper, frequency_domain::Bool)
    frequency_domain &&
        throw(ArgumentError("taper applies only to time-domain generators (TD → FD)"))
    taper isa Tuple{Real, Real} ||
        throw(ArgumentError(
            "taper must be a (start_width, end_width) tuple of reals, got $(repr(taper))",
        ))
    a, b = taper
    isfinite(a) && isfinite(b) && a >= 0 && b >= 0 ||
        throw(ArgumentError(
            "taper widths must be finite and nonnegative, got $(repr(taper))",
        ))
    return (Float64(a), Float64(b))
end

approximant(w::FourierTransformed) = approximant(w.generator)
reference_frequency(w::FourierTransformed) = reference_frequency(w.generator)
minimum_frequency(w::FourierTransformed) = minimum_frequency(w.generator)
maximum_frequency(w::FourierTransformed) = maximum_frequency(w.generator)
spin_support(w::FourierTransformed) = spin_support(w.generator)
supports_tides(w::FourierTransformed) = supports_tides(w.generator)
is_differentiable(w::FourierTransformed) = is_differentiable(w.generator)
# `x` is in the wrapper's output domain; the inner validator expects the dual coordinates.
function validate_parameters(x::AbstractRange{<:Real}, params, w::FourierTransformed)
    return validate_parameters(inner_coordinates(x, w), params, w.generator)
end

function inner_coordinates(x, ::FourierTransformed{TimeDomain})
    n = length(TimeGrid(x))
    n >= 2 ||
        throw(ArgumentError(
            "the frequency-to-time transform needs at least two time samples, got $n",
        ))
    return dual_frequencies(x)
end

function inner_coordinates(x, ::FourierTransformed{FrequencyDomain})
    check_frequency_grid(x; require_dc = false)
    # A nominal time grid: the FFT length is not known here, and does not affect parameters.
    return range(
        zero(float(step(x)));
        step = inv(2 * float(last(x))),
        length = round(Int, 2 * last(x) / step(x)),
    )
end

function dual_frequencies(t)
    n = length(t)
    df = inv(n * float(step(t)))
    return range(zero(df); step = df, length = n ÷ 2 + 1)
end

function Base.show(io::IO, w::FourierTransformed)
    print(io, "FourierTransformed(")
    show(io, w.generator)
    print(io, "; taper=")
    show(io, w.taper)
    return print(io, ")")
end

function hphc(params, ::FourierTransformed; dt, kwargs...)
    throw(ArgumentError("a Fourier transform needs explicit output coordinates"))
end

function hphc!(
    out::AbstractMatrix,
    x::AbstractVector{<:Real},
    params,
    w::FourierTransformed;
    kwargs...,
)
    check_destination(out, length(x))
    return copyto!(out, parent(hphc(x, params, w; kwargs...)))
end

function hphc!(out::FrequencySeries, params, w::FourierTransformed{FrequencyDomain})
    check_spectral_destination(out)
    hphc!(parent(out), frequencies(out), params, w; time_samples = time_samples(out))
    return out
end

# Phase factor of a time shift by `t`: bin `fk` is multiplied by `exp(2πi fk t)`.
shift_phase(h, fk, t) = h * cis(oftype(float(fk * t), 2π) * fk * t)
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
function frequency_waveform(
    f,
    params,
    w::FourierTransformed{FrequencyDomain};
    time_samples = nothing,
)
    time_samples === nothing &&
        throw(ArgumentError(
            "transforming a time-domain model needs the FFT length: pass time_samples, or a SpectralGrid or FrequencySeries that records it",
        ))
    df = step(f)
    n = time_samples
    grid = SpectralGrid(f; time_samples = n)
    dt = inv(n * df)
    ht = hphc(params, w.generator; dt)
    m = nsamples(ht)
    m <= n ||
        throw(ArgumentError(
            "the model spans $m samples at dt = $dt, more than the $n time samples of the frequency grid",
        ))
    # Re-grid on host constants: a parameter-dependent start time must not reach the FFT scaling.
    samples = TimeSeries(parent(ht); sampling_interval = dt, channels = channels(ht))
    spectrum = parent(to_frequencydomain(pad(apply_taper(w.taper, samples); after = n - m)))
    offset = round(Int, first(f) / df)
    band = spectrum[(offset + 1):(offset + length(f)), :]
    lo, hi = frequency_bounds(w, f)
    # Reference phases to merger at t = 0 instead of the first model sample.
    data = shift_phase_in_support.(band, f, -start_time(ht), lo, hi)
    return FrequencySeries(data, grid, (:plus, :cross))
end

# FD → TD sampled exactly on the peak-relative times `t`.
function time_waveform(grid, params, w::FourierTransformed{TimeDomain})
    t = parent(grid)
    n = length(t)
    n >= 2 ||
        throw(ArgumentError(
            "the frequency-to-time transform needs at least two time samples, got $n",
        ))
    f = dual_frequencies(t)
    df = step(f)
    shifted = shift_phase.(polarizations(f, params, w.generator), f, first(t))
    spectrum = FrequencySeries(
        shifted;
        frequency_spacing = df,
        channels = (:plus, :cross),
        time_samples = n,
    )
    return TimeSeries(parent(to_timedomain(spectrum)), grid, (:plus, :cross))
end
