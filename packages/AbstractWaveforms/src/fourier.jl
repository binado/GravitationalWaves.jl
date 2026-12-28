"""
    FourierTransformed(generator::AbstractWaveformGenerator{TimeDomain}; ntimes, taper = nothing)
    FourierTransformed(generator::AbstractWaveformGenerator{FrequencyDomain})

Reverse the output domain of `generator`. Load an AbstractFFTs backend such as FFTW.

For a time-domain model, `hphc(f, params, wrapper)` samples its own
span at `dt = 1/(ntimes * step(f))`, optionally applies a [`planck_window`](@ref) of widths
`(start_width, end_width)` in seconds, pads to `ntimes` samples and computes `dt * rfft`. The model
must fit in the transform. The returned band is referenced to merger and masked to
the model's frequency bounds. The FFT length `ntimes` is required: a band alone does not determine
the sampling rate.

For a frequency-domain model, `hphc(t, params, wrapper)` evaluates the dual spectrum
from DC, shifts to the first time and computes `irfft / dt`. Content longer than
`length(t) * step(t)` wraps around.

Wrappers cannot nest. `taper` must be a tuple of two finite, nonnegative widths. Both keywords
apply only to time-domain models. A wrapper has a [`domain`](@ref) but no model span, and no
modes or amplitude and phase.
"""
struct FourierTransformed{
    D <: AbstractDomain,
    G <: AbstractWaveformGenerator,
    T <: Union{Nothing, NTuple{2, Float64}},
    N <: Union{Nothing, Int},
} <:
    AbstractWaveformGenerator{D}
    generator::G
    taper::T
    ntimes::N

    function FourierTransformed(
        g::AbstractWaveformGenerator{FrequencyDomain};
        taper = nothing,
        ntimes = nothing,
    )
        g isa FourierTransformed &&
            throw(ArgumentError("FourierTransformed wrappers cannot nest"))
        isnothing(taper) && isnothing(ntimes) ||
            throw(ArgumentError(
                "taper and ntimes apply only to time-domain generators (TD → FD)",
            ))
        return new{TimeDomain, typeof(g), Nothing, Nothing}(g, nothing, nothing)
    end

    function FourierTransformed(
        g::AbstractWaveformGenerator{TimeDomain};
        ntimes::Integer,
        taper = nothing,
    )
        g isa FourierTransformed &&
            throw(ArgumentError("FourierTransformed wrappers cannot nest"))
        ntimes >= 2 ||
            throw(ArgumentError("ntimes must be at least two time samples, got $ntimes"))
        t = checked_taper(taper)
        return new{FrequencyDomain, typeof(g), typeof(t), Int}(g, t, ntimes)
    end
end

approximant(w::FourierTransformed) = approximant(w.generator)
fref(w::FourierTransformed) = fref(w.generator)
fmin(w::FourierTransformed) = fmin(w.generator)
fmax(w::FourierTransformed) = fmax(w.generator)
spin_support(w::FourierTransformed) = spin_support(w.generator)
supports_tides(w::FourierTransformed) = supports_tides(w.generator)
isdifferentiable(w::FourierTransformed) = isdifferentiable(w.generator)

function hphc(params, ::FourierTransformed; dt, kwargs...)
    throw(ArgumentError("a Fourier transform needs explicit output coordinates"))
end

function Base.show(io::IO, w::FourierTransformed{TimeDomain})
    return print(io, "FourierTransformed(", w.generator, ")")
end
function Base.show(io::IO, w::FourierTransformed{FrequencyDomain})
    print(io, "FourierTransformed(", w.generator)
    return print(io, "; ntimes=", w.ntimes, ", taper=", w.taper, ")")
end

# Time domain → frequency domain

function polarizations(
    f::AbstractRange{<:Real},
    params,
    w::FourierTransformed{FrequencyDomain},
)
    ntimes = w.ntimes::Int
    bins = band_bins(f, ntimes)
    dt = inv(ntimes * step(f))
    (; t, h) = hphc(params, w.generator; dt)
    spectrum = scaled_rfft(taper_and_pad(h, w.taper, ntimes, dt), dt)
    band = view(spectrum, bins, :)
    # The FFT places the first sample at zero; put it back at `first(t)`, so that merger is at zero.
    lo, hi = frequency_bounds(w, f)
    return mask_outside.(shift_time.(band, f, first(t)), f, lo, hi)
end

# Rows of the band `f` in the real FFT of `ntimes` samples, whose first row is zero frequency.
function band_bins(f, ntimes)
    df = step(f)
    offset = round(Int, first(f) / df)
    isapprox(first(f), offset * df; atol = 1.0e-6 * df) ||
        throw(ArgumentError("the frequencies must lie on the bins of the transform"))
    offset + length(f) <= ntimes ÷ 2 + 1 ||
        throw(DimensionMismatch("the band exceeds the spectrum of $ntimes samples"))
    return (offset + 1):(offset + length(f))
end

# Taper the samples `h` and append zeros up to `ntimes` rows, in the storage type of `h`.
function taper_and_pad(h, taper, ntimes, dt)
    n = size(h, 1)
    n <= ntimes ||
        throw(ArgumentError(
            "the model spans $n samples at dt = $dt, more than the $ntimes time samples of the frequency grid",
        ))
    weights = taper_weights(taper, n, dt)
    T = promote_type(eltype(h), eltype(weights))
    padded = fill!(similar(h, T, (ntimes, 2)), zero(T))
    padded[1:n, :] .= weights .* h
    return padded
end

# Frequency domain → time domain, sampled exactly on the peak-relative times `t`

function polarizations(t::AbstractRange{<:Real}, params, w::FourierTransformed{TimeDomain})
    n = length(t)
    n >= 2 ||
        throw(ArgumentError(
            "the frequency-to-time transform needs at least two time samples, got $n",
        ))
    f = dual_frequencies(t)
    spectrum = polarizations(f, params, w.generator)
    # The inverse FFT starts at zero, so advance the signal by `first(t)`.
    return scaled_irfft(shift_time.(spectrum, f, -first(t)), n, n * step(f))
end

# Frequencies of the real FFT of samples at the times `t`.
function dual_frequencies(t)
    n = length(t)
    df = inv(n * float(step(t)))
    return range(zero(df); step = df, length = n ÷ 2 + 1)
end

# Spectrum value `h` at frequency `f`, for the signal delayed by `t`.
shift_time(h, f, t) = h * cis(-oftype(float(f * t), 2π) * f * t)

mask_outside(h, f, lo, hi) = lo <= f <= hi ? h : zero(h)

# Tapering

checked_taper(::Nothing) = nothing
function checked_taper(taper)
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

# Weights depend only on the sample count and the host-constant `dt`, never on dual numbers.
taper_weights(::Nothing, n, dt) = true
function taper_weights((start_width, end_width)::NTuple{2, Float64}, n, dt)
    return planck_window(n, dt; start_width, end_width)
end

"""
    planck_window(n, dt; start_width, end_width) -> Vector

Planck taper for `n` samples spaced by `dt`. Widths are transition durations in seconds, anchored
at the first and last samples; zero disables an edge. Their sum must not exceed `(n - 1) * dt`.
Apply it as `window .* x`.
"""
function planck_window(n::Integer, dt::Real; start_width::Real, end_width::Real)
    dt, start, stop = promote(float(dt), start_width, end_width)
    isfinite(start) && start >= 0 && isfinite(stop) && stop >= 0 ||
        throw(ArgumentError("taper widths must be finite and nonnegative"))
    start + stop <= max(n - 1, 0) * dt ||
        throw(ArgumentError("taper widths must fit between the first and last samples"))
    return [planck_edge(i - 1, dt, start) * planck_edge(n - i, dt, stop) for i in 1:n]
end

# Rising Planck transition, with endpoint guards and an overflow-safe logistic.
function planck_transition(x)
    x <= 0 && return zero(x)
    x >= 1 && return one(x)
    z = inv(x) - inv(one(x) - x)
    if z > 0
        e = exp(-z)
        return e / (one(e) + e)
    end
    return inv(one(z) + exp(z))
end

# Weight `k` samples from an edge whose transition lasts `width` seconds.
planck_edge(k, dt, width) = iszero(width) ? one(dt) : planck_transition(k * dt / width)

# Real FFTs

# Scaled transforms along the samples. FFTW supports neither dual numbers nor Mooncake, so package
# extensions add derivative rules to these two functions.
function scaled_rfft(a::AbstractMatrix{<:Real}, scale::Real)
    check_fft_backend(AbstractFFTs.plan_rfft, a, 1)
    h = rfft(a, 1)
    # Scale in place, unless `scale` has the higher precision.
    fits = promote_type(eltype(h), typeof(scale)) === eltype(h)
    return fits ? (h .*= scale) : h .* scale
end

function scaled_irfft(a::AbstractMatrix{<:Complex}, n::Integer, scale::Real)
    check_fft_backend(AbstractFFTs.plan_brfft, a, n, 1)
    return irfft(a, n, 1) .* scale
end

# Without a backend, the generic fallbacks of AbstractFFTs recurse until the stack overflows.
function check_fft_backend(plan, a, args...)
    types = typeof((a, args...))
    hasmethod(plan, types) && parentmodule(which(plan, types)) !== AbstractFFTs ||
        throw(ArgumentError(
            "no AbstractFFTs backend is loaded for $(typeof(a)); load one, for example `using FFTW`",
        ))
    return nothing
end
