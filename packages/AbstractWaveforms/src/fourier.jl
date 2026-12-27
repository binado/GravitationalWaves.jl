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

approximant(w::FourierTransformed) = approximant(w.generator)
fref(w::FourierTransformed) = fref(w.generator)
fmin(w::FourierTransformed) = fmin(w.generator)
fmax(w::FourierTransformed) = fmax(w.generator)
spin_support(w::FourierTransformed) = spin_support(w.generator)
supports_tides(w::FourierTransformed) = supports_tides(w.generator)
isdifferentiable(w::FourierTransformed) = isdifferentiable(w.generator)
waveform_parameters(w::FourierTransformed, params) = waveform_parameters(
    w.generator,
    params,
)
# The value belongs to the inner generator.
waveform_parameters(
    w::FourierTransformed,
    p::AbstractPreparedParameters,
) = waveform_parameters(w.generator, p)

function dual_frequencies(t)
    n = length(t)
    df = inv(n * float(step(t)))
    return range(zero(df); step = df, length = n ÷ 2 + 1)
end

Base.show(io::IO, w::FourierTransformed{TimeDomain}) = print(
    io,
    "FourierTransformed(",
    w.generator,
    ")",
)
Base.show(io::IO, w::FourierTransformed{FrequencyDomain}) = print(
    io,
    "FourierTransformed(",
    w.generator,
    "; ntimes=",
    w.ntimes,
    ", taper=",
    w.taper,
    ")",
)

function hphc(params, ::FourierTransformed; dt, kwargs...)
    throw(ArgumentError("a Fourier transform needs explicit output coordinates"))
end

# Phase factor of a time shift by `t`: bin `fk` is multiplied by `exp(2πi fk t)`.
shift_phase(h, fk, t) = h * cis(oftype(float(fk * t), 2π) * fk * t)
function shift_phase_in_support(h, fk, t, lo, hi)
    x = shift_phase(h, fk, t)
    return lo <= fk <= hi ? x : zero(x)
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

apply_taper(::Nothing, h, dt) = h
# Weights depend only on the sample count and the host-constant `dt`, never on dual numbers.
apply_taper((start_width, end_width)::NTuple{2, Float64}, h, dt) = planck_window(
    size(h, 1),
    dt;
    start_width,
    end_width,
) .*
    h

# Scaled transforms along the samples. FFTW supports neither dual numbers nor Mooncake, so package
# extensions add derivative rules to these two functions.
function scaled_rfft(a::AbstractMatrix{<:Real}, scale::Real)
    check_fft_backend(AbstractFFTs.plan_rfft, a, 1)
    return rfft(a, 1) .* scale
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

# TD → FD on the band `f` of an `n`-sample real FFT grid.
function polarizations(
    f::AbstractRange{<:Real},
    params,
    w::FourierTransformed{FrequencyDomain},
)
    ntimes = w.ntimes
    df = step(f)
    offset = round(Int, first(f) / df)
    isapprox(first(f), offset * df; atol = 1.0e-6 * df) ||
        throw(ArgumentError("the frequencies must lie on the bins of the transform"))
    offset + length(f) <= ntimes ÷ 2 + 1 ||
        throw(DimensionMismatch("the band exceeds the spectrum of $ntimes samples"))
    dt = inv(ntimes * df)
    (; t, h) = hphc(params, w.generator; dt)
    m = size(h, 1)
    m <= ntimes ||
        throw(ArgumentError(
            "the model spans $m samples at dt = $dt, more than the $ntimes time samples of the frequency grid",
        ))
    padded = vcat(apply_taper(w.taper, h, dt), zeros(eltype(h), ntimes - m, 2))
    band = scaled_rfft(padded, dt)[(offset + 1):(offset + length(f)), :]
    lo, hi = frequency_bounds(w, f)
    # Reference phases to merger at t = 0 instead of the first model sample.
    return shift_phase_in_support.(band, f, -first(t), lo, hi)
end

# FD → TD sampled exactly on the peak-relative times `t`.
function polarizations(t::AbstractRange{<:Real}, params, w::FourierTransformed{TimeDomain})
    n = length(t)
    n >= 2 ||
        throw(ArgumentError(
            "the frequency-to-time transform needs at least two time samples, got $n",
        ))
    f = dual_frequencies(t)
    shifted = shift_phase.(polarizations(f, params, w.generator), f, first(t))
    return scaled_irfft(shifted, n, n * step(f))
end
