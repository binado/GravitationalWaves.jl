"""
    InterpolatedPSD(frequencies, values; kind=:psd, interpolation=:linear)
    InterpolatedPSD(table::AbstractMatrix; kind=:psd, interpolation=:linear)
    InterpolatedPSD(path_or_io, delim::AbstractChar; kind=:psd, interpolation=:linear)
    InterpolatedPSD(name::Symbol; kind=:psd, interpolation=:linear)
    InterpolatedPSD(name::AbstractString; kind=:psd, interpolation=:linear)

A callable one-sided strain PSD interpolator, with frequencies in Hz and densities
in strain²/Hz. Call `curve(f; outside = :error)` to evaluate the PSD at frequency `f`
or broadcast `curve.(frequencies; outside = :error)` over a grid; the curve broadcasts
as a scalar. Frequencies outside the table throw `DomainError` by default; pass
`outside = :zero` to mark inactive bins for [`whitening_factor`](@ref) and
[`GaussianNoise`](@ref), which reject non-finite values, or `outside = :inf` for zero
weight when computing `1 ./ S` directly.

Use `kind = :asd` for strain/√Hz input; it is squared before interpolation.
`:linear` interpolates PSD against frequency; `:loglog` interpolates log PSD
against log frequency and requires positive table entries. Inputs are copied
to `Float64` vectors. The frequency table may be nonuniform.

Matrices and files must have exactly two columns: frequency and density.
File delimiters are passed directly to `DelimitedFiles.readdlm`; blank lines
and `#` comments are supported. No delimiter, header or unit conversion is inferred.
For a bundled curve name from `available_psds()`, the delimiter is supplied automatically.
"""
struct InterpolatedPSD
    frequencies::Vector{Float64}
    values::Vector{Float64}
    interpolation::Symbol

    function InterpolatedPSD(frequencies, values; kind = :psd, interpolation = :linear)
        length(frequencies) == length(values) >= 2 ||
            throw(ArgumentError("need at least two matching frequencies and densities"))
        kind in (:psd, :asd) || throw(ArgumentError("kind must be :psd or :asd"))
        interpolation in (:linear, :loglog) ||
            throw(ArgumentError("interpolation must be :linear or :loglog"))
        f, s = collect(Float64, frequencies), collect(Float64, values)
        all(isfinite, f) && all(>=(0), f) && all(>(0), diff(f)) ||
            throw(ArgumentError(
                "frequencies must be finite, nonnegative and strictly increasing",
            ))
        all(isfinite, s) && all(>=(0), s) ||
            throw(ArgumentError("densities must be finite and nonnegative"))
        kind === :asd && (s .^= 2)
        if interpolation === :loglog
            first(f) > 0 && all(>(0), s) ||
                throw(ArgumentError(
                    "loglog interpolation requires positive frequencies and densities",
                ))
        end
        return new(f, s, interpolation)
    end
end

Base.broadcastable(curve::InterpolatedPSD) = Ref(curve)

function InterpolatedPSD(table::AbstractMatrix; kind = :psd, interpolation = :linear)
    size(table, 2) == 2 ||
        throw(ArgumentError("expected two columns: frequency and density"))
    return InterpolatedPSD(table[:, 1], table[:, 2]; kind, interpolation)
end

function InterpolatedPSD(
    source::Union{AbstractString, IO},
    delim::AbstractChar;
    kind = :psd,
    interpolation = :linear,
)
    table = readdlm(source, delim, Float64; comments = true)::Matrix{Float64}
    return InterpolatedPSD(table; kind, interpolation)
end

function (curve::InterpolatedPSD)(f::Real; outside = :error)
    outside in (:error, :zero, :inf) ||
        throw(ArgumentError("outside must be :error, :zero or :inf"))
    x, y = curve.frequencies, curve.values
    if !(first(x) <= f <= last(x))
        outside === :zero && return 0.0
        outside === :inf && return Inf
        throw(DomainError(f, "frequency outside PSD coverage"))
    end
    i = min(searchsortedlast(x, f), length(x) - 1)
    if curve.interpolation === :loglog
        w = log(f / x[i]) / log(x[i + 1] / x[i])
        return exp((1 - w) * log(y[i]) + w * log(y[i + 1]))
    end
    w = (f - x[i]) / (x[i + 1] - x[i])
    return (1 - w) * y[i] + w * y[i + 1]
end

"""`asd(f, curve::InterpolatedPSD; outside = :error)` evaluates the square root of `curve(f; outside)`."""
asd(f::Real, curve::InterpolatedPSD; outside = :error) = sqrt(curve(f; outside))

# Integral of `curve(f)^2` from `low` to `high`. Simpson's rule between the points of the table is
# exact for linear interpolation, where the integrand is a parabola.
function _integrate_square(curve::InterpolatedPSD, low, high)
    x = curve.frequencies
    edges = [low; x[(searchsortedlast(x, low) + 1):(searchsortedfirst(x, high) - 1)]; high]
    squares = abs2.(curve.(edges))
    middles = abs2.(curve.((edges[begin:(end - 1)] .+ edges[(begin + 1):end]) ./ 2))
    return sum(
        diff(edges) .*
            (squares[begin:(end - 1)] .+ 4 .* middles .+ squares[(begin + 1):end]),
    ) /
        6
end

"""
    smooth_psd(curve::InterpolatedPSD, frequencies, width) -> InterpolatedPSD

Average `curve` over a window of `width` Hz around each of the increasing `frequencies`, as the
root mean square

```math
\\bar S(f) = \\left[\\frac{1}{w}\\int_{f-w/2}^{f+w/2} S(f')^2\\,df'\\right]^{1/2}.
```

Use it to predict the noise of data averaged over frequency bins centered on `frequencies`. The
variance of a cross-correlation averaged over a bin is the mean of ``S_a S_b``, which is
``\\bar S^2`` for two detectors with the same curve, so narrow lines raise the noise of their bin by
the power they hold. The mean of ``S`` itself is too small there. For different curves,
``\\bar S_a \\bar S_b`` is an upper bound.

`width` is one number, or one per frequency for bins of different widths. The result is tabulated
at `frequencies` and interpolated linearly in between, where it is not an average. Frequencies whose
window the table of `curve` does not cover are left out, so the result does not cover them either.

It describes the average, not the noise itself: draw simulated noise from `curve`.
"""
function smooth_psd(curve::InterpolatedPSD, frequencies, width)
    widths = Float64.(width)
    all(isfinite, widths) && all(>(0), widths) ||
        throw(ArgumentError("width must be positive and finite"))
    windows = tuple.(Float64.(frequencies), widths)
    covered = filter(Base.Fix1(_covers, curve), windows)
    length(covered) >= 2 ||
        throw(ArgumentError("the curve must cover the windows of at least two frequencies"))
    values = map(covered) do (f, w)
        sqrt(_integrate_square(curve, f - w / 2, f + w / 2) / w)
    end
    return InterpolatedPSD(first.(covered), values)
end

function _covers(curve::InterpolatedPSD, (f, w))
    return first(curve.frequencies) <= f - w / 2 && f + w / 2 <= last(curve.frequencies)
end
