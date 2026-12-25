# Matched-filtering operations on plain arrays and a whitening factor `W`.
#
# Conventions (defined in GWNoise): data are `(nf, nc)` complex one-sided
# frequency-domain arrays (a single channel may be an `(nf,)` vector); `W` is
# `L⁻¹` with `L L† = S` per bin, either `(nf, nc)` real (diagonal, `1/√S`, or an
# `(nf,)` vector for one channel) or `(nc, nc, nf)` lower triangular (blocks).
# Bins where `W` is zero are inactive. Kernels check no shapes or values.

"""
    NoiseMetric(S, df; channels = nothing)
    NoiseMetric(S::Tuple, df; channels = nothing)
    NoiseMetric(S::NamedTuple, df)
    NoiseMetric(psd, f::AbstractRange; channels = nothing)
    NoiseMetric(psds::Tuple, f::AbstractRange; channels = nothing)
    NoiseMetric(psds::NamedTuple, f::AbstractRange)
    NoiseMetric(; W, df, channels = nothing)

Noise-weighted inner product defined by a whitening factor `W = L⁻¹` (`L L† = S`, zero on
inactive bins), a finite positive frequency spacing `df`, and optional channel names
`channels::Union{Nothing, Tuple{Vararg{Symbol}}}`.

Positional constructors take one-sided PSDs `S` in strain²/Hz and compute `W` internally:
- `S::AbstractVecOrMat{<:Real}` for one channel (`(nf,)`) or independent channels (`(nf, nc)`).
- `S::AbstractArray{<:Number, 3}` for correlated channels (`(nc, nc, nf)` Hermitian per bin).
- `S::Tuple` or `NamedTuple` of per-channel PSD vectors stacked into `(nf, nc)`.
- `psd`, `psds::Tuple`, or `psds::NamedTuple` with a uniform frequency range `f::AbstractRange`
  for callable PSDs (such as `GWNoise.InterpolatedPSD`), using `df = step(f)`. They are
  evaluated at every point of `f`, so an interpolated PSD must cover the whole range.
- `NoiseMetric(noise)`, `NoiseMetric((noise1, noise2))`, or `NoiseMetric((; H1 = noise1, L1 = noise2))`
  for `GWNoise.GaussianNoise` models, available when `GWNoise` is loaded, using `df = step(noise)`.
- `NoiseMetric(S::FrequencySeries)` for PSDs stored in a `GWSeries.FrequencySeries`, available when
  `GWSeries` is loaded, using `df = step(S)`.

`NamedTuple` and `FrequencySeries` constructors record the channel names; the others take `channels`.

Use the keyword constructor `NoiseMetric(; W, df, channels = nothing)` to wrap an
already-computed whitening factor `W` by reference without recomputation. Do not pass `W`
positionally: a real `W` would be read as a PSD without an error.

Call `metric(a, b)` for the real noise-weighted inner product `Re⟨a, b⟩` (`inner(a, b, metric)`
after checking both shapes with `check_shape`), `dot(a, metric, b)` for the complex inner product
`4df Σₖ (W aₖ)† (W bₖ)` (conjugating the first argument), and `whiten(d, metric)` /
`whiten!(out, d, metric)` to apply `W`.

For independent channels, `metric[i]` or `metric[:H1]` returns a single-channel metric for `(nf,)`
data, and `metric[is]` or `metric[(:H1, :L1)]` one for `(nf, length(is))` data; selections from an
`(nf, nc)` metric are views of its `W`. Correlated metrics throw an `ArgumentError`. Selecting by
`Symbol` needs a named metric.

When `GWSeries` is loaded, methods that take a metric check every `FrequencySeries` argument against
its bin count, spacing and channel names, and check two series against each other for equal grids,
epochs and channel names. A metric without `channels` does not check names. Its starting frequency is
not stored, so the caller must ensure that the data cover the band of the PSD. Plain arrays carry no
labels and are matched by position.
"""
struct NoiseMetric{WT, T <: Real, C <: Union{Nothing, Tuple{Vararg{Symbol}}}}
    W::WT
    df::T
    channels::C
    function NoiseMetric{WT, T, C}(W::WT, df::T, channels::C) where {WT, T <: Real, C <:
        Union{Nothing, Tuple{Vararg{Symbol}}}}
        filter_structure(W)
        isfinite(df) && df > 0 || throw(ArgumentError("df must be finite and positive"))
        if channels !== nothing
            length(channels) == whitening_nchannels(W) ||
                throw(DimensionMismatch(
                    "channel count $(length(channels)) differs from whitening factor channels $(whitening_nchannels(W))",
                ))
            allunique(channels) || throw(ArgumentError("channel names must be unique"))
        end
        return new{WT, T, C}(W, df, channels)
    end
end

function _normalize_channels(channels)
    channels === nothing && return nothing
    channels isa Symbol && return (channels,)
    names = Tuple(channels)
    all(c -> c isa Symbol, names) || throw(ArgumentError("channel names must be Symbols"))
    return names
end

# Function barrier: the names have a concrete type here even if the caller's were not inferred.
_build_metric(W::WT, df::T, names::C) where {WT, T <: Real, C <:
    Union{Nothing, Tuple{Vararg{Symbol}}}} = NoiseMetric{WT, T, C}(W, df, names)

function NoiseMetric(; W, df::Real, channels = nothing)
    return _build_metric(W, df, _normalize_channels(channels))
end

Base.:(==)(a::NoiseMetric, b::NoiseMetric) = a.df == b.df &&
    a.channels == b.channels &&
    a.W == b.W
Base.hash(m::NoiseMetric, h::UInt) = hash(
    m.W,
    hash(m.channels, hash(m.df, hash(:NoiseMetric, h))),
)

_inverse_sqrt_psd(s::Real) = iszero(s) ? zero(float(s)) : inv(sqrt(float(s)))

function _check_diagonal_psd(S::AbstractVecOrMat{<:Real})
    all(isfinite, S) && all(>=(0), S) ||
        throw(ArgumentError("PSDs must be finite and nonnegative"))
    return nothing
end

function _whitening_from_psd(S::AbstractVecOrMat{<:Real})
    _check_diagonal_psd(S)
    return _inverse_sqrt_psd.(S)
end

function _whitening_from_psd(S::AbstractArray{<:Number, 3})
    Base.require_one_based_indexing(S)
    nc, nc2, nf = size(S)
    nc == nc2 ||
        throw(DimensionMismatch(
            "spectral matrices must have shape (channel, channel, frequency)",
        ))
    T = typeof(float(zero(real(eltype(S)))))
    W = zeros(Complex{T}, nc, nc, nf)
    for k in axes(S, 3)
        block = Matrix{Complex{T}}(S[:, :, k])
        all(isfinite, block) && ishermitian(block) ||
            throw(ArgumentError("spectral matrix at bin $k must be finite and Hermitian"))
        all(iszero, block) && continue
        factor = try
            cholesky(Hermitian(block))
        catch err
            err isa PosDefException || rethrow()
            throw(ArgumentError("spectral matrix at bin $k is not positive definite"))
        end
        W[:, :, k] = inv(LowerTriangular(factor.L))
    end
    return eltype(S) <: Real ? real.(W) : W
end

function NoiseMetric(S::AbstractVecOrMat{<:Real}, df::Real; channels = nothing)
    return NoiseMetric(; W = _whitening_from_psd(S), df, channels)
end

function NoiseMetric(S::AbstractArray{<:Number, 3}, df::Real; channels = nothing)
    return NoiseMetric(; W = _whitening_from_psd(S), df, channels)
end

function NoiseMetric(S::Tuple{Vararg{AbstractVector{<:Real}}}, df::Real; channels = nothing)
    isempty(S) && throw(ArgumentError("need at least one PSD vector"))
    nf = length(first(S))
    for s in S
        length(s) == nf ||
            throw(DimensionMismatch("PSD vector lengths differ: $(length(s)) vs $nf"))
    end
    return NoiseMetric(reduce(hcat, S), df; channels)
end

function NoiseMetric(
    S::NamedTuple{K, <:Tuple{Vararg{AbstractVector{<:Real}}}},
    df::Real,
) where {K}
    isempty(S) && throw(ArgumentError("need at least one PSD vector"))
    return NoiseMetric(values(S), df; channels = K)
end

_eval_metric_psd(curve, f) = float.(curve.(f))

function NoiseMetric(psd, f::AbstractRange{<:Real}; channels = nothing)
    return NoiseMetric(_eval_metric_psd(psd, f), step(f); channels)
end

function NoiseMetric(
    ::Union{AbstractArray, Tuple{AbstractArray, Vararg{AbstractArray}}},
    ::AbstractRange{<:Real};
    channels = nothing,
)
    throw(ArgumentError(
        "sampled PSD arrays take the bin spacing: pass `step(f)` instead of `f`",
    ))
end

function NoiseMetric(psds::Tuple, f::AbstractRange{<:Real}; channels = nothing)
    isempty(psds) && throw(ArgumentError("need at least one PSD"))
    columns = map(Base.Fix2(_eval_metric_psd, f), psds)
    return NoiseMetric(reduce(hcat, columns), step(f); channels)
end

function NoiseMetric(psds::NamedTuple{K}, f::AbstractRange{<:Real}) where {K}
    isempty(psds) && throw(ArgumentError("need at least one PSD"))
    return NoiseMetric(values(psds), f; channels = K)
end

# How a whitening array `W` is read. Extend `filter_structure` to opt in a new storage form.
abstract type FilterStructure end
"""Independent channels: one real weight per bin and channel, `W = 1/√S`."""
struct DiagonalFilter <: FilterStructure end
"""Correlated channels: a lower-triangular `nc × nc` factor per bin, bins independent."""
struct BlockFilter <: FilterStructure end

filter_structure(::AbstractVector{<:Real}) = DiagonalFilter()
filter_structure(::AbstractMatrix{<:Real}) = DiagonalFilter()
filter_structure(::AbstractArray{<:Number, 3}) = BlockFilter()

function _channel_index(metric::NoiseMetric, name::Symbol)
    metric.channels === nothing &&
        throw(ArgumentError("cannot index unnamed NoiseMetric by Symbol"))
    idx = findfirst(==(name), metric.channels)
    idx === nothing && throw(KeyError(name))
    return idx
end

_sliced_channels(::Nothing, ::Any) = nothing
_sliced_channels(ch::Tuple, c::Integer) = (ch[c],)
_sliced_channels(ch::Tuple, cs::AbstractVector{<:Integer}) = Tuple(ch[i] for i in cs)

function Base.getindex(metric::NoiseMetric, c::Integer)
    return _slice_metric(filter_structure(metric.W), metric, c)
end
function Base.getindex(metric::NoiseMetric, cs::AbstractVector{<:Integer})
    isempty(cs) && throw(ArgumentError("channel selection must be non-empty"))
    return _slice_metric(filter_structure(metric.W), metric, cs)
end
function Base.getindex(metric::NoiseMetric, name::Symbol)
    return metric[_channel_index(metric, name)]
end
function Base.getindex(metric::NoiseMetric, names::Tuple{Vararg{Symbol}})
    isempty(names) && throw(ArgumentError("channel selection must be non-empty"))
    idxs = [(_channel_index(metric, name)) for name in names]
    return metric[idxs]
end
function Base.getindex(metric::NoiseMetric, names::AbstractVector{Symbol})
    isempty(names) && throw(ArgumentError("channel selection must be non-empty"))
    idxs = [(_channel_index(metric, name)) for name in names]
    return metric[idxs]
end

function _slice_metric(::DiagonalFilter, metric::NoiseMetric{<:AbstractMatrix}, c::Integer)
    return NoiseMetric(;
        W = view(metric.W, :, c),
        df = metric.df,
        channels = _sliced_channels(metric.channels, c),
    )
end
function _slice_metric(
    ::DiagonalFilter,
    metric::NoiseMetric{<:AbstractMatrix},
    cs::AbstractVector{<:Integer},
)
    return NoiseMetric(;
        W = view(metric.W, :, cs),
        df = metric.df,
        channels = _sliced_channels(metric.channels, cs),
    )
end
function _slice_metric(::DiagonalFilter, metric::NoiseMetric{<:AbstractVector}, c::Integer)
    c == 1 || throw(BoundsError(metric.W, (:, c)))
    return metric
end
function _slice_metric(
    ::DiagonalFilter,
    metric::NoiseMetric{<:AbstractVector},
    cs::AbstractVector{<:Integer},
)
    all(==(1), cs) || throw(BoundsError(metric.W, (:, cs)))
    return NoiseMetric(;
        W = repeat(reshape(metric.W, :, 1), 1, length(cs)),
        df = metric.df,
        channels = _sliced_channels(metric.channels, cs),
    )
end
function _slice_metric(::BlockFilter, ::NoiseMetric, ::Any)
    throw(ArgumentError(
        "cannot slice channels from a correlated NoiseMetric; marginalize the PSD matrix S before constructing NoiseMetric",
    ))
end

function (metric::NoiseMetric)(a, b)
    check_shape(a, metric)
    check_shape(b, metric)
    return inner(a, b, metric)
end

# Metric methods read their arguments through these hooks. For labelled arrays, package extensions
# check the labels against the metric and return the plain values; plain arrays pass unchecked.
_metric_values(a, ::NoiseMetric) = a
_check_pair(a, b) = nothing
function _metric_pair(a, b, metric::NoiseMetric)
    _check_pair(a, b)
    return _metric_values(a, metric), _metric_values(b, metric)
end

# Σ (W aₖ)† (W bₖ): whiten both inputs, then reduce. `whiten` is the only operation that depends on the
# structure of `W`. The reduction is a broadcast sum rather than `mapreduce` over several arrays or
# `LinearAlgebra.dot`: `mapreduce` over mixed-activity arrays and BLAS `zdotc` both fail under Enzyme.
# `a` and `b` must have the same shape (a vector is not broadcast against an `(nf, 1)` matrix).
#
# TODO(performance): this allocates the two whitened arrays on every call, and the block `whiten` slices
# and copies per column. Against the earlier allocation-free metric kernels (3 channels, Apple M4, one
# thread, `benchmarks/GWMatchedFiltering/layouts.jl`) it is about 4x slower for diagonal `W` and 6-16x
# slower for blocks (1024 bins: 1.7 -> 6.4 us diagonal, 5.5 -> 35 us blocks; 131072 bins: 0.24 -> 0.84 ms
# and 0.85 -> 14 ms). Add host fast paths (scalar loops over `Matrix`/`Array{T,3}` and views, a
# channel-sized loop for blocks), selected only when `a`, `b` and `W` are all host arrays, keeping this method
# as the generic fallback. Verify with `just benchmark-inference` and `just test-integration-inference`.
# Enzyme and Reactant integration is deferred; if revisited, this file has the known Enzyme pitfalls.
whitened_contraction(a, b, W) = sum(conj.(whiten(a, W)) .* whiten(b, W))

_dot(a, b, W, df) = (4 * df) * whitened_contraction(a, b, W)

"""
    dot(a, metric::NoiseMetric, b)

Compute `4df Σₖ (W aₖ)† (W bₖ)` for data in `(frequency, channel)` layout (a vector
is one channel) and a whitening factor `W`: `(frequency, channel)` real for
independent channels, `(channel, channel, frequency)` for correlated ones. The
first argument is conjugated. Bins where `W` is zero drop out. Plain
arrays are prevalidated: no shape or value checks run. `FrequencySeries` arguments
are checked as described for [`NoiseMetric`](@ref).
"""
function LinearAlgebra.dot(a, metric::NoiseMetric, b)
    x, y = _metric_pair(a, b, metric)
    return _dot(x, y, metric.W, metric.df)
end

"""Real noise-weighted inner product, the real part of [`dot`](@ref)."""
inner(a, b, W, df) = real(_dot(a, b, W, df))
inner(a, b, metric::NoiseMetric) = real(dot(a, metric, b))
"""Squared optimal SNR `⟨h, h⟩`."""
optimal_snr²(h, W, df) = inner(h, h, W, df)
optimal_snr²(h, metric::NoiseMetric) = optimal_snr²(
    _metric_values(h, metric),
    metric.W,
    metric.df,
)
"""Optimal SNR `√⟨h, h⟩`."""
optimal_snr(h, W, df) = sqrt(optimal_snr²(h, W, df))
optimal_snr(h, metric::NoiseMetric) = sqrt(optimal_snr²(h, metric))
"""Complex scalar matched-filter SNR. Requires a nonzero template; run `check_template` on the host."""
matched_filter_snr(template, data, W, df) = _dot(template, data, W, df) /
    sqrt(optimal_snr²(template, W, df))
function matched_filter_snr(template, data, metric::NoiseMetric)
    h, d = _metric_pair(template, data, metric)
    return matched_filter_snr(h, d, metric.W, metric.df)
end
"""Squared residual norm `⟨d - h, d - h⟩`."""
residual_squared(data, template, W, df) = optimal_snr²(data .- template, W, df)
function residual_squared(data, template, metric::NoiseMetric)
    d, h = _metric_pair(data, template, metric)
    return residual_squared(d, h, metric.W, metric.df)
end
"""Reusable fixed-PSD contractions `⟨h, d⟩` and `⟨h, h⟩`."""
likelihood_statistics(template, data, W, df) = (;
    h_inner_d = _dot(template, data, W, df),
    h_inner_h = optimal_snr²(template, W, df),
)
function likelihood_statistics(template, data, metric::NoiseMetric)
    h, d = _metric_pair(template, data, metric)
    return likelihood_statistics(h, d, metric.W, metric.df)
end
"""Fixed-PSD Gaussian log likelihood ratio `Re⟨h, d⟩ - ⟨h, h⟩/2`."""
function log_likelihood_ratio(template, data, W, df)
    stats = likelihood_statistics(template, data, W, df)
    return real(stats.h_inner_d) - stats.h_inner_h / 2
end
function log_likelihood_ratio(template, data, metric::NoiseMetric)
    h, d = _metric_pair(template, data, metric)
    return log_likelihood_ratio(h, d, metric.W, metric.df)
end

whitening_nbins(W::AbstractVecOrMat) = size(W, 1)
whitening_nbins(W::AbstractArray{<:Any, 3}) = size(W, 3)
whitening_nchannels(W::AbstractVector) = 1
whitening_nchannels(W::AbstractMatrix) = size(W, 2)
whitening_nchannels(W::AbstractArray{<:Any, 3}) = size(W, 1)

"""
    check_shape(array, W)
    check_shape(array, metric::NoiseMetric)

Throw a `DimensionMismatch` unless `array` has the frequency bins and channels of the
whitening factor `W`. A vector counts as one channel.
"""
function check_shape(array, W)
    Base.require_one_based_indexing(array)
    size(array, 1) == whitening_nbins(W) && size(array, 2) == whitening_nchannels(W) ||
        throw(DimensionMismatch("array shape differs from whitening factor"))
    return nothing
end
check_shape(array, metric::NoiseMetric) = check_shape(array, metric.W)

"""Host-only check of template shape against `W` and of a finite nonzero template norm."""
function check_template(template, W, df)
    check_shape(template, W)
    norm_squared = optimal_snr²(template, W, df)
    isfinite(norm_squared) && norm_squared > 0 ||
        throw(DomainError(
            norm_squared,
            "matched-filter SNR needs a finite nonzero template",
        ))
    return nothing
end
check_template(template, metric::NoiseMetric) = check_template(
    _metric_values(template, metric),
    metric.W,
    metric.df,
)

"""
    whiten(d, W)
    whiten(d, metric::NoiseMetric)

Apply the whitening factor per frequency bin. Use `W[k, c] * d[k, c]` for diagonal `W`
and `W[:, :, k] * d[k, :]` for blocks. The array expressions compose with automatic differentiation.
"""
whiten(d, W) = whiten(filter_structure(W), d, W)
whiten(d, metric::NoiseMetric) = whiten(d, metric.W)

"""
    whiten!(out, d, W)
    whiten!(out, d, metric::NoiseMetric)

Write [`whiten`](@ref) into preallocated `out` with the same shape as `d`.
For strided arrays, write directly into `out`. Keep `out` disjoint from `d` and `W`.
"""
function check_whiten_axes(::FilterStructure, out, d, W)
    axes(out) == axes(d) || throw(DimensionMismatch("output shape differs from data"))
    return nothing
end
function check_whiten_axes(::DiagonalFilter, out, d::AbstractVector, W::AbstractVector)
    axes(out) == axes(d) || throw(DimensionMismatch("output shape differs from data"))
    axes(W) == axes(d) ||
        throw(DimensionMismatch("whitening factor shape differs from data"))
    return nothing
end
function check_whiten_axes(::DiagonalFilter, out, d::AbstractMatrix, W::AbstractMatrix)
    axes(out) == axes(d) || throw(DimensionMismatch("output shape differs from data"))
    axes(W) == axes(d) ||
        throw(DimensionMismatch("whitening factor shape differs from data"))
    return nothing
end
function check_whiten_axes(::DiagonalFilter, out, d::AbstractVector, W::AbstractMatrix)
    axes(out) == axes(d) || throw(DimensionMismatch("output shape differs from data"))
    axes(W, 1) == axes(d, 1) && size(W, 2) == 1 ||
        throw(DimensionMismatch("whitening factor shape differs from single-channel data"))
    return nothing
end
function check_whiten_axes(
    ::BlockFilter,
    out,
    d::AbstractVector,
    W::AbstractArray{<:Any, 3},
)
    axes(out) == axes(d) || throw(DimensionMismatch("output shape differs from data"))
    axes(W, 3) == axes(d, 1) && size(W, 1) == 1 && size(W, 2) == 1 ||
        throw(DimensionMismatch("whitening factor shape differs from single-channel data"))
    return nothing
end
function check_whiten_axes(
    ::BlockFilter,
    out,
    d::AbstractMatrix,
    W::AbstractArray{<:Any, 3},
)
    axes(out) == axes(d) || throw(DimensionMismatch("output shape differs from data"))
    axes(W, 3) == axes(d, 1) && axes(W, 1) == axes(d, 2) && axes(W, 2) == axes(d, 2) ||
        throw(DimensionMismatch("whitening factor shape differs from data"))
    return nothing
end

function whiten!(out, d, W)
    structure = filter_structure(W)
    check_whiten_axes(structure, out, d, W)
    return whiten!(structure, out, d, W)
end
function whiten!(out, d, metric::NoiseMetric)
    y, x = _metric_pair(out, d, metric)
    whiten!(y, x, metric.W)
    return out
end
whiten!(structure::FilterStructure, out, d, W) = copyto!(out, whiten(structure, d, W))

# No `reshape` here: reshaped views of constant input trip Enzyme's activity analysis.
whiten(::DiagonalFilter, d::AbstractMatrix, W::AbstractMatrix) = W .* d
whiten(::DiagonalFilter, d::AbstractVector, W::AbstractVector) = W .* d
whiten(::DiagonalFilter, d::AbstractVector, W::AbstractMatrix) = view(W, :, 1) .* d
# Column `i` is `Σⱼ W[i, j, :] .* d[:, j]`. Slices and plain loops, with no closure or generator capturing
# the constant `W` together with active data and no `reshape`: those trip Enzyme's activity analysis.
function whiten_column(W, d, i)
    column = W[i, 1, :] .* d[:, 1]
    for j in 2:size(W, 2)
        column = column .+ W[i, j, :] .* d[:, j]
    end
    return column
end
function whiten(::BlockFilter, d::AbstractMatrix, W)
    out = similar(d, promote_type(eltype(d), eltype(W)))
    for i in axes(W, 1)
        out[:, i] = whiten_column(W, d, i)
    end
    return out
end
whiten(::BlockFilter, d::AbstractVector, W) = view(W, 1, 1, :) .* d

function whiten!(
    ::DiagonalFilter,
    out::StridedArray{<:Any, N},
    d::StridedArray{<:Any, N},
    W::StridedArray{<:Real, N},
) where {N}
    out .= W .* d
    return out
end
function whiten!(
    ::DiagonalFilter,
    out::StridedVector,
    d::StridedVector,
    W::StridedMatrix{<:Real},
)
    out .= view(W, :, 1) .* d
    return out
end
function whiten!(
    ::BlockFilter,
    out::StridedVector,
    d::StridedVector,
    W::StridedArray{<:Number, 3},
)
    out .= view(W, 1, 1, :) .* d
    return out
end
function whiten!(
    ::BlockFilter,
    out::StridedMatrix,
    d::StridedMatrix,
    W::StridedArray{<:Number, 3},
)
    first_channel = firstindex(W, 2)
    for i in axes(W, 1), k in axes(W, 3)
        value = W[i, first_channel, k] * d[k, first_channel]
        for j in Iterators.drop(axes(W, 2), 1)
            value += W[i, j, k] * d[k, j]
        end
        out[k, i] = value
    end
    return out
end
