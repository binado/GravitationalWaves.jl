# Matched-filtering operations on plain arrays and a whitening factor `W`.
#
# Conventions (defined in GWNoise): data are `(nf, nc)` complex one-sided
# frequency-domain arrays (a single channel may be an `(nf,)` vector); `W` is
# `L⁻¹` with `L L† = S` per bin, either `(nf, nc)` real (diagonal, `1/√S`, or an
# `(nf,)` vector for one channel) or `(nc, nc, nf)` lower triangular (blocks).
# Bins where `W` is zero are inactive. Kernels check no shapes or values.

"""
    NoiseMetric(S, df; frequencies = nothing, channels = nothing)
    NoiseMetric(S::NamedTuple, df; frequencies = nothing)
    NoiseMetric(S::FrequencySeries)
    NoiseMetric(psd, f::AbstractRange; channels = nothing)
    NoiseMetric(psds::NamedTuple, f::AbstractRange)
    NoiseMetric(; W, df, frequencies = nothing, channels = nothing)

Noise-weighted inner product defined by a whitening factor `W = L⁻¹` (`L L† = S`, zero on
inactive bins) and a finite positive frequency spacing `df`.

Positional constructors take one-sided PSDs `S` in strain²/Hz and compute `W` internally:
- `S::AbstractVecOrMat{<:Real}` for one channel (`(nf,)`) or independent channels (`(nf, nc)`).
- `S::AbstractArray{<:Number, 3}` for correlated channels (`(nc, nc, nf)` Hermitian per bin).
- `S::Tuple` or `NamedTuple` of per-channel PSD vectors stacked into `(nf, nc)`.
- `S::FrequencySeries` for PSDs with their own frequencies and channel names.
- `psd`, or a `Tuple` or `NamedTuple` of them, with a uniform frequency range `f` for callable
  PSDs (such as `GWNoise.InterpolatedPSD`), using `df = step(f)`. They are evaluated at every
  point of `f`, so an interpolated PSD must cover the whole range.
- `NoiseMetric(noise)`, `NoiseMetric((noise1, noise2))`, or `NoiseMetric((; H1 = noise1, L1 = noise2))`
  for `GWNoise.GaussianNoise` models, available when `GWNoise` is loaded, using `df = step(noise)`.
  These models do not store frequencies; pass `frequencies` to label the bins.

Use the keyword constructor to wrap an already-computed whitening factor `W` by reference
without recomputation. Do not pass `W` positionally: a real `W` would be read as a PSD
without an error.

# Labels

`metric.W` is a `DimArray` that carries whatever labels the constructor was given: the frequencies
`f` and the channel names (the keys of a `NamedTuple`). Its dimensions are `(𝑓,)`, `(𝑓, Var)`, or
`(row, column, 𝑓)` for correlated channels. `GWSeries.frequencies(metric)` and
`GWSeries.channels(metric)` return the labels, or `nothing`; `parent(metric.W)` is the plain array.

Every `FrequencySeries` argument is checked against the labels that exist, and two series are
checked against each other for equal grids, epochs and channel names. Start times are not compared
with the metric, because the noise is stationary. Without `frequencies` only the bin count and
spacing are compared, so the caller must ensure that the data cover the band of the PSD.

Labels are checked, plain arrays are trusted. A plain array is matched by position, also when the
other argument is a `FrequencySeries`: only its size is compared, as in `series .- array`, and the
caller guarantees the channel order, frequencies and start time. To have an array checked, label it:
`FrequencySeries(x; frequencies, channels, start_time)`.

# Use

Call `metric(a, b)` for the real noise-weighted inner product `Re⟨a, b⟩` (`inner(a, b, metric)`
after checking both shapes with `check_shape`), `dot(a, metric, b)` for the complex inner product
`4df Σₖ (W aₖ)† (W bₖ)` (conjugating the first argument), and `whiten(d, metric)` /
`whiten!(out, d, metric)` to apply `W`.

For independent channels, `metric[i]` or `metric[:H1]` returns a single-channel metric for `(nf,)`
data, and `metric[is]` or `metric[(:H1, :L1)]` one for `(nf, length(is))` data; selections from an
`(nf, nc)` metric are views of its `W`. Correlated metrics throw an `ArgumentError`. Selecting by
`Symbol` needs a named metric.
"""
struct NoiseMetric{WT <: AbstractDimArray, T <: Real}
    W::WT
    df::T
    function NoiseMetric{WT, T}(W::WT, df::T) where {WT <: AbstractDimArray, T <: Real}
        filter_structure(parent(W))
        isfinite(df) && df > 0 || throw(ArgumentError("df must be finite and positive"))
        return new{WT, T}(W, df)
    end
end

# A dimension without labels gets `NoLookup`, which the checks skip.
_frequency_dim(::Nothing) = 𝑓(:)
_frequency_dim(f::AbstractRange) = 𝑓(f)
_channel_dim(D, ::Nothing) = D(:)
_channel_dim(D, names::Tuple) = D(Categorical(ChannelNames(names); order = Unordered()))

# The channel of a vector `W` is a reference dimension, as in a univariate `FrequencySeries`.
_label(W::AbstractVector, f, ::Nothing) = DimArray(W, (_frequency_dim(f),))
_label(W::AbstractVector, f, names::Tuple) = DimArray(
    W,
    (_frequency_dim(f),);
    refdims = (_channel_dim(Var, names),),
)
_label(W::AbstractMatrix, f, names) = DimArray(
    W,
    (_frequency_dim(f), _channel_dim(Var, names)),
)
_label(W::AbstractArray{<:Any, 3}, f, names) = DimArray(
    W,
    (_channel_dim(Dim{:row}, names), _channel_dim(Dim{:column}, names), _frequency_dim(f)),
)

_lookup_values(::NoLookup) = nothing
_lookup_values(l::Lookup) = parent(l)
_channel_dims(W::AbstractDimArray{<:Any, 1}) = DD.refdims(W, (Var,))
_channel_dims(W::AbstractDimArray{<:Any, 2}) = (dims(W, 2),)
_channel_dims(W::AbstractDimArray{<:Any, 3}) = (dims(W, 2),)
_channel_values(::Tuple{}) = nothing
_channel_values(d::Tuple{Dimension}) = _names_tuple(_lookup_values(lookup(only(d))))
_names_tuple(::Nothing) = nothing
_names_tuple(names) = Tuple(names)

"""
    frequencies(metric::NoiseMetric)

Frequency range of the bins of `metric`, or `nothing` if it was built without one.
"""
GWSeries.frequencies(metric::NoiseMetric) = _lookup_values(lookup(metric.W, 𝑓))

"""
    channels(metric::NoiseMetric)

Channel names of `metric` as a tuple of `Symbol`s, or `nothing` if it was built without names.
"""
GWSeries.channels(metric::NoiseMetric) = _channel_values(_channel_dims(metric.W))

# Kernels only see the plain array, never its labels.
_weights(metric::NoiseMetric) = parent(metric.W)

# `SpectralGrid` also records a start time, which stationary noise does not have.
_metric_range(::Nothing) = nothing
_metric_range(f::AbstractRange) = f
_metric_range(f::SpectralGrid) = parent(f)
_metric_range(f) = throw(ArgumentError(
    "metric frequencies must be a uniform range, got $(typeof(f))",
))

function _normalize_channels(channels)
    channels === nothing && return nothing
    channels isa Symbol && return (channels,)
    names = Tuple(channels)
    all(c -> c isa Symbol, names) || throw(ArgumentError("channel names must be Symbols"))
    return names
end

function _check_labels(W, df, f, names)
    if f !== nothing
        length(f) == whitening_nbins(W) ||
            throw(DimensionMismatch(
                "frequency count $(length(f)) differs from whitening factor bins $(whitening_nbins(W))",
            ))
        check_coordinate(step(f), df, step(f), "frequency spacings")
    end
    if names !== nothing
        length(names) == whitening_nchannels(W) ||
            throw(DimensionMismatch(
                "channel count $(length(names)) differs from whitening factor channels $(whitening_nchannels(W))",
            ))
        allunique(names) || throw(ArgumentError("channel names must be unique"))
    end
    return nothing
end

# Function barrier: the labelled array has a concrete type here even if the names were not inferred.
_build_metric(W::WT, df::T) where {WT <: AbstractDimArray, T <: Real} = NoiseMetric{WT, T}(
    W,
    df,
)

function _labelled_metric(W::AbstractArray, df, frequencies, channels)
    # Validate `df` before it is compared with the frequency spacing.
    isfinite(df) && df > 0 || throw(ArgumentError("df must be finite and positive"))
    f, names = _metric_range(frequencies), _normalize_channels(channels)
    _check_labels(W, df, f, names)
    return _build_metric(_label(W, f, names), df)
end

_layout(::AbstractVector) = (:𝑓,)
_layout(::AbstractMatrix) = (:𝑓, :Var)
_layout(::AbstractArray{<:Any, 3}) = (:row, :column, :𝑓)

function _labelled_metric(W::AbstractDimArray, df, frequencies, channels)
    frequencies === nothing && channels === nothing ||
        throw(ArgumentError(
            "a labelled W has its own labels: do not pass `frequencies` or `channels`",
        ))
    map(DD.name, dims(W)) == _layout(W) ||
        throw(ArgumentError(
            "a labelled W must have dimensions $(_layout(W)), got $(map(DD.name, dims(W)))",
        ))
    return _labelled_metric(
        parent(W),
        df,
        _lookup_values(lookup(W, 𝑓)),
        _channel_values(_channel_dims(W)),
    )
end

function NoiseMetric(; W, df::Real, frequencies = nothing, channels = nothing)
    return _labelled_metric(W, df, frequencies, channels)
end

Base.:(==)(a::NoiseMetric, b::NoiseMetric) = a.df == b.df &&
    channels(a) == channels(b) &&
    frequencies(a) == frequencies(b) &&
    _weights(a) == _weights(b)
Base.hash(m::NoiseMetric, h::UInt) = hash(
    _weights(m),
    hash(frequencies(m), hash(channels(m), hash(m.df, hash(:NoiseMetric, h)))),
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

function NoiseMetric(
    S::AbstractVecOrMat{<:Real},
    df::Real;
    frequencies = nothing,
    channels = nothing,
)
    return NoiseMetric(; W = _whitening_from_psd(S), df, frequencies, channels)
end

function NoiseMetric(
    S::AbstractArray{<:Number, 3},
    df::Real;
    frequencies = nothing,
    channels = nothing,
)
    return NoiseMetric(; W = _whitening_from_psd(S), df, frequencies, channels)
end

# Without this method the generic constructor would ignore the spacing and channel names of `S`.
function NoiseMetric(
    ::Union{FrequencySeries{<:Real, 1}, FrequencySeries{<:Real, 2}},
    ::Real;
    frequencies = nothing,
    channels = nothing,
)
    throw(ArgumentError(
        "a FrequencySeries PSD carries its own frequencies and channel names: call `NoiseMetric(S)`",
    ))
end

function NoiseMetric(S::FrequencySeries)
    return NoiseMetric(
        parent(S),
        step(S);
        frequencies = frequencies(S),
        channels = channels(S),
    )
end

function NoiseMetric(
    S::Tuple{Vararg{AbstractVector{<:Real}}},
    df::Real;
    frequencies = nothing,
    channels = nothing,
)
    isempty(S) && throw(ArgumentError("need at least one PSD vector"))
    nf = length(first(S))
    for s in S
        length(s) == nf ||
            throw(DimensionMismatch("PSD vector lengths differ: $(length(s)) vs $nf"))
    end
    return NoiseMetric(reduce(hcat, S), df; frequencies, channels)
end

function NoiseMetric(
    S::NamedTuple{K, <:Tuple{Vararg{AbstractVector{<:Real}}}},
    df::Real;
    frequencies = nothing,
) where {K}
    isempty(S) && throw(ArgumentError("need at least one PSD vector"))
    return NoiseMetric(values(S), df; frequencies, channels = K)
end

_eval_metric_psd(curve, f) = float.(curve.(f))

function NoiseMetric(psd, f::AbstractRange{<:Real}; channels = nothing)
    return NoiseMetric(_eval_metric_psd(psd, f), step(f); frequencies = f, channels)
end

function NoiseMetric(
    ::Union{AbstractArray, Tuple{AbstractArray, Vararg{AbstractArray}}},
    ::AbstractRange{<:Real};
    channels = nothing,
)
    throw(ArgumentError(
        "sampled PSD arrays take the bin spacing: pass `step(f)` and optionally `frequencies = f`",
    ))
end

function NoiseMetric(psds::Tuple, f::AbstractRange{<:Real}; channels = nothing)
    isempty(psds) && throw(ArgumentError("need at least one PSD"))
    columns = map(Base.Fix2(_eval_metric_psd, f), psds)
    return NoiseMetric(reduce(hcat, columns), step(f); frequencies = f, channels)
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
    names = channels(metric)
    names === nothing && throw(ArgumentError("cannot index unnamed NoiseMetric by Symbol"))
    idx = findfirst(==(name), names)
    idx === nothing && throw(KeyError(name))
    return idx
end

_sliced_channels(::Nothing, ::Any) = nothing
_sliced_channels(ch::Tuple, c::Integer) = (ch[c],)
_sliced_channels(ch::Tuple, cs::AbstractVector{<:Integer}) = Tuple(ch[i] for i in cs)

function Base.getindex(metric::NoiseMetric, c::Integer)
    return _slice_metric(filter_structure(_weights(metric)), metric, c)
end
function Base.getindex(metric::NoiseMetric, cs::AbstractVector{<:Integer})
    isempty(cs) && throw(ArgumentError("channel selection must be non-empty"))
    return _slice_metric(filter_structure(_weights(metric)), metric, cs)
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

_slice_metric(::DiagonalFilter, metric::NoiseMetric, cs) = NoiseMetric(;
    W = _slice_weights(_weights(metric), cs),
    df = metric.df,
    frequencies = frequencies(metric),
    channels = _sliced_channels(channels(metric), cs),
)
_slice_weights(W::AbstractMatrix, cs) = view(W, :, cs)
function _slice_weights(W::AbstractVector, c::Integer)
    c == 1 || throw(BoundsError(W, (:, c)))
    return W
end
function _slice_weights(W::AbstractVector, cs::AbstractVector{<:Integer})
    all(==(1), cs) || throw(BoundsError(W, (:, cs)))
    return repeat(reshape(W, :, 1), 1, length(cs))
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

# Metric methods read their arguments through `_metric_pair` / `_metric_values`: labels are compared
# here and the kernels get plain arrays. Plain arguments have no labels and pass unchecked.
_metric_values(a, ::NoiseMetric) = a
function _metric_values(s::FrequencySeries, metric::NoiseMetric)
    check_shape(s, metric)
    return parent(s)
end
function _check_same_size(a, b)
    size(a) == size(b) ||
        throw(DimensionMismatch("array sizes $(size(a)) and $(size(b)) differ"))
    return nothing
end
_check_pair(a, b) = nothing
_check_pair(a::FrequencySeries, b::FrequencySeries) = check_same_grid(a, b)
_check_pair(a::FrequencySeries, b) = _check_same_size(a, b)
_check_pair(a, b::FrequencySeries) = _check_same_size(a, b)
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
    return _dot(x, y, _weights(metric), metric.df)
end

"""Real noise-weighted inner product, the real part of [`dot`](@ref)."""
inner(a, b, W, df) = real(_dot(a, b, W, df))
inner(a, b, metric::NoiseMetric) = real(dot(a, metric, b))
"""Squared optimal SNR `⟨h, h⟩`."""
optimal_snr²(h, W, df) = inner(h, h, W, df)
optimal_snr²(h, metric::NoiseMetric) = optimal_snr²(
    _metric_values(h, metric),
    _weights(metric),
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
    return matched_filter_snr(h, d, _weights(metric), metric.df)
end
"""Squared residual norm `⟨d - h, d - h⟩`."""
residual_squared(data, template, W, df) = optimal_snr²(data .- template, W, df)
function residual_squared(data, template, metric::NoiseMetric)
    d, h = _metric_pair(data, template, metric)
    return residual_squared(d, h, _weights(metric), metric.df)
end
"""Reusable fixed-PSD contractions `⟨h, d⟩` and `⟨h, h⟩`."""
likelihood_statistics(template, data, W, df) = (;
    h_inner_d = _dot(template, data, W, df),
    h_inner_h = optimal_snr²(template, W, df),
)
function likelihood_statistics(template, data, metric::NoiseMetric)
    h, d = _metric_pair(template, data, metric)
    return likelihood_statistics(h, d, _weights(metric), metric.df)
end
"""Fixed-PSD Gaussian log likelihood ratio `Re⟨h, d⟩ - ⟨h, h⟩/2`."""
function log_likelihood_ratio(template, data, W, df)
    stats = likelihood_statistics(template, data, W, df)
    return real(stats.h_inner_d) - stats.h_inner_h / 2
end
function log_likelihood_ratio(template, data, metric::NoiseMetric)
    h, d = _metric_pair(template, data, metric)
    return log_likelihood_ratio(h, d, _weights(metric), metric.df)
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
check_shape(array, metric::NoiseMetric) = check_shape(array, _weights(metric))
function check_shape(s::FrequencySeries, metric::NoiseMetric)
    check_shape(parent(s), metric)
    _check_frequencies(s, metric, frequencies(metric))
    names = channels(metric)
    names === nothing ||
        channels(s) == names ||
        throw(ArgumentError(
            "series channels $(channels(s)) do not match NoiseMetric channels $names",
        ))
    return nothing
end
# Constant time for any two ranges. `Dimensions.comparedims` reads every bin when the range types
# differ (a `SpectralGrid` against a plain range) or the values differ by rounding.
_check_frequencies(s, metric, f::AbstractRange) = check_same_frequency_grid(
    frequencies(s),
    f,
)
_check_frequencies(s, metric, ::Nothing) = check_coordinate(
    step(s),
    metric.df,
    step(s),
    "spacings",
)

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
    _weights(metric),
    metric.df,
)

"""
    whiten(d, W)
    whiten(d, metric::NoiseMetric)

Apply the whitening factor per frequency bin. Use `W[k, c] * d[k, c]` for diagonal `W`
and `W[:, :, k] * d[k, :]` for blocks. The array expressions compose with automatic differentiation.
"""
whiten(d, W) = whiten(filter_structure(W), d, W)
whiten(d, metric::NoiseMetric) = whiten(d, _weights(metric))
function whiten(d::FrequencySeries, metric::NoiseMetric)
    return FrequencySeries(whiten(_metric_values(d, metric), metric); grid_metadata(d)...)
end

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
    whiten!(y, x, _weights(metric))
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
