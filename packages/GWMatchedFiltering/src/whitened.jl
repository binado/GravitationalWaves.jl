# Matched-filtering operations on plain arrays and a whitening factor `W`.
#
# Conventions (defined in GWNoise): data are `(nf, nc)` complex one-sided
# frequency-domain arrays (a single channel may be an `(nf,)` vector); `W` is
# `L⁻¹` with `L L† = S` per bin, either `(nf, nc)` real (diagonal, `1/√S`, or an
# `(nf,)` vector for one channel) or `(nc, nc, nf)` lower triangular (blocks).
# Bins where `W` is zero are inactive. Kernels check no shapes or values.

"""
    NoiseMetric(W, df)

Bundle a whitening factor `W` and the finite positive frequency spacing `df`. The factor is stored by reference.
`dot(a, metric, b)` computes the complex inner product `4df Σₖ (W aₖ)† (W bₖ)`,
conjugating the first argument. `whiten(d, metric)` and `whiten!(out, d, metric)`
apply only the whitening factor.
"""
struct NoiseMetric{WT, T <: Real}
    W::WT
    df::T
    function NoiseMetric{WT, T}(W::WT, df::T) where {WT, T <: Real}
        filter_structure(W)
        isfinite(df) && df > 0 || throw(ArgumentError("df must be finite and positive"))
        return new{WT, T}(W, df)
    end
end
NoiseMetric(W::WT, df::T) where {WT, T <: Real} = NoiseMetric{WT, T}(W, df)

# How a whitening array `W` is read. Extend `filter_structure` to opt in a new storage form.
abstract type FilterStructure end
"""Independent channels: one real weight per bin and channel, `W = 1/√S`."""
struct DiagonalFilter <: FilterStructure end
"""Correlated channels: a lower-triangular `nc × nc` factor per bin, bins independent."""
struct BlockFilter <: FilterStructure end

filter_structure(::AbstractVector{<:Real}) = DiagonalFilter()
filter_structure(::AbstractMatrix{<:Real}) = DiagonalFilter()
filter_structure(::AbstractArray{<:Number, 3}) = BlockFilter()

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

"""
    complex_inner_product(a, b, W, df)
    complex_inner_product(a, b, metric::NoiseMetric)

Compute `4df Σₖ (W aₖ)† (W bₖ)` for data in `(frequency, channel)` layout (a vector
is one channel) and a whitening factor `W`: `(frequency, channel)` real for
independent channels, `(channel, channel, frequency)` for correlated ones. The
first argument is conjugated. Bins where `W` is zero drop out. Arrays are
prevalidated; no shape or value checks run.
"""
complex_inner_product(a, b, W, df) = (4 * df) * whitened_contraction(a, b, W)
complex_inner_product(a, b, metric::NoiseMetric) = complex_inner_product(
    a,
    b,
    metric.W,
    metric.df,
)
LinearAlgebra.dot(a, metric::NoiseMetric, b) = complex_inner_product(a, b, metric)

"""Real noise-weighted inner product, the real part of [`complex_inner_product`](@ref)."""
noise_weighted_inner_product(a, b, W, df) = real(complex_inner_product(a, b, W, df))
noise_weighted_inner_product(a, b, metric::NoiseMetric) = noise_weighted_inner_product(
    a,
    b,
    metric.W,
    metric.df,
)
"""Squared optimal SNR `⟨h, h⟩`."""
optimal_snr_squared(h, W, df) = noise_weighted_inner_product(h, h, W, df)
optimal_snr_squared(h, metric::NoiseMetric) = optimal_snr_squared(h, metric.W, metric.df)
"""Optimal SNR `√⟨h, h⟩`."""
optimal_snr(h, W, df) = sqrt(optimal_snr_squared(h, W, df))
optimal_snr(h, metric::NoiseMetric) = optimal_snr(h, metric.W, metric.df)
"""Complex scalar matched-filter SNR. Requires a nonzero template; run `check_template` on the host."""
matched_filter_snr(template, data, W, df) = complex_inner_product(template, data, W, df) /
    sqrt(optimal_snr_squared(template, W, df))
matched_filter_snr(template, data, metric::NoiseMetric) = matched_filter_snr(
    template,
    data,
    metric.W,
    metric.df,
)
"""Squared residual norm `⟨d - h, d - h⟩`."""
residual_squared(data, template, W, df) = optimal_snr_squared(data .- template, W, df)
residual_squared(data, template, metric::NoiseMetric) = residual_squared(
    data,
    template,
    metric.W,
    metric.df,
)
"""Reusable fixed-PSD contractions `⟨h, d⟩` and `⟨h, h⟩`."""
likelihood_statistics(template, data, W, df) = (;
    h_inner_d = complex_inner_product(template, data, W, df),
    h_inner_h = optimal_snr_squared(template, W, df),
)
likelihood_statistics(template, data, metric::NoiseMetric) = likelihood_statistics(
    template,
    data,
    metric.W,
    metric.df,
)
"""Fixed-PSD Gaussian log likelihood ratio `Re⟨h, d⟩ - ⟨h, h⟩/2`."""
function log_likelihood_ratio(template, data, W, df)
    stats = likelihood_statistics(template, data, W, df)
    return real(stats.h_inner_d) - stats.h_inner_h / 2
end
log_likelihood_ratio(template, data, metric::NoiseMetric) = log_likelihood_ratio(
    template,
    data,
    metric.W,
    metric.df,
)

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
    norm_squared = optimal_snr_squared(template, W, df)
    isfinite(norm_squared) && norm_squared > 0 ||
        throw(DomainError(
            norm_squared,
            "matched-filter SNR needs a finite nonzero template",
        ))
    return nothing
end
check_template(template, metric::NoiseMetric) = check_template(
    template,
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
whiten!(out, d, metric::NoiseMetric) = whiten!(out, d, metric.W)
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
