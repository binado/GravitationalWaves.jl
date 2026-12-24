# Plain-array noise covariance: whitening factors and sampling.
#
# Conventions (shared with GWMatchedFiltering):
# - Data are frequency-domain `(nf,)` or `(nf, nc)` complex arrays in
#   `rfft(x) * dt` units. On full even-length FFT grids, DC and Nyquist are real
#   bins and should be zeroed by the caller when synthesizing real time-domain noise.
# - `S` is the one-sided PSD in strain²/Hz: `(nf,)` real for a single channel,
#   `(nf, nc)` real for independent channels, or `(nc, nc, nf)` Hermitian per bin.
#   `S == 0` marks an inactive bin.
# - Coefficients satisfy `E[n n†] = S / (2Δf)`.
# - `W` is the whitening factor `L⁻¹` with `L L† = S` per bin, zero wherever `S` is zero:
#   real `1/√S` for independent channels, or `(nc, nc, nf)` lower triangular.
# The inner product `⟨a, b⟩ = 4Δf Σₖ (W aₖ)† (W bₖ)` lives in GWMatchedFiltering.

check_df(df::Real) = (isfinite(df) && df > 0) ||
    throw(ArgumentError("df must be finite and positive"))

check_diagonal_spectrum(S::AbstractVecOrMat{<:Real}) = (
    all(isfinite, S) && all(>=(0), S)
) ||
    throw(ArgumentError("PSDs must be finite and nonnegative"))

# Lower Cholesky factors `L` of the `(nc, nc, nf)` blocks; all-zero blocks give zero factors.
function cholesky_factors(S::AbstractArray{<:Number, 3})
    Base.require_one_based_indexing(S)
    nc, nc2, nf = size(S)
    nc == nc2 ||
        throw(DimensionMismatch(
            "spectral matrices must have shape (channel, channel, frequency)",
        ))
    T = typeof(float(zero(real(eltype(S)))))
    L = zeros(Complex{T}, nc, nc, nf)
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
        L[:, :, k] = factor.L
    end
    return eltype(S) <: Real ? real.(L) : L
end

"""
    GaussianNoise(S, df)
    GaussianNoise(psd, f::AbstractRange)
    GaussianNoise(psds::Tuple, f::AbstractRange)

Prepare a stationary, one-sided frequency-domain Gaussian noise model with covariance
`E[n n†] = S / (2df)` in `rfft(strain) * dt` units. `df` is the finite, positive bin spacing
in Hz (accessible via `step(noise)`). `S` is a real `(nf,)` vector for one channel, a real
`(nf, nc)` matrix for independent channels, or a Hermitian `(nc, nc, nf)` array for
correlated channels. Alternatively pass a callable PSD (such as an [`InterpolatedPSD`](@ref))
or a non-empty tuple of callable PSDs together with a uniform frequency range `f`. Callables
are evaluated at every point of `f`, so an `InterpolatedPSD` must cover the whole range.
`S` may cover only the analysis band. Zeros mark inactive bins; on a full even-length `rfft`
grid, set DC and Nyquist to zero before synthesizing real time-domain noise.

Combine independent noise models defined on the same frequency bins using
`hcat(noise1, noise2, ...)` (without recomputing square roots or Cholesky factors). Only the
bin count and spacing are checked: a model does not store its frequencies, so the caller must
ensure that the bands agree. Inactive bins may differ between models. If any model is
correlated, the result is a correlated model with block-diagonal factors.
`hcat(noise)` promotes a single-channel vector noise model to an `(nf, 1)` matrix model.

Preparation validates `S` and caches the scales or Cholesky factors needed for repeated
draws. `size(noise)`, `length(noise)`, and `eltype(noise)` describe a single draw so buffers
can be preallocated with `Array{eltype(noise)}(undef, size(noise))`. `rand([rng], noise)`
returns a `ComplexF64` vector for a vector PSD and an `(nf, nc)` matrix otherwise. Use
`rand!([rng], noise, out)` to fill a complex array of the same shape. Draws consume random
numbers for every bin, including inactive bins. Use [`whitening_factor`](@ref) to compute
the corresponding whitening factor, or pass `noise` directly to `NoiseMetric(noise)` when
`GWMatchedFiltering` is loaded.
"""
struct GaussianNoise{Factors, Scale, DF <: Real}
    factors::Factors
    scale::Scale
    df::DF

    function GaussianNoise(S::AbstractVecOrMat{<:Real}, df::Real)
        check_df(df)
        check_diagonal_spectrum(S)
        factors = sqrt.(float.(S))
        scale = sqrt.(S ./ df) ./ 2
        return new{typeof(factors), typeof(scale), typeof(df)}(factors, scale, df)
    end

    function GaussianNoise(S::AbstractArray{<:Number, 3}, df::Real)
        check_df(df)
        factors = cholesky_factors(S)
        scale = inv(2 * sqrt(df))
        return new{typeof(factors), typeof(scale), typeof(df)}(factors, scale, df)
    end

    function GaussianNoise(
        factors::Factors,
        scale::Scale,
        df::DF,
        ::Val{:prepared},
    ) where {Factors, Scale, DF <: Real}
        return new{Factors, Scale, DF}(factors, scale, df)
    end
end

_eval_noise_psd(curve, f) = float.(curve.(f))

function GaussianNoise(curve, f::AbstractRange{<:Real})
    return GaussianNoise(_eval_noise_psd(curve, f), step(f))
end

function GaussianNoise(
    ::Union{AbstractArray, Tuple{AbstractArray, Vararg{AbstractArray}}},
    ::AbstractRange{<:Real},
)
    throw(ArgumentError(
        "sampled PSD arrays take the bin spacing: pass `step(f)` instead of `f`",
    ))
end

function GaussianNoise(curves::Tuple, f::AbstractRange{<:Real})
    isempty(curves) && throw(ArgumentError("need at least one PSD curve"))
    columns = map(Base.Fix2(_eval_noise_psd, f), curves)
    return GaussianNoise(reduce(hcat, columns), step(f))
end

Base.step(noise::GaussianNoise) = noise.df

_noise_nbins(noise::GaussianNoise) = first(size(noise))
_noise_nchannels(noise::GaussianNoise{<:AbstractVector}) = 1
_noise_nchannels(noise::GaussianNoise{<:AbstractMatrix}) = size(noise.factors, 2)
_noise_nchannels(noise::GaussianNoise{<:AbstractArray{<:Any, 3}}) = size(noise.factors, 1)
_is_diagonal_noise(noise::GaussianNoise) = noise.factors isa AbstractVecOrMat

function Base.hcat(noise::GaussianNoise)
    if noise.factors isa AbstractVector
        factors = reshape(noise.factors, :, 1)
        scale = reshape(noise.scale, :, 1)
        return GaussianNoise(factors, scale, noise.df, Val(:prepared))
    end
    return noise
end

function Base.hcat(
    first_noise::GaussianNoise,
    second_noise::GaussianNoise,
    rest::GaussianNoise...,
)
    noises = (first_noise, second_noise, rest...)
    nf = _noise_nbins(first_noise)
    df = first_noise.df
    for noise in (second_noise, rest...)
        _noise_nbins(noise) == nf ||
            throw(DimensionMismatch(
                "noise bin counts differ: $(_noise_nbins(noise)) vs $nf",
            ))
        noise.df == df ||
            throw(ArgumentError("noise frequency spacings differ: $(noise.df) vs $df"))
    end
    if all(_is_diagonal_noise, noises)
        factors = reduce(hcat, getfield.(noises, :factors))
        scale = reduce(hcat, getfield.(noises, :scale))
        return GaussianNoise(factors, scale, df, Val(:prepared))
    end
    nc_total = sum(_noise_nchannels, noises)
    T = promote_type(map(eltype, getfield.(noises, :factors))...)
    L = zeros(T, nc_total, nc_total, nf)
    offset = 0
    for noise in noises
        nc = _noise_nchannels(noise)
        if noise.factors isa AbstractVector
            L[offset + 1, offset + 1, :] .= noise.factors
        elseif noise.factors isa AbstractMatrix
            for c in axes(noise.factors, 2)
                L[offset + c, offset + c, :] .= view(noise.factors, :, c)
            end
        else
            L[(offset + 1):(offset + nc), (offset + 1):(offset + nc), :] .= noise.factors
        end
        offset += nc
    end
    scale = inv(2 * sqrt(float(df)))
    return GaussianNoise(L, scale, df, Val(:prepared))
end

inverse_scale(x) = iszero(x) ? zero(x) : inv(x)

"""
    whitening_factor(S)
    whitening_factor(noise::GaussianNoise)

Whitening factor `W = L⁻¹` with `L L† = S` per bin, zero wherever `S` is zero.
For a real vector or matrix PSD, `W = 1/√S` and preserves the input shape. For a
Hermitian `(nc, nc, nf)` PSD, `W[:, :, k]` is the inverse lower Cholesky factor.
Nonzero correlated blocks must be finite, Hermitian and positive definite. A prepared
noise model supplies the factors of its PSD, independently of `df`.
"""
function whitening_factor(S::AbstractVecOrMat{<:Real})
    check_diagonal_spectrum(S)
    return inverse_scale.(sqrt.(float.(S)))
end
whitening_factor(S::AbstractArray{<:Number, 3}) = inverse_cholesky_factors(cholesky_factors(
    S,
))
whitening_factor(noise::GaussianNoise{<:AbstractVecOrMat}) = inverse_scale.(noise.factors)
whitening_factor(
    noise::GaussianNoise{<:AbstractArray{<:Number, 3}},
) = inverse_cholesky_factors(noise.factors)

function inverse_cholesky_factors(L)
    W = zero(L)
    for k in axes(L, 3)
        # A zero diagonal marks a channel that is inactive in this bin: its row and column are
        # zero. `hcat` of models with different inactive bins gives partially active blocks.
        active = [c for c in axes(L, 1) if !iszero(L[c, c, k])]
        isempty(active) && continue
        W[active, active, k] = inv(LowerTriangular(L[active, active, k]))
    end
    return W
end

Base.size(noise::GaussianNoise{<:AbstractVecOrMat}) = size(noise.factors)
Base.size(noise::GaussianNoise{<:AbstractArray{<:Number, 3}}) = (
    size(noise.factors, 3),
    size(noise.factors, 1),
)
Base.length(noise::GaussianNoise) = prod(size(noise))
Base.eltype(::Type{<:GaussianNoise}) = ComplexF64
Base.eltype(noise::GaussianNoise) = eltype(typeof(noise))

function check_output_size(out, expected)
    size(out) == expected ||
        throw(DimensionMismatch("noise output has size $(size(out)), expected $expected"))
    return nothing
end

rand(noise::GaussianNoise) = rand(default_rng(), noise)
rand(rng::AbstractRNG, noise::GaussianNoise) = rand!(
    rng,
    noise,
    Array{eltype(noise)}(undef, size(noise)),
)

rand!(noise::GaussianNoise, out::AbstractVecOrMat{<:Complex}) = rand!(
    default_rng(),
    noise,
    out,
)
function rand!(
    rng::AbstractRNG,
    noise::GaussianNoise{<:AbstractVecOrMat},
    out::AbstractVecOrMat{<:Complex},
)
    check_output_size(out, size(noise))
    for i in eachindex(out, noise.scale)
        out[i] = noise.scale[i] * complex(randn(rng), randn(rng))
    end
    return out
end
function rand!(
    rng::AbstractRNG,
    noise::GaussianNoise{<:AbstractArray{<:Number, 3}},
    out::AbstractVecOrMat{<:Complex},
)
    Base.require_one_based_indexing(out)
    check_output_size(out, size(noise))
    L = noise.factors
    # A dense ComplexF64 output row can hold the standard normal draws at full precision.
    scratch = out isa Matrix{ComplexF64} ? nothing : Vector{ComplexF64}(undef, size(L, 1))
    for k in axes(L, 3)
        row = view(out, k, :)
        z = isnothing(scratch) ? row : scratch
        for c in eachindex(z)
            z[c] = complex(randn(rng), randn(rng))
        end
        # Overwrite the standard draws from right to left for the lower triangular factor.
        channels = isnothing(scratch) ? reverse(eachindex(z)) : eachindex(z)
        for i in channels
            acc = zero(ComplexF64)
            for j in firstindex(z):i
                acc += L[i, j, k] * z[j]
            end
            row[i] = noise.scale * acc
        end
    end
    return out
end
