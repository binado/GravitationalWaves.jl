# Plain-array noise covariance: preparation, whitening factors and sampling.
#
# Conventions (shared with GWMatchedFiltering):
# - Data are frequency-domain `(nf,)` or `(nf, nc)` complex arrays, one-sided from DC, in
#   `rfft(x) * dt` units. For even original length the last bin is Nyquist.
# - `S` is the one-sided PSD in strain²/Hz: `(nf,)` real for a single channel,
#   `(nf, nc)` real for independent channels, or `(nc, nc, nf)` Hermitian per bin.
#   `S == 0` marks an inactive bin; all arrays have the full length `nf`.
#   DC and Nyquist must be zero.
# - Coefficients satisfy `E[n n†] = S / (2Δf)`.
# - `W` is the whitening factor `L⁻¹` with `L L† = S` per bin, zero wherever `S` is zero:
#   real `1/√S` for independent channels, or `(nc, nc, nf)` lower triangular.
# The inner product `⟨a, b⟩ = 4Δf Σₖ (W aₖ)† (W bₖ)` lives in GWMatchedFiltering.

"""
    band_psd(curve, f::AbstractRange; fmin = first(curve.frequencies), fmax = last(curve.frequencies))

One-sided PSD of `curve` on the grid `f`, as a `Vector{Float64}` of the same length.
The result is zero outside `[fmin, fmax]`, at DC and at the last bin, which is
taken to be the Nyquist bin of an even-length transform. The band must lie within the
coverage of `curve`.
"""
function band_psd(
    curve::TabulatedPSD,
    f::AbstractRange;
    fmin::Real = first(curve.frequencies),
    fmax::Real = last(curve.frequencies),
)
    first(curve.frequencies) <= fmin <= fmax <= last(curve.frequencies) ||
        throw(ArgumentError(
            "band [$fmin, $fmax] must lie within PSD coverage ($(first(curve.frequencies)), $(last(curve.frequencies)))",
        ))
    length(f) >= 2 && first(f) >= 0 ||
        throw(ArgumentError("need at least two nonnegative frequencies"))
    S = [fmin <= x <= fmax ? Float64(psd(x, curve)) : 0.0 for x in f]
    S[1] = 0.0
    S[end] = 0.0
    return S
end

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

Prepare a stationary, one-sided frequency-domain Gaussian noise model with covariance
`E[n n†] = S / (2df)` in `rfft(strain) * dt` units. `df` is the finite, positive bin spacing
in Hz. `S` is a real `(nf,)` vector for one channel, a real `(nf, nc)` matrix for independent
channels, or a Hermitian `(nc, nc, nf)` array for correlated channels. Use full-length
arrays with zeros for inactive bins and at DC and Nyquist by convention.

Preparation validates `S` and caches the scales or Cholesky factors needed for repeated
draws. `size(noise)`, `length(noise)`, and `eltype(noise)` describe a single draw so buffers
can be preallocated with `Array{eltype(noise)}(undef, size(noise))`. `rand([rng], noise)`
returns a `ComplexF64` vector for a vector PSD and an `(nf, nc)` matrix otherwise. Use
`rand!([rng], noise, out)` to fill a complex array of the same shape. Draws consume random
numbers for every bin, including inactive bins. Use [`whitening_factor`](@ref) to compute
the corresponding whitening factor.
"""
struct GaussianNoise{Factors, Scale}
    factors::Factors
    scale::Scale

    function GaussianNoise(S::AbstractVecOrMat{<:Real}, df::Real)
        check_df(df)
        check_diagonal_spectrum(S)
        factors = sqrt.(float.(S))
        scale = sqrt.(S ./ df) ./ 2
        return new{typeof(factors), typeof(scale)}(factors, scale)
    end

    function GaussianNoise(S::AbstractArray{<:Number, 3}, df::Real)
        check_df(df)
        factors = cholesky_factors(S)
        scale = inv(2 * sqrt(df))
        return new{typeof(factors), typeof(scale)}(factors, scale)
    end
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
        block = view(L, :, :, k)
        iszero(block) && continue
        W[:, :, k] = inv(LowerTriangular(block))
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
