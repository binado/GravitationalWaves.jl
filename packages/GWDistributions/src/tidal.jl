using Distributions
using Random

"""
    UniformTidal(; lambda_max = 2000)

Tidal deformability `Uniform(0, lambda_max)`. The COBA default is `lambda_max = 2000`.
This is the population law only; waveform parameters `lambda_1` and `lambda_2` are not
part of it.
"""
struct UniformTidal{T <: Real} <: ContinuousUnivariateDistribution
    lambda_max::T
    function UniformTidal{T}(lambda_max::T) where {T <: Real}
        lambda_max > 0 || throw(ArgumentError("lambda_max must be positive"))
        return new{T}(lambda_max)
    end
end

function UniformTidal(; lambda_max::Real = 2000.0)
    λ = float(lambda_max)
    return UniformTidal{typeof(λ)}(λ)
end

Base.eltype(::Type{<:UniformTidal{T}}) where {T} = T
Base.eltype(d::UniformTidal) = eltype(typeof(d))
Base.minimum(d::UniformTidal) = zero(d.lambda_max)
Base.maximum(d::UniformTidal) = d.lambda_max

function Distributions.insupport(d::UniformTidal, value::Real)
    return zero(d.lambda_max) <= value <= d.lambda_max
end

function Distributions.logpdf(d::UniformTidal, value::Real)
    insupport(d, value) || return oftype(-log(d.lambda_max), -Inf)
    return -log(d.lambda_max)
end

function Distributions.cdf(d::UniformTidal, value::Real)
    value <= zero(d.lambda_max) && return zero(value / d.lambda_max)
    value >= d.lambda_max && return one(value / d.lambda_max)
    return value / d.lambda_max
end

function Distributions.quantile(d::UniformTidal, q::Real)
    return d.lambda_max * q
end

function Random.rand(rng::AbstractRNG, d::UniformTidal)
    return d.lambda_max * rand(rng, eltype(d))
end
