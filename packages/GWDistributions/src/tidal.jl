using Distributions
using Random

"""
    UniformTidal(; Λ_max = 2000)

Tidal deformability `Uniform(0, Λ_max)`. The COBA default is `Λ_max = 2000`.
This is the population law only; waveform parameters `lambda_1` and `lambda_2` are not
part of it.
"""
struct UniformTidal{T <: Real} <: ContinuousUnivariateDistribution
    Λ_max::T
    function UniformTidal{T}(Λ_max::T) where {T <: Real}
        Λ_max > 0 || throw(ArgumentError("Λ_max must be positive"))
        return new{T}(Λ_max)
    end
end

function UniformTidal(; Λ_max::Real = 2000.0)
    Λ = float(Λ_max)
    return UniformTidal{typeof(Λ)}(Λ)
end

Base.eltype(::Type{<:UniformTidal{T}}) where {T} = T
Base.eltype(d::UniformTidal) = eltype(typeof(d))
Base.minimum(d::UniformTidal) = zero(d.Λ_max)
Base.maximum(d::UniformTidal) = d.Λ_max

function Distributions.insupport(d::UniformTidal, value::Real)
    return zero(d.Λ_max) <= value <= d.Λ_max
end

function Distributions.logpdf(d::UniformTidal, value::Real)
    insupport(d, value) || return oftype(-log(d.Λ_max), -Inf)
    return -log(d.Λ_max)
end

function Distributions.cdf(d::UniformTidal, value::Real)
    value <= zero(d.Λ_max) && return zero(value / d.Λ_max)
    value >= d.Λ_max && return one(value / d.Λ_max)
    return value / d.Λ_max
end

function Distributions.quantile(d::UniformTidal, q::Real)
    return d.Λ_max * q
end

function Random.rand(rng::AbstractRNG, d::UniformTidal)
    return d.Λ_max * rand(rng, eltype(d))
end
