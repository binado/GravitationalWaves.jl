using Distributions
using Random

export AlignedSpinChiSimple, BNS_SPIN_A_MAX, UniformAlignedSpin

"""Default largest aligned-spin magnitude of [`AlignedSpinChiSimple`](@ref)."""
const BNS_SPIN_A_MAX = 0.99

"""
    AlignedSpinChiSimple(; a_max=BNS_SPIN_A_MAX)

Distribution on `[-a_max, a_max]` of the aligned component of a spin whose magnitude is
uniform on `[0, a_max]` and whose direction is isotropic.
"""
struct AlignedSpinChiSimple{T <: Real} <: ContinuousUnivariateDistribution
    a_max::T
end

function AlignedSpinChiSimple(; a_max::Real = BNS_SPIN_A_MAX)
    a_max > 0 || throw(ArgumentError("a_max must be positive"))
    T = typeof(a_max)
    return AlignedSpinChiSimple(T(a_max))
end

Base.eltype(::Type{<:AlignedSpinChiSimple{T}}) where {T} = T
Base.eltype(d::AlignedSpinChiSimple) = typeof(d.a_max)

Base.minimum(d::AlignedSpinChiSimple) = -d.a_max
Base.maximum(d::AlignedSpinChiSimple) = d.a_max

Distributions.insupport(d::AlignedSpinChiSimple, value::Real) = abs(value) <= d.a_max

function Distributions.logpdf(d::AlignedSpinChiSimple, value::Real)
    insupport(d, value) || return -Inf
    T = typeof(d.a_max)
    eps_value = eps(T)
    density = -log(max(abs(value), eps_value) / d.a_max) / (T(2) * d.a_max)
    return log(max(density, floatmin(T)))
end

function Random.rand(rng::AbstractRNG, d::AlignedSpinChiSimple)
    T = typeof(d.a_max)
    # Aligned component chi = a * cos(tilt), with a ~ U(0, a_max) and |cos(tilt)| ~ U(0, 1)
    a = d.a_max * rand(rng, T)
    abs_cos_tilt = rand(rng, T)
    magnitude = a * abs_cos_tilt
    return rand(rng, Bool) ? magnitude : -magnitude
end

"""
    UniformAlignedSpin(; a_max = 0.05)

Aligned spin `Uniform(-a_max, a_max)`. The COBA default is `a_max = 0.05`. This is not
`AlignedSpinChiSimple`, which draws `a_max * U(0, 1) * U(0, 1)` with default
`a_max = 0.99`.
"""
struct UniformAlignedSpin{T <: Real} <: ContinuousUnivariateDistribution
    a_max::T
    function UniformAlignedSpin{T}(a_max::T) where {T <: Real}
        a_max > 0 || throw(ArgumentError("a_max must be positive"))
        return new{T}(a_max)
    end
end

function UniformAlignedSpin(; a_max::Real = 0.05)
    a = float(a_max)
    return UniformAlignedSpin{typeof(a)}(a)
end

Base.eltype(::Type{<:UniformAlignedSpin{T}}) where {T} = T
Base.eltype(d::UniformAlignedSpin) = eltype(typeof(d))
Base.minimum(d::UniformAlignedSpin) = -d.a_max
Base.maximum(d::UniformAlignedSpin) = d.a_max

function Distributions.insupport(d::UniformAlignedSpin, value::Real)
    return abs(value) <= d.a_max
end

function Distributions.logpdf(d::UniformAlignedSpin, value::Real)
    insupport(d, value) || return oftype(-log(d.a_max), -Inf)
    return -log(2 * d.a_max)
end

function Distributions.cdf(d::UniformAlignedSpin, value::Real)
    span = 2 * d.a_max
    value <= -d.a_max && return zero(value / span)
    value >= d.a_max && return one(value / span)
    return (value + d.a_max) / span
end

function Distributions.quantile(d::UniformAlignedSpin, q::Real)
    return -d.a_max + 2 * d.a_max * q
end

function Random.rand(rng::AbstractRNG, d::UniformAlignedSpin)
    return -d.a_max + 2 * d.a_max * rand(rng, eltype(d))
end
