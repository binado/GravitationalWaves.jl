using Distributions
using Random

"""
    PowerLawDelay(α, low, high)

Delay-time distribution `p(τ) ∝ τ^α` on `[low, high]` (`low > 0`). `α` is the exponent itself,
unlike the mass slopes `α1` and `α2` of [`DefaultBBHPrimaryMass`](@ref), which enter as
`m^(-α)`. `logpdf`, `cdf`, `quantile` and their derivatives in `α` stay finite and smooth
through the canonical `α = -1`.

`low` and `high` are plain numbers in Gyr or DynamicQuantities quantities with time
dimensions. Both kinds can be mixed, and a quantity with other dimensions throws a
`DimensionError`. Quantities are converted once here, so the distribution stores plain
numbers. Evaluate it at plain delays in Gyr; its density is per Gyr, even when it is built
from Myr.

These calls are equivalent:

    PowerLawDelay(-1, 0.02, 13)

    using DynamicQuantities
    PowerLawDelay(-1, 20us"Myr", 13us"Gyr")

Inputs in other units and expanded inputs (`u"..."`) can round in the last digit.
"""
struct PowerLawDelay{T <: Real} <: ContinuousUnivariateDistribution
    α::T
    low::T
    high::T
    function PowerLawDelay{T}(α::T, low::T, high::T) where {T <: Real}
        0 < low < high || throw(ArgumentError("PowerLawDelay requires 0 < low < high"))
        return new{T}(α, low, high)
    end
end

function PowerLawDelay(α::Real, low::_RealOrQuantity, high::_RealOrQuantity)
    low = _to_unit(low, _DELAY_UNIT)
    high = _to_unit(high, _DELAY_UNIT)
    T = promote_type(typeof(float(α)), typeof(float(low)), typeof(float(high)))
    return PowerLawDelay{T}(T(α), T(low), T(high))
end

Base.minimum(d::PowerLawDelay) = d.low
Base.maximum(d::PowerLawDelay) = d.high
Distributions.insupport(d::PowerLawDelay, v::Real) = d.low <= v <= d.high
Base.eltype(::Type{<:PowerLawDelay{T}}) where {T} = T

function Distributions.logpdf(d::PowerLawDelay, v::Real)
    insupport(d, v) || return oftype(float(v) * one(d.α), -Inf)
    return d.α * log(v) - log(_power_integral(d.low, d.high, d.α))
end

function Distributions.cdf(d::PowerLawDelay, v::Real)
    partial = _power_integral(d.low, clamp(v, d.low, d.high), d.α)
    return partial / _power_integral(d.low, d.high, d.α)
end

Distributions.quantile(d::PowerLawDelay, q::Real) = _power_quantile(q, d.low, d.high, d.α)

Random.rand(rng::AbstractRNG, d::PowerLawDelay) = quantile(d, rand(rng))
