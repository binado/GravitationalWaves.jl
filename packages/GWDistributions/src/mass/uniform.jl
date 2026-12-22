using Distributions
using Random

"""Lower edge of the default BNS source-frame mass pair, in solar masses."""
const BNS_MASS_LOW = 1.1

"""Upper edge of the default BNS source-frame mass pair, in solar masses."""
const BNS_MASS_HIGH = 2.5

"""
    OrderedUniformSourceMassPair(; low = BNS_MASS_LOW, high = BNS_MASS_HIGH)

Joint law of an ordered pair of i.i.d. `Uniform(low, high)` draws: the first component
is the larger one. Support is `m₁ ≥ m₂`, `m₂ ≥ low`, `m₁ ≤ high`. On that triangle the
log density is `log(2) - 2 log(high - low)`; elsewhere it is `-Inf`.

In the interior (`m₁ > low`) this is
`logpdf(MaxOfTwoUniforms(low, high - low), m₁) + logpdf(Uniform(low, m₁), m₂)`.

`low` and `high` are plain numbers in solar masses or DynamicQuantities quantities with mass
dimensions. Both kinds can be mixed, and a quantity with other dimensions throws a
`DimensionError`. Quantities are converted once here, so the distribution stores plain
numbers. Evaluate it at plain solar masses; its density is per solar mass squared whatever
the input units.

These calls are equivalent:

    OrderedUniformSourceMassPair(; low = 1.2, high = 2.0)

    using DynamicQuantities
    Msun = us"Constants.M_sun"
    OrderedUniformSourceMassPair(; low = 1.2Msun, high = 2Msun)

Masses in kg and expanded inputs (`u"..."`) can round in the last digit. DynamicQuantities
and LAL use slightly different solar masses, so masses given in kg differ from the LAL
scale by about 3.5e-10 (relative).
"""
struct OrderedUniformSourceMassPair{T <: Real} <: SourceMassPairDistribution
    low::T
    high::T
    function OrderedUniformSourceMassPair{T}(low::T, high::T) where {T <: Real}
        low < high || throw(ArgumentError("low must be smaller than high"))
        return new{T}(low, high)
    end
end

function OrderedUniformSourceMassPair(;
    low::_RealOrQuantity = BNS_MASS_LOW,
    high::_RealOrQuantity = BNS_MASS_HIGH,
)
    lowp, highp = promote(
        float(_to_unit(low, _MASS_UNIT)),
        float(_to_unit(high, _MASS_UNIT)),
    )
    return OrderedUniformSourceMassPair{typeof(lowp)}(lowp, highp)
end

Base.length(::OrderedUniformSourceMassPair) = 2
Base.size(::OrderedUniformSourceMassPair) = (2,)
Base.eltype(::Type{<:OrderedUniformSourceMassPair{T}}) where {T} = T
Base.eltype(d::OrderedUniformSourceMassPair) = eltype(typeof(d))

function Distributions.insupport(d::OrderedUniformSourceMassPair, value::NTuple{2, <:Real})
    m1, m2 = value
    return m1 >= m2 && m2 >= d.low && m1 <= d.high
end

function Distributions.insupport(
    d::OrderedUniformSourceMassPair,
    value::AbstractVector{<:Real},
)
    length(value) == 2 || return false
    return insupport(d, (value[1], value[2]))
end

function Distributions.logpdf(d::OrderedUniformSourceMassPair, value::NTuple{2, <:Real})
    insupport(d, value) || return oftype(log(d.high - d.low), -Inf)
    return log(2) - 2 * log(d.high - d.low)
end

function Distributions._logpdf(d::OrderedUniformSourceMassPair, x::AbstractVector{<:Real})
    return logpdf(d, (x[1], x[2]))
end

function _ordered_uniform_draw(rng::AbstractRNG, d::OrderedUniformSourceMassPair)
    span = d.high - d.low
    T = eltype(d)
    x = d.low + span * rand(rng, T)
    y = d.low + span * rand(rng, T)
    return x >= y ? (x, y) : (y, x)
end

function Random.rand(rng::AbstractRNG, d::OrderedUniformSourceMassPair)
    m1, m2 = _ordered_uniform_draw(rng, d)
    return [m1, m2]
end

function Distributions._rand!(
    rng::AbstractRNG,
    d::OrderedUniformSourceMassPair,
    x::AbstractVector{<:Real},
)
    length(x) == 2 || throw(ArgumentError("ordered mass pair expects length-2 output"))
    m1, m2 = _ordered_uniform_draw(rng, d)
    x[1] = m1
    x[2] = m2
    return x
end
