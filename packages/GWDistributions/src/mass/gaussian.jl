using Distributions
using Random

"""
    OrderedGaussianMassPair(; μ, σ)

Joint law of an ordered pair of i.i.d. `Normal(μ, σ)` draws: the first
component is the larger one. There is no lower truncation on the secondary. On `m₁ ≥ m₂`
(both finite) the log density is

    logpdf(MaxOfTwoNormals(μ, σ), m₁)
        + logpdf(truncated(Normal(μ, σ), -Inf, m₁), m₂),

which cancels `logcdf` and equals `log(2) + log φ(m₁) + log φ(m₂)`. Elsewhere it is `-Inf`.

`μ` and `σ` are plain numbers in solar masses or DynamicQuantities
quantities with mass dimensions. Both kinds can be mixed, and a quantity with other
dimensions throws a `DimensionError`. Quantities are converted once here, so the
distribution stores plain numbers. Evaluate it at plain solar masses; its density is per
solar mass squared whatever the input units.

These calls are equivalent:

    OrderedGaussianMassPair(; μ = 1.33, σ = 0.09)

    using DynamicQuantities
    Msun = us"Constants.M_sun"
    OrderedGaussianMassPair(; μ = 1.33Msun, σ = 0.09Msun)

Masses in kg and expanded inputs (`u"..."`) can round in the last digit. DynamicQuantities
and LAL use slightly different solar masses, so masses given in kg differ from the LAL
scale by about 3.5e-10 (relative).
"""
struct OrderedGaussianMassPair{T <: Real} <: SourceMassPairDistribution
    μ::T
    σ::T
    function OrderedGaussianMassPair{T}(μ::T, σ::T) where {T <: Real}
        σ > 0 || throw(ArgumentError("σ must be positive"))
        return new{T}(μ, σ)
    end
end

function OrderedGaussianMassPair(; μ::_RealOrQuantity, σ::_RealOrQuantity)
    μ, σ = promote(_float_mass(μ), _float_mass(σ))
    return OrderedGaussianMassPair{typeof(μ)}(μ, σ)
end

Base.length(::OrderedGaussianMassPair) = 2
Base.size(::OrderedGaussianMassPair) = (2,)
Base.eltype(::Type{<:OrderedGaussianMassPair{T}}) where {T} = T
Base.eltype(d::OrderedGaussianMassPair) = eltype(typeof(d))

function Distributions.insupport(d::OrderedGaussianMassPair, value::NTuple{2, <:Real})
    m1, m2 = value
    return isfinite(m1) && isfinite(m2) && m1 >= m2
end

function Distributions.insupport(d::OrderedGaussianMassPair, value::AbstractVector{<:Real})
    length(value) == 2 || return false
    return insupport(d, (value[1], value[2]))
end

function Distributions.logpdf(d::OrderedGaussianMassPair, value::NTuple{2, <:Real})
    m1, m2 = value
    insupport(d, value) || return oftype(float(m1), -Inf)
    component = Normal(d.μ, d.σ)
    # `logcdf(component, m1)` from `MaxOfTwoNormals` cancels the truncated-normal
    # normalizer, including in the far tail where that `logcdf` underflows.
    return log(2) + logpdf(component, m1) + logpdf(component, m2)
end

function Distributions._logpdf(d::OrderedGaussianMassPair, x::AbstractVector{<:Real})
    return logpdf(d, (x[1], x[2]))
end

function _ordered_gaussian_draw(rng::AbstractRNG, d::OrderedGaussianMassPair)
    component = Normal(d.μ, d.σ)
    x = rand(rng, component)
    y = rand(rng, component)
    return x >= y ? (x, y) : (y, x)
end

function Random.rand(rng::AbstractRNG, d::OrderedGaussianMassPair)
    m1, m2 = _ordered_gaussian_draw(rng, d)
    return [m1, m2]
end

function Distributions._rand!(
    rng::AbstractRNG,
    d::OrderedGaussianMassPair,
    x::AbstractVector{<:Real},
)
    length(x) == 2 || throw(ArgumentError("ordered mass pair expects length-2 output"))
    m1, m2 = _ordered_gaussian_draw(rng, d)
    x[1] = m1
    x[2] = m2
    return x
end
