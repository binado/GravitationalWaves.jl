using Distributions
using Random

# Below this magnitude the closed forms of `expm1(x) / x` and `log1p(y) / y` cancel; the
# truncation error of the series is O(x³) ≈ 1e-19 there.
const _SERIES_THRESHOLD = 1.0e-6

"""`expm1(x) / x`, equal to 1 at 0 and smooth through it."""
@inline function _expm1_ratio(x::Real)
    abs(x) < _SERIES_THRESHOLD && return 1 + x / 2 + x^2 / 6
    return expm1(x) / x
end

"""`log1p(y) / y`, equal to 1 at 0 and smooth through it."""
@inline function _log1p_ratio(y::Real)
    abs(y) < _SERIES_THRESHOLD && return 1 - y / 2 + y^2 / 3
    return log1p(y) / y
end

"""
    _power_integral(low, high, exponent)

`∫ x^exponent dx` over `[low, high]` (`0 < low`), zero when `high < low`. With
`a = exponent + 1`, `ℓ = log(high/low)` and `h(x) = expm1(x)/x` it is
`low^a ℓ h(aℓ) = high^a ℓ h(-aℓ)`, which has no special case at `exponent = -1`: the value and
its derivatives are smooth through it. The form with the negative argument is used, so `h ≤ 1`
and a steep slope does not overflow.
"""
@inline function _power_integral(low::Real, high::Real, exponent::Real)
    high >= low || return zero(promote_type(typeof(low), typeof(high), typeof(exponent)))
    a = exponent + 1
    ℓ = log(high / low)
    a > 0 && return high^a * ℓ * _expm1_ratio(-a * ℓ)
    return low^a * ℓ * _expm1_ratio(a * ℓ)
end

"""
    _power_quantile(u, low, high, exponent)

Inverse CDF at probability `u` of the density `∝ x^exponent` on `[low, high]`. In the notation
of [`_power_integral`](@ref) and with `g(y) = log1p(y)/y` it is
`low exp[g(y) u ℓ h(aℓ)]`, `y = u a ℓ h(aℓ)`, also smooth through `exponent = -1`. For
`|aℓ| > 1` it solves `x^a = (1 - u) low^a + u high^a`, scaled by the larger term so that
nothing overflows.
"""
function _power_quantile(u::Real, low::Real, high::Real, exponent::Real)
    a = exponent + 1
    ℓ = log(high / low)
    if a * ℓ > 1
        x = high * exp(log(u + (1 - u) * exp(-a * ℓ)) / a)
    elseif a * ℓ < -1
        x = low * exp(log((1 - u) + u * exp(a * ℓ)) / a)
    else
        scaled = u * ℓ * _expm1_ratio(a * ℓ)
        x = low * exp(_log1p_ratio(a * scaled) * scaled)
    end
    # The smaller term can underflow at the far end of the support.
    return clamp(x, low, high)
end

# The density is ∝ (x / pivot)^exponent. The pivot cancels in the normalized density, but not
# in `normalizer`: `BrokenPowerLaw` uses it to join two segments continuously.
struct TruncatedPowerLaw{T <: Real} <: ContinuousUnivariateDistribution
    exponent::T
    pivot::T
    low::T
    high::T
end

function TruncatedPowerLaw(exponent::Real, pivot::Real, low::Real, high::Real)
    T = promote_type(Float64, typeof(exponent), typeof(pivot), typeof(low), typeof(high))
    0 < low < high || throw(ArgumentError("bounds must satisfy 0 < low < high"))
    d = TruncatedPowerLaw{T}(T(exponent), T(pivot), T(low), T(high))
    normalizer(d) > 0 ||
        throw(ArgumentError("truncated power-law normalizer must be positive"))
    return d
end

Base.minimum(d::TruncatedPowerLaw) = d.low
Base.maximum(d::TruncatedPowerLaw) = d.high
Base.eltype(::Type{<:TruncatedPowerLaw{T}}) where {T} = T
Base.eltype(d::TruncatedPowerLaw) = eltype(typeof(d))

function Distributions.insupport(d::TruncatedPowerLaw, value::Real)
    return d.low <= value < d.high
end

function Distributions.logpdf(d::TruncatedPowerLaw, value::Real)
    insupport(d, value) || return -Inf
    return d.exponent * log(value / d.pivot) - log(normalizer(d))
end

@inline function normalizer(d::TruncatedPowerLaw)
    return d.pivot * _power_integral(d.low / d.pivot, d.high / d.pivot, d.exponent)
end

# Mass of the (unnormalized) density between `a` and `b`, both clamped to the support.
@inline function _truncated_power_mass(d::TruncatedPowerLaw, a::Real, b::Real)
    lo = clamp(a, d.low, d.high)
    hi = clamp(b, d.low, d.high)
    return d.pivot * _power_integral(lo / d.pivot, hi / d.pivot, d.exponent)
end

function Distributions.cdf(d::TruncatedPowerLaw, value::Real)
    return _truncated_power_mass(d, d.low, value) / normalizer(d)
end

function Distributions.ccdf(d::TruncatedPowerLaw, value::Real)
    return _truncated_power_mass(d, value, d.high) / normalizer(d)
end

function Distributions.quantile(d::TruncatedPowerLaw, q::Real)
    return _power_quantile(q, d.low, d.high, d.exponent)
end

Random.rand(rng::AbstractRNG, d::TruncatedPowerLaw) = quantile(d, rand(rng))
