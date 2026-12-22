using Distributions
using FastGaussQuadrature: gausslegendre
using Random

abstract type SourceMassPairDistribution <: ContinuousMultivariateDistribution end

const DEFAULT_BBH_M_HIGH = 300.0
const _PLANCK_Q_GAUSS_16 = gausslegendre(16)
const _PRIMARY_BAND_GAUSS_LEGENDRE = gausslegendre(64)

@inline function _log_planck_taper(m::Real, low::Real, δ::Real)
    δ >= 0 || throw(ArgumentError("δ must be non-negative"))
    T = promote_type(typeof(m), typeof(low), typeof(δ))
    δ == 0 && return m < low ? T(-Inf) : zero(T)
    m <= low && return T(-Inf)
    m >= low + δ && return zero(T)
    return _log_planck_unit_taper((m - low) / δ)
end

"""
    planck_taper(m, low, δ)

Planck taper used by the DEFAULT BBH mass model. It is zero at or below `low`, rises as
`1 / (1 + exp(1/t - 1/(1 - t)))` with `t = (m - low)/δ` over `(low, low + δ)`, and is one
at or above `low + δ`. `δ == 0` is treated as a hard step to one at `low`.
"""
planck_taper(m::Real, low::Real, δ::Real) = exp(_log_planck_taper(m, low, δ))

"""
    DefaultBBHPrimaryMass(;
        α1, α2, m_break, μ1, σ1, μ2, σ2, m1_low, δm1, λ0, λ1, m_high = 300.0,
    )

Primary source-frame mass law of the DEFAULT BBH model: a broken power law (weight `λ0`,
slopes `α1` and `α2` below and above `m_break`) plus two Gaussian peaks (weights `λ1` and
`1 - λ0 - λ1`), truncated to `[m1_low, m_high)` and multiplied by a [`planck_taper`](@ref)
of width `δm1` above `m1_low`.

`m_break`, `μ1`, `σ1`, `μ2`, `σ2`, `m1_low`, `δm1` and `m_high` are plain numbers in solar
masses or DynamicQuantities quantities with mass dimensions. Both kinds can be mixed, and
a quantity with other dimensions throws a `DimensionError`. Quantities are converted once
here, so the distribution stores plain numbers. Evaluate it at plain solar masses; its
density is per solar mass whatever the input units.

These calls are equivalent:

    DefaultBBHPrimaryMass(;
        α1 = 1.5, α2 = 4.0, m_break = 35.0, μ1 = 10.0, σ1 = 2.0, μ2 = 35.0, σ2 = 6.0,
        m1_low = 5.0, δm1 = 4.0, λ0 = 0.55, λ1 = 0.25,
    )

    using DynamicQuantities
    Msun = us"Constants.M_sun"
    DefaultBBHPrimaryMass(;
        α1 = 1.5, α2 = 4.0, m_break = 35Msun, μ1 = 10Msun, σ1 = 2Msun, μ2 = 35Msun,
        σ2 = 6Msun, m1_low = 5Msun, δm1 = 4Msun, λ0 = 0.55, λ1 = 0.25,
    )

Masses in kg and expanded inputs (`u"..."`) can round in the last digit, which matters when
two bounds are meant to be equal. DynamicQuantities and LAL use slightly different solar
masses, so masses given in kg differ from the LAL scale by about 3.5e-10 (relative).
"""
struct DefaultBBHPrimaryMass{T <: Real, B, G, N <: Real} <: ContinuousUnivariateDistribution
    m1_low::T
    δm1::T
    λ0::T
    λ1::T
    λ2::T
    m_high::T
    broken::B # untapered broken power law (weight λ0)
    peak1::G  # truncated Gaussian peak (weight λ1)
    peak2::G  # truncated Gaussian peak (weight λ2)
    log_taper_norm::N
end

function DefaultBBHPrimaryMass(;
    α1::Real,
    α2::Real,
    m_break::_RealOrQuantity,
    μ1::_RealOrQuantity,
    σ1::_RealOrQuantity,
    μ2::_RealOrQuantity,
    σ2::_RealOrQuantity,
    m1_low::_RealOrQuantity,
    δm1::_RealOrQuantity,
    λ0::Real,
    λ1::Real,
    m_high::_RealOrQuantity = DEFAULT_BBH_M_HIGH,
)
    m_break = _to_unit(m_break, _MASS_UNIT)
    μ1 = _to_unit(μ1, _MASS_UNIT)
    σ1 = _to_unit(σ1, _MASS_UNIT)
    μ2 = _to_unit(μ2, _MASS_UNIT)
    σ2 = _to_unit(σ2, _MASS_UNIT)
    m1_low = _to_unit(m1_low, _MASS_UNIT)
    δm1 = _to_unit(δm1, _MASS_UNIT)
    m_high = _to_unit(m_high, _MASS_UNIT)
    T = promote_type(
        Float64,
        typeof(α1),
        typeof(α2),
        typeof(m_break),
        typeof(μ1),
        typeof(σ1),
        typeof(μ2),
        typeof(σ2),
        typeof(m1_low),
        typeof(δm1),
        typeof(λ0),
        typeof(λ1),
        typeof(m_high),
    )
    α1 = T(α1)
    α2 = T(α2)
    m_break = T(m_break)
    μ1 = T(μ1)
    σ1 = T(σ1)
    μ2 = T(μ2)
    σ2 = T(σ2)
    m1_low = T(m1_low)
    δm1 = T(δm1)
    λ0 = T(λ0)
    λ1 = T(λ1)
    λ2 = one(T) - λ0 - λ1
    m_high = T(m_high)
    _validate_primary_parameters(m1_low, m_break, m_high, σ1, σ2, δm1, λ0, λ1, λ2)
    broken, peak1, peak2 = _primary_components(
        α1,
        α2,
        m_break,
        μ1,
        σ1,
        μ2,
        σ2,
        m1_low,
        m_high,
    )
    primary = DefaultBBHPrimaryMass{T, typeof(broken), typeof(peak1), T}(
        m1_low,
        δm1,
        λ0,
        λ1,
        λ2,
        m_high,
        broken,
        peak1,
        peak2,
        zero(T),
    )
    log_taper_norm = log(_primary_taper_normalizer(primary))
    return DefaultBBHPrimaryMass{T, typeof(broken), typeof(peak1), T}(
        m1_low,
        δm1,
        λ0,
        λ1,
        λ2,
        m_high,
        broken,
        peak1,
        peak2,
        log_taper_norm,
    )
end

function _validate_primary_parameters(
    m1_low::Real,
    m_break::Real,
    m_high::Real,
    σ1::Real,
    σ2::Real,
    δm1::Real,
    λ0::Real,
    λ1::Real,
    λ2::Real,
)
    0 < m1_low < m_break < m_high ||
        throw(ArgumentError("mass bounds must satisfy 0 < m1_low < m_break < m_high"))
    σ1 > 0 || throw(ArgumentError("σ1 must be positive"))
    σ2 > 0 || throw(ArgumentError("σ2 must be positive"))
    δm1 >= 0 || throw(ArgumentError("δm1 must be non-negative"))
    λ0 >= 0 || throw(ArgumentError("λ0 must be non-negative"))
    λ1 >= 0 || throw(ArgumentError("λ1 must be non-negative"))
    λ2 >= 0 || throw(ArgumentError("1 - λ0 - λ1 must be non-negative"))
    λ0 + λ1 + λ2 > 0 || throw(ArgumentError("at least one mixture weight must be positive"))
    return nothing
end

Base.minimum(d::DefaultBBHPrimaryMass) = d.m1_low
Base.maximum(d::DefaultBBHPrimaryMass) = d.m_high
Base.eltype(::Type{<:DefaultBBHPrimaryMass{T}}) where {T} = T
Base.eltype(d::DefaultBBHPrimaryMass) = eltype(typeof(d))

function Distributions.insupport(d::DefaultBBHPrimaryMass, value::Real)
    return d.m1_low <= value < d.m_high
end

function _primary_components(
    α1::Real,
    α2::Real,
    m_break::Real,
    μ1::Real,
    σ1::Real,
    μ2::Real,
    σ2::Real,
    m1_low::Real,
    m_high::Real,
)
    broken = BrokenPowerLaw(α1, α2, m_break, m1_low, m_high)
    peak1 = truncated(Normal(μ1, σ1), m1_low, m_high)
    peak2 = truncated(Normal(μ2, σ2), m1_low, m_high)
    return broken, peak1, peak2
end

@inline function _logsumexp3(a, b, c)
    m = max(a, b, c)
    isfinite(m) || return m
    return m + log(exp(a - m) + exp(b - m) + exp(c - m))
end

# Untapered log-density: the λ-weighted mixture of the broken power law and the two
# truncated Gaussians. Kept as an explicit logsumexp over concretely-typed component
# fields so the whole logpdf path stays type-stable and allocation-free (a heterogeneous
# `MixtureModel` would infer to `Any` and box on every call in the likelihood hot path).
@inline function _primary_log_untapered(d::DefaultBBHPrimaryMass, m::Real)
    return _logsumexp3(
        log(d.λ0) + logpdf(d.broken, m),
        log(d.λ1) + logpdf(d.peak1, m),
        log(d.λ2) + logpdf(d.peak2, m),
    )
end

@inline function _primary_log_unnormalized(d::DefaultBBHPrimaryMass, m::Real)
    insupport(d, m) || return -Inf
    log_s = _log_planck_taper(m, d.m1_low, d.δm1)
    log_s == -Inf && return -Inf
    return _primary_log_untapered(d, m) + log_s
end

# Fixed-rule Gauss–Legendre integral of `f` over `[a, b]` (no adaptive branching, so
# ForwardDiff duals in the integrand propagate).
function _gl_integral(f, a::Real, b::Real, (nodes, weights))
    half = (b - a) / 2
    mid = (a + b) / 2
    acc = zero(half * f(mid))
    @inbounds for k in eachindex(nodes, weights)
        acc += weights[k] * f(mid + half * nodes[k])
    end
    return half * acc
end

# Normalizer of the tapered primary-mass density, in two pieces:
#
# * the taper band `[m1_low, m1_low + δm1]`, where the Planck taper is not one, by a
#   fixed 64-node Gauss–Legendre rule. The mixture has a kink at `m_break` (the broken
#   power law), so the band is split there when the break falls inside it;
# * the flat region above the band, where the taper is exactly one, in closed form: every
#   mixture component is a normalized distribution, so its mass there is
#   `Σ λᵢ · ccdfᵢ(taper_high)`.
function _primary_taper_normalizer(d::DefaultBBHPrimaryMass)
    d.δm1 == 0 && return one(promote_type(typeof(d.m1_low), typeof(d.log_taper_norm)))

    f = m -> exp(_primary_log_unnormalized(d, m))
    taper_high = min(d.m1_low + d.δm1, d.m_high)
    rule = _PRIMARY_BAND_GAUSS_LEGENDRE
    m_break = d.broken.lower.high
    if d.m1_low < m_break < taper_high
        z = _gl_integral(f, d.m1_low, m_break, rule) +
            _gl_integral(f, m_break, taper_high, rule)
    else
        z = _gl_integral(f, d.m1_low, taper_high, rule)
    end
    if taper_high < d.m_high
        z += d.λ0 * ccdf(d.broken, taper_high) +
            d.λ1 * ccdf(d.peak1, taper_high) +
            d.λ2 * ccdf(d.peak2, taper_high)
    end
    return z
end

function Distributions.logpdf(d::DefaultBBHPrimaryMass, value::Real)
    logp = _primary_log_unnormalized(d, value)
    logp == -Inf && return -Inf
    return logp - d.log_taper_norm
end

"""
    DefaultBBHMassPair(;
        α1, α2, m_break, μ1, σ1, μ2, σ2, m1_low, δm1, λ0, λ1, βq, m2_low, δm2,
        m_high = 300.0,
    )

Joint source-frame law of `(m₁, m₂)` in the DEFAULT BBH model. The primary follows
[`DefaultBBHPrimaryMass`](@ref). Given `m₁`, the mass ratio `q = m₂/m₁` has density
proportional to `q^βq` times a [`planck_taper`](@ref) in `m₂` of width `δm2` above `m2_low`,
on `m2_low ≤ m₂ ≤ m₁`. Requires `m2_low ≤ m1_low`.

`m2_low`, `δm2` and the masses of the primary law are plain numbers in solar masses or
DynamicQuantities quantities with mass dimensions. Both kinds can be mixed, and a quantity
with other dimensions throws a `DimensionError`. Quantities are converted once here, so the
distribution stores plain numbers. Evaluate it at plain solar masses; its density is per
solar mass squared whatever the input units.

These calls are equivalent:

    primary = (;
        α1 = 1.5, α2 = 4.0, m_break = 35.0, μ1 = 10.0, σ1 = 2.0, μ2 = 35.0, σ2 = 6.0,
        m1_low = 5.0, δm1 = 4.0, λ0 = 0.55, λ1 = 0.25,
    )
    DefaultBBHMassPair(; primary..., βq = 1.2, m2_low = 4.0, δm2 = 3.0)

    using DynamicQuantities
    Msun = us"Constants.M_sun"
    DefaultBBHMassPair(; primary..., βq = 1.2, m2_low = 4Msun, δm2 = 3Msun)

Masses in kg and expanded inputs (`u"..."`) can round in the last digit, which matters when
two bounds are meant to be equal. DynamicQuantities and LAL use slightly different solar
masses, so masses given in kg differ from the LAL scale by about 3.5e-10 (relative).
"""
struct DefaultBBHMassPair{P <: DefaultBBHPrimaryMass, T <: Real} <:
    SourceMassPairDistribution
    primary::P
    βq::T
    m2_low::T
    δm2::T
end

function DefaultBBHMassPair(;
    α1::Real,
    α2::Real,
    m_break::_RealOrQuantity,
    μ1::_RealOrQuantity,
    σ1::_RealOrQuantity,
    μ2::_RealOrQuantity,
    σ2::_RealOrQuantity,
    m1_low::_RealOrQuantity,
    δm1::_RealOrQuantity,
    λ0::Real,
    λ1::Real,
    βq::Real,
    m2_low::_RealOrQuantity,
    δm2::_RealOrQuantity,
    m_high::_RealOrQuantity = DEFAULT_BBH_M_HIGH,
)
    m2_low = _to_unit(m2_low, _MASS_UNIT)
    δm2 = _to_unit(δm2, _MASS_UNIT)
    primary = DefaultBBHPrimaryMass(;
        α1,
        α2,
        m_break,
        μ1,
        σ1,
        μ2,
        σ2,
        m1_low,
        δm1,
        λ0,
        λ1,
        m_high,
    )
    T = promote_type(
        Float64,
        typeof(primary.m1_low),
        typeof(βq),
        typeof(m2_low),
        typeof(δm2),
    )
    d = DefaultBBHMassPair(primary, T(βq), T(m2_low), T(δm2))
    _validate_mass_pair(d)
    return d
end

function _validate_mass_pair(d::DefaultBBHMassPair)
    d.m2_low > 0 || throw(ArgumentError("m2_low must be positive"))
    d.m2_low <= d.primary.m1_low ||
        throw(ArgumentError("m2_low must be less than or equal to m1_low"))
    d.δm2 >= 0 || throw(ArgumentError("δm2 must be non-negative"))
    return nothing
end

Base.length(::DefaultBBHMassPair) = 2
Base.size(::DefaultBBHMassPair) = (2,)
Base.eltype(::Type{<:DefaultBBHMassPair{P, T}}) where {P, T} = promote_type(eltype(P), T)
Base.eltype(d::DefaultBBHMassPair) = eltype(typeof(d))

function Distributions.insupport(d::DefaultBBHMassPair, value::Tuple{<:Real, <:Real})
    m1, m2 = value
    return insupport(d.primary, m1) && d.m2_low <= m2 <= m1
end

function Distributions.insupport(d::DefaultBBHMassPair, value::AbstractVector{<:Real})
    length(value) == 2 || return false
    return insupport(d, (value[1], value[2]))
end

function _q_power_integral(d::DefaultBBHMassPair, q_low::Real, q_high::Real)
    return _power_integral(q_low, q_high, d.βq)
end

@inline _gauss_rule(::Val{16}) = _PLANCK_Q_GAUSS_16
@inline _gauss_rule(::Val{N}) where {N} = gausslegendre(N)

function _q_planck_taper_band_integral(
    q_low::Real,
    δq::Real,
    βq::Real,
    h::Real,
    order::Val{N} = Val(16),
) where {N}
    T = promote_type(typeof(q_low), typeof(δq), typeof(βq), typeof(h))
    h > 0 || return zero(T)
    x, w = _gauss_rule(order)
    scale = h / 2
    acc = zero(T)
    @inbounds for i in eachindex(x, w)
        t = scale * (x[i] + 1)
        acc += w[i] * (q_low + δq * t)^βq * _planck_unit_taper(t)
    end
    return δq * scale * acc
end

function _q_normalizer(d::DefaultBBHMassPair, m1::Real)
    q_low = d.m2_low / m1
    q_low < 1 || return zero(promote_type(typeof(q_low), typeof(d.βq)))
    d.δm2 == 0 && return _q_power_integral(d, q_low, one(q_low))

    # In q-space the taper has edge `q_low` and width `δq`, since
    # P(q·m₁; m2_low, δm2) = P((q - q_low) / δq). The conditional normalizer is the
    # fixed-rule tapered band integral plus the closed-form flat region above it.
    δq = d.δm2 / m1
    q_taper_high = min(q_low + δq, one(q_low))
    z = zero(promote_type(typeof(q_low), typeof(d.βq), typeof(δq)))
    if q_taper_high > q_low
        h = (q_taper_high - q_low) / δq
        z += _q_planck_taper_band_integral(q_low, δq, d.βq, h)
    end
    if q_taper_high < 1
        z += _q_power_integral(d, q_taper_high, one(q_low))
    end
    return z
end

function Distributions.logpdf(d::DefaultBBHMassPair, value::Tuple{<:Real, <:Real})
    insupport(d, value) || return -Inf
    m1, m2 = value
    q = m2 / m1
    log_s2 = _log_planck_taper(m2, d.m2_low, d.δm2)
    log_s2 == -Inf && return -Inf
    zq = _q_normalizer(d, m1)
    zq > 0 || return -Inf
    return logpdf(d.primary, m1) + d.βq * log(q) + log_s2 - log(zq) - log(m1)
end

function Distributions._logpdf(d::DefaultBBHMassPair, x::AbstractVector{<:Real})
    return logpdf(d, (x[1], x[2]))
end

function _rand_primary_proposal(rng::AbstractRNG, d::DefaultBBHPrimaryMass)
    u = rand(rng) * (d.λ0 + d.λ1 + d.λ2)
    u < d.λ0 && return rand(rng, d.broken)
    u < d.λ0 + d.λ1 && return rand(rng, d.peak1)
    return rand(rng, d.peak2)
end

function Random.rand(rng::AbstractRNG, d::DefaultBBHPrimaryMass)
    while true
        m1 = _rand_primary_proposal(rng, d)
        m1 < d.m_high || continue
        rand(rng) <= planck_taper(m1, d.m1_low, d.δm1) && return m1
    end
end

function _rand_q_power(rng::AbstractRNG, βq::Real, q_low::Real)
    q_low < 1 || return one(q_low)
    u = rand(rng)
    a = βq + 1
    if abs(a) <= _SQRT_EPS_FLOAT64
        return q_low * exp(u * log(1 / q_low))
    end
    return (q_low^a + u * (1 - q_low^a))^(1 / a)
end

function _rand_q(rng::AbstractRNG, d::DefaultBBHMassPair, m1::Real)
    q_low = d.m2_low / m1
    while true
        q = _rand_q_power(rng, d.βq, q_low)
        rand(rng) <= planck_taper(q * m1, d.m2_low, d.δm2) && return q
    end
end

function Random.rand(rng::AbstractRNG, d::DefaultBBHMassPair)
    m1 = rand(rng, d.primary)
    q = _rand_q(rng, d, m1)
    return [m1, q * m1]
end

function Distributions._rand!(
    rng::AbstractRNG,
    d::DefaultBBHMassPair,
    x::AbstractVector{<:Real},
)
    length(x) == 2 || throw(ArgumentError("DEFAULT BBH mass pair expects length-2 output"))
    sample = rand(rng, d)
    x[1] = sample[1]
    x[2] = sample[2]
    return x
end
