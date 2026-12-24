using Distributions
using FastGaussQuadrature: gausslegendre
using Random

abstract type SourceMassPairDistribution <:
    Distribution{
        Distributions.NamedTupleVariate{(:source_frame_mass_1, :source_frame_mass_2)},
        Continuous,
    } end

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
        α₁, α₂, m_break, μ₁, σ₁, μ₂, σ₂, m₁_low, δm₁, λ₀, λ₁, m_high = 300.0,
    )

Primary source-frame mass law of the DEFAULT BBH model: a broken power law (weight `λ₀`,
slopes `α₁` and `α₂` below and above `m_break`) plus two Gaussian peaks (weights `λ₁` and
`1 - λ₀ - λ₁`), truncated to `[m₁_low, m_high)` and multiplied by a [`planck_taper`](@ref)
of width `δm₁` above `m₁_low`.

`m_break`, `μ₁`, `σ₁`, `μ₂`, `σ₂`, `m₁_low`, `δm₁` and `m_high` are plain numbers in solar
masses or DynamicQuantities quantities with mass dimensions. Both kinds can be mixed, and
a quantity with other dimensions throws a `DimensionError`. Quantities are converted once
here, so the distribution stores plain numbers. Evaluate it at plain solar masses; its
density is per solar mass whatever the input units.

These calls are equivalent:

    DefaultBBHPrimaryMass(;
        α₁ = 1.5, α₂ = 4.0, m_break = 35.0, μ₁ = 10.0, σ₁ = 2.0, μ₂ = 35.0, σ₂ = 6.0,
        m₁_low = 5.0, δm₁ = 4.0, λ₀ = 0.55, λ₁ = 0.25,
    )

    using DynamicQuantities
    Msun = us"Constants.M_sun"
    DefaultBBHPrimaryMass(;
        α₁ = 1.5, α₂ = 4.0, m_break = 35Msun, μ₁ = 10Msun, σ₁ = 2Msun, μ₂ = 35Msun,
        σ₂ = 6Msun, m₁_low = 5Msun, δm₁ = 4Msun, λ₀ = 0.55, λ₁ = 0.25,
    )

Masses in kg and expanded inputs (`u"..."`) can round in the last digit, which matters when
two bounds are meant to be equal. DynamicQuantities and LAL use slightly different solar
masses, so masses given in kg differ from the LAL scale by about 3.5e-10 (relative).
"""
struct DefaultBBHPrimaryMass{T <: Real, B, G, N <: Real} <: ContinuousUnivariateDistribution
    m₁_low::T
    δm₁::T
    λ₀::T
    λ₁::T
    λ₂::T
    m_high::T
    broken::B # untapered broken power law (weight λ₀)
    peak1::G  # truncated Gaussian peak (weight λ₁)
    peak2::G  # truncated Gaussian peak (weight λ₂)
    log_taper_norm::N
end

function DefaultBBHPrimaryMass(;
    α₁::Real,
    α₂::Real,
    m_break::_RealOrQuantity,
    μ₁::_RealOrQuantity,
    σ₁::_RealOrQuantity,
    μ₂::_RealOrQuantity,
    σ₂::_RealOrQuantity,
    m₁_low::_RealOrQuantity,
    δm₁::_RealOrQuantity,
    λ₀::Real,
    λ₁::Real,
    m_high::_RealOrQuantity = DEFAULT_BBH_M_HIGH,
)
    m_break = _to_unit(m_break, _MASS_UNIT)
    μ₁ = _to_unit(μ₁, _MASS_UNIT)
    σ₁ = _to_unit(σ₁, _MASS_UNIT)
    μ₂ = _to_unit(μ₂, _MASS_UNIT)
    σ₂ = _to_unit(σ₂, _MASS_UNIT)
    m₁_low = _to_unit(m₁_low, _MASS_UNIT)
    δm₁ = _to_unit(δm₁, _MASS_UNIT)
    m_high = _to_unit(m_high, _MASS_UNIT)
    T = promote_type(
        Float64,
        typeof(α₁),
        typeof(α₂),
        typeof(m_break),
        typeof(μ₁),
        typeof(σ₁),
        typeof(μ₂),
        typeof(σ₂),
        typeof(m₁_low),
        typeof(δm₁),
        typeof(λ₀),
        typeof(λ₁),
        typeof(m_high),
    )
    α₁ = T(α₁)
    α₂ = T(α₂)
    m_break = T(m_break)
    μ₁ = T(μ₁)
    σ₁ = T(σ₁)
    μ₂ = T(μ₂)
    σ₂ = T(σ₂)
    m₁_low = T(m₁_low)
    δm₁ = T(δm₁)
    λ₀ = T(λ₀)
    λ₁ = T(λ₁)
    λ₂ = one(T) - λ₀ - λ₁
    m_high = T(m_high)
    _validate_primary_parameters(m₁_low, m_break, m_high, σ₁, σ₂, δm₁, λ₀, λ₁, λ₂)
    broken, peak1, peak2 = _primary_components(
        α₁,
        α₂,
        m_break,
        μ₁,
        σ₁,
        μ₂,
        σ₂,
        m₁_low,
        m_high,
    )
    primary = DefaultBBHPrimaryMass{T, typeof(broken), typeof(peak1), T}(
        m₁_low,
        δm₁,
        λ₀,
        λ₁,
        λ₂,
        m_high,
        broken,
        peak1,
        peak2,
        zero(T),
    )
    log_taper_norm = log(_primary_taper_normalizer(primary))
    return DefaultBBHPrimaryMass{T, typeof(broken), typeof(peak1), T}(
        m₁_low,
        δm₁,
        λ₀,
        λ₁,
        λ₂,
        m_high,
        broken,
        peak1,
        peak2,
        log_taper_norm,
    )
end

function _validate_primary_parameters(
    m₁_low::Real,
    m_break::Real,
    m_high::Real,
    σ₁::Real,
    σ₂::Real,
    δm₁::Real,
    λ₀::Real,
    λ₁::Real,
    λ₂::Real,
)
    0 < m₁_low < m_break < m_high ||
        throw(ArgumentError("mass bounds must satisfy 0 < m₁_low < m_break < m_high"))
    σ₁ > 0 || throw(ArgumentError("σ₁ must be positive"))
    σ₂ > 0 || throw(ArgumentError("σ₂ must be positive"))
    δm₁ >= 0 || throw(ArgumentError("δm₁ must be non-negative"))
    λ₀ >= 0 || throw(ArgumentError("λ₀ must be non-negative"))
    λ₁ >= 0 || throw(ArgumentError("λ₁ must be non-negative"))
    λ₂ >= 0 || throw(ArgumentError("1 - λ₀ - λ₁ must be non-negative"))
    λ₀ + λ₁ + λ₂ > 0 || throw(ArgumentError("at least one mixture weight must be positive"))
    return nothing
end

Base.minimum(d::DefaultBBHPrimaryMass) = d.m₁_low
Base.maximum(d::DefaultBBHPrimaryMass) = d.m_high
Base.eltype(::Type{<:DefaultBBHPrimaryMass{T}}) where {T} = T
Base.eltype(d::DefaultBBHPrimaryMass) = eltype(typeof(d))

function Distributions.insupport(d::DefaultBBHPrimaryMass, value::Real)
    return d.m₁_low <= value < d.m_high
end

function _primary_components(
    α₁::Real,
    α₂::Real,
    m_break::Real,
    μ₁::Real,
    σ₁::Real,
    μ₂::Real,
    σ₂::Real,
    m₁_low::Real,
    m_high::Real,
)
    broken = BrokenPowerLaw(α₁, α₂, m_break, m₁_low, m_high)
    peak1 = truncated(Normal(μ₁, σ₁), m₁_low, m_high)
    peak2 = truncated(Normal(μ₂, σ₂), m₁_low, m_high)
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
        log(d.λ₀) + logpdf(d.broken, m),
        log(d.λ₁) + logpdf(d.peak1, m),
        log(d.λ₂) + logpdf(d.peak2, m),
    )
end

@inline function _primary_log_unnormalized(d::DefaultBBHPrimaryMass, m::Real)
    insupport(d, m) || return -Inf
    log_s = _log_planck_taper(m, d.m₁_low, d.δm₁)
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
# * the taper band `[m₁_low, m₁_low + δm₁]`, where the Planck taper is not one, by a
#   fixed 64-node Gauss–Legendre rule. The mixture has a kink at `m_break` (the broken
#   power law), so the band is split there when the break falls inside it;
# * the flat region above the band, where the taper is exactly one, in closed form: every
#   mixture component is a normalized distribution, so its mass there is
#   `Σ λᵢ · ccdfᵢ(taper_high)`.
function _primary_taper_normalizer(d::DefaultBBHPrimaryMass)
    d.δm₁ == 0 && return one(promote_type(typeof(d.m₁_low), typeof(d.log_taper_norm)))

    f = m -> exp(_primary_log_unnormalized(d, m))
    taper_high = min(d.m₁_low + d.δm₁, d.m_high)
    rule = _PRIMARY_BAND_GAUSS_LEGENDRE
    m_break = d.broken.lower.high
    if d.m₁_low < m_break < taper_high
        z = _gl_integral(f, d.m₁_low, m_break, rule) +
            _gl_integral(f, m_break, taper_high, rule)
    else
        z = _gl_integral(f, d.m₁_low, taper_high, rule)
    end
    if taper_high < d.m_high
        z += d.λ₀ * ccdf(d.broken, taper_high) +
            d.λ₁ * ccdf(d.peak1, taper_high) +
            d.λ₂ * ccdf(d.peak2, taper_high)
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
        α₁, α₂, m_break, μ₁, σ₁, μ₂, σ₂, m₁_low, δm₁, λ₀, λ₁, βq, m₂_low, δm₂,
        m_high = 300.0,
    )

Joint source-frame law of `(m₁, m₂)` in the DEFAULT BBH model. The primary follows
[`DefaultBBHPrimaryMass`](@ref). Given `m₁`, the mass ratio `q = m₂/m₁` has density
proportional to `q^βq` times a [`planck_taper`](@ref) in `m₂` of width `δm₂` above `m₂_low`,
on `m₂_low ≤ m₂ ≤ m₁`. Requires `m₂_low ≤ m₁_low`.

`m₂_low`, `δm₂` and the masses of the primary law are plain numbers in solar masses or
DynamicQuantities quantities with mass dimensions. Both kinds can be mixed, and a quantity
with other dimensions throws a `DimensionError`. Quantities are converted once here, so the
distribution stores plain numbers. Evaluate it at plain solar masses; its density is per
solar mass squared whatever the input units.

These calls are equivalent:

    primary = (;
        α₁ = 1.5, α₂ = 4.0, m_break = 35.0, μ₁ = 10.0, σ₁ = 2.0, μ₂ = 35.0, σ₂ = 6.0,
        m₁_low = 5.0, δm₁ = 4.0, λ₀ = 0.55, λ₁ = 0.25,
    )
    DefaultBBHMassPair(; primary..., βq = 1.2, m₂_low = 4.0, δm₂ = 3.0)

    using DynamicQuantities
    Msun = us"Constants.M_sun"
    DefaultBBHMassPair(; primary..., βq = 1.2, m₂_low = 4Msun, δm₂ = 3Msun)

Masses in kg and expanded inputs (`u"..."`) can round in the last digit, which matters when
two bounds are meant to be equal. DynamicQuantities and LAL use slightly different solar
masses, so masses given in kg differ from the LAL scale by about 3.5e-10 (relative).
"""
struct DefaultBBHMassPair{P <: DefaultBBHPrimaryMass, T <: Real} <:
    SourceMassPairDistribution
    primary::P
    βq::T
    m₂_low::T
    δm₂::T
end

function DefaultBBHMassPair(;
    α₁::Real,
    α₂::Real,
    m_break::_RealOrQuantity,
    μ₁::_RealOrQuantity,
    σ₁::_RealOrQuantity,
    μ₂::_RealOrQuantity,
    σ₂::_RealOrQuantity,
    m₁_low::_RealOrQuantity,
    δm₁::_RealOrQuantity,
    λ₀::Real,
    λ₁::Real,
    βq::Real,
    m₂_low::_RealOrQuantity,
    δm₂::_RealOrQuantity,
    m_high::_RealOrQuantity = DEFAULT_BBH_M_HIGH,
)
    m₂_low = _to_unit(m₂_low, _MASS_UNIT)
    δm₂ = _to_unit(δm₂, _MASS_UNIT)
    primary = DefaultBBHPrimaryMass(;
        α₁,
        α₂,
        m_break,
        μ₁,
        σ₁,
        μ₂,
        σ₂,
        m₁_low,
        δm₁,
        λ₀,
        λ₁,
        m_high,
    )
    T = promote_type(
        Float64,
        typeof(primary.m₁_low),
        typeof(βq),
        typeof(m₂_low),
        typeof(δm₂),
    )
    d = DefaultBBHMassPair(primary, T(βq), T(m₂_low), T(δm₂))
    _validate_mass_pair(d)
    return d
end

function _validate_mass_pair(d::DefaultBBHMassPair)
    d.m₂_low > 0 || throw(ArgumentError("m₂_low must be positive"))
    d.m₂_low <= d.primary.m₁_low ||
        throw(ArgumentError("m₂_low must be less than or equal to m₁_low"))
    d.δm₂ >= 0 || throw(ArgumentError("δm₂ must be non-negative"))
    return nothing
end

Base.length(::DefaultBBHMassPair) = 2
Base.size(::DefaultBBHMassPair) = (2,)
Base.eltype(::Type{<:DefaultBBHMassPair{P, T}}) where {P, T} = promote_type(eltype(P), T)
Base.eltype(d::DefaultBBHMassPair) = eltype(typeof(d))

function Distributions.insupport(d::DefaultBBHMassPair, value::Tuple{<:Real, <:Real})
    m1, m2 = value
    return insupport(d.primary, m1) && d.m₂_low <= m2 <= m1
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
    q_low = d.m₂_low / m1
    q_low < 1 || return zero(promote_type(typeof(q_low), typeof(d.βq)))
    d.δm₂ == 0 && return _q_power_integral(d, q_low, one(q_low))

    # In q-space the taper has edge `q_low` and width `δq`, since
    # P(q·m₁; m₂_low, δm₂) = P((q - q_low) / δq). The conditional normalizer is the
    # fixed-rule tapered band integral plus the closed-form flat region above it.
    δq = d.δm₂ / m1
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
    m1, m2 = value
    T = promote_type(typeof(m1), typeof(m2), eltype(d), Float64)
    insupport(d, value) || return T(-Inf)
    q = m2 / m1
    log_s2 = _log_planck_taper(m2, d.m₂_low, d.δm₂)
    log_s2 == -Inf && return T(-Inf)
    zq = _q_normalizer(d, m1)
    zq > 0 || return T(-Inf)
    # The primary law returns a `Float64` where its density is zero.
    return T(logpdf(d.primary, m1) + d.βq * log(q) + log_s2 - log(zq) - log(m1))
end

function _rand_primary_proposal(rng::AbstractRNG, d::DefaultBBHPrimaryMass)
    u = rand(rng) * (d.λ₀ + d.λ₁ + d.λ₂)
    u < d.λ₀ && return rand(rng, d.broken)
    u < d.λ₀ + d.λ₁ && return rand(rng, d.peak1)
    return rand(rng, d.peak2)
end

function Random.rand(rng::AbstractRNG, d::DefaultBBHPrimaryMass)
    while true
        m1 = _rand_primary_proposal(rng, d)
        m1 < d.m_high || continue
        rand(rng) <= planck_taper(m1, d.m₁_low, d.δm₁) && return m1
    end
end

function _rand_q_power(rng::AbstractRNG, βq::Real, q_low::Real)
    q_low < 1 || return one(q_low)
    return _power_quantile(rand(rng), q_low, one(q_low), βq)
end

function _rand_q(rng::AbstractRNG, d::DefaultBBHMassPair, m1::Real)
    q_low = d.m₂_low / m1
    while true
        q = _rand_q_power(rng, d.βq, q_low)
        rand(rng) <= planck_taper(q * m1, d.m₂_low, d.δm₂) && return q
    end
end

function Random.rand(rng::AbstractRNG, d::DefaultBBHMassPair)
    m1 = rand(rng, d.primary)
    q = _rand_q(rng, d, m1)
    return (; source_frame_mass_1 = m1, source_frame_mass_2 = q * m1)
end
