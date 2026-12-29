using DynamicQuantities: ustrip
using Hubble:
    BackgroundSolver,
    CosmologySolution,
    cosmology,
    lookback_time,
    redshift_at_lookback_time,
    solve
using Distributions
using FastGaussQuadrature: gausslegendre

"""
    DelayConvolvedRate(formation_rate, delay; n_delay_nodes = 48, maximum_formation_redshift = 20.0)

Source-frame merger rate of binaries formed at an [`AbstractRateDensity`](@ref)
`formation_rate` and merged after a delay `τ ~ delay` in Gyr. The convolution is

    R_m(z) ∝ ∫ p(τ) ψ(z_f(t_L(z) + τ)) dτ,

where `ψ` is the formation rate and `t_L` is the lookback time. Formation is cut off
above `maximum_formation_redshift`, independently of the merger grid in
[`RedshiftDistribution`](@ref). The result is rescaled to `R_m(0) = ψ(0)`.

The integral uses fixed-order Gauss–Legendre quadrature in the delay's probability
variable `u = F(τ)`, up to `F(t_L(z_cut) - t_L(z))`. The formation model receives
`params` as given and must return a plain number in Gpc⁻³ yr⁻¹.

    RedshiftDistribution(DelayConvolvedRate(MadauDickinson(), PowerLawDelay(-1, 0.02, 13)); params)
"""
struct DelayConvolvedRate{
    F <: AbstractRateDensity,
    D <: UnivariateDistribution,
    W,
    T <: Real,
} <:
    AbstractRateDensity
    formation_rate::F
    delay::D
    gl_rule::W
    maximum_formation_redshift::T
end

function DelayConvolvedRate(
    formation_rate::AbstractRateDensity,
    delay::UnivariateDistribution;
    n_delay_nodes::Integer = 48,
    maximum_formation_redshift::Real = 20.0,
)
    return DelayConvolvedRate(
        formation_rate,
        delay,
        gausslegendre(n_delay_nodes),
        maximum_formation_redshift,
    )
end

"""
    formation_rate_density(d::RedshiftDistribution{<:DelayConvolvedRate}, z)

Source-frame formation rate density in Gpc⁻³ yr⁻¹ before convolution with the delay
distribution, evaluated at `z` with the parameters used to build `d`.
"""
formation_rate_density(
    d::RedshiftDistribution{<:DelayConvolvedRate},
    z::Real,
) = rate_density(d.source_frame.formation_rate, z, d.params)

# `sol` carries the age of the universe, which every inversion at a delay node reuses.
function _delayed_integral(
    r::DelayConvolvedRate,
    formation_rate,
    sol::CosmologySolution,
    t_cut,
    local_rate,
    z,
    params,
)
    t_merger = lookback_time(sol.cosmology, z)
    # Clip into the support so `cdf` saturates at 0 and 1.
    available = clamp(t_cut - t_merger, minimum(r.delay), maximum(r.delay))
    u, w = _gauss_legendre_nodes_weights(
        zero(available),
        cdf(r.delay, available),
        r.gl_rule,
    )
    acc = zero(first(w) * local_rate)
    for k in eachindex(u, w)
        z_f = redshift_at_lookback_time(sol, t_merger + quantile(r.delay, u[k]))
        acc += w[k] * rate_density(formation_rate, z_f, params)
    end
    return acc
end

# The local rate and delay integral at `z = 0` normalize to `R_m(0) = ψ(0)`.
struct _PreparedDelayConvolvedRate{
    R <: DelayConvolvedRate,
    F,
    S <: CosmologySolution,
    T,
    L,
    I,
}
    rate::R
    formation_rate::F
    sol::S
    t_cut::T
    local_rate::L
    local_integral::I
end

function _prepare_rate(r::DelayConvolvedRate, params)
    c = ustrip(cosmology(params))
    # Only the age is needed, so no integrals are tabulated and the grid is a placeholder.
    sol = solve(c, BackgroundSolver(; distance = false, lookback = false); grid = [0.0])
    t_cut = lookback_time(c, r.maximum_formation_redshift)
    formation_rate = _prepare_rate(r.formation_rate, params)
    local_rate = rate_density(formation_rate, 0.0, params)
    local_integral = _delayed_integral(
        r,
        formation_rate,
        sol,
        t_cut,
        local_rate,
        0.0,
        params,
    )
    return _PreparedDelayConvolvedRate(
        r,
        formation_rate,
        sol,
        t_cut,
        local_rate,
        local_integral,
    )
end

function rate_density(p::_PreparedDelayConvolvedRate, z::Real, params)
    integral = if iszero(z)
        p.local_integral
    else
        _delayed_integral(p.rate, p.formation_rate, p.sol, p.t_cut, p.local_rate, z, params)
    end
    return integral * p.local_rate / p.local_integral
end

function rate_density(r::DelayConvolvedRate, z::Real, params)
    return rate_density(_prepare_rate(r, params), z, params)
end
