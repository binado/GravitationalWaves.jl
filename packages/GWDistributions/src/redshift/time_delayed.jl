using DynamicQuantities: ustrip
using Hubble:
    AbstractCosmology,
    BackgroundSolver,
    CosmologySolution,
    lookback_time,
    redshift_at_lookback_time,
    solve
using Distributions
using FastGaussQuadrature: gausslegendre

"""
    DelayConvolvedRate(formation_rate, delay, cosmology; n_delay_nodes = 48,
                       maximum_formation_redshift = 20.0)

Source-frame merger rate of binaries formed at an [`AbstractRateDensity`](@ref)
`formation_rate` and merged after a delay `τ ~ delay` in Gyr. The convolution is

    R_m(z) ∝ ∫ p(τ) ψ(z_f(t_L(z) + τ)) dτ,

where `ψ` is the formation rate and `t_L` is the lookback time in `cosmology`, a
`Hubble.AbstractCosmology`. Formation is cut off above `maximum_formation_redshift`,
independently of the merger grid in [`RedshiftDistribution`](@ref). The result is rescaled to
`R_m(0) = ψ(0)`, which is computed once at construction.

The integral uses fixed-order Gauss–Legendre quadrature in the delay's probability
variable `u = F(τ)`, up to `F(t_L(z_cut) - t_L(z))`. A formation rate that returns a
quantity throws an `ArgumentError`.

    c = Hubble.FlatLCDM(67.66, 0.30966)
    formation = MadauDickinson(; γ = 2.7, κ = 3.0, zₚ = 2.0, R₀ = 17.0)
    rate = DelayConvolvedRate(formation, PowerLawDelay(-1, 0.02, 13), c)
    RedshiftDistribution(rate, c)
"""
struct DelayConvolvedRate{
    F <: AbstractRateDensity,
    D <: UnivariateDistribution,
    S <: CosmologySolution,
    W,
    T <: Real,
    L <: Real,
    I <: Real,
} <:
    AbstractRateDensity
    formation_rate::F
    delay::D
    sol::S # its age of the universe is reused by every inversion at a delay node
    gl_rule::W
    t_cut::T          # lookback time of the formation cutoff
    local_rate::L     # ψ(0)
    local_integral::I # delay integral at z = 0
end

function DelayConvolvedRate(
    formation_rate::AbstractRateDensity,
    delay::UnivariateDistribution,
    cosmology::AbstractCosmology;
    n_delay_nodes::Integer = 48,
    maximum_formation_redshift::Real = 20.0,
)
    c = ustrip(cosmology)
    # Only the age is needed, so no integrals are tabulated and the grid is a placeholder.
    sol = solve(c, BackgroundSolver(; distance = false, lookback = false); grid = [0.0])
    gl_rule = gausslegendre(n_delay_nodes)
    t_cut = lookback_time(c, maximum_formation_redshift)
    local_rate = rate_density(formation_rate, 0.0)
    _check_plain_rates(local_rate)
    local_integral = _delay_integral(
        formation_rate,
        delay,
        sol,
        gl_rule,
        t_cut,
        local_rate,
        0.0,
    )
    return DelayConvolvedRate(
        formation_rate,
        delay,
        sol,
        gl_rule,
        t_cut,
        local_rate,
        local_integral,
    )
end

function _delay_integral(formation_rate, delay, sol, gl_rule, t_cut, local_rate, z)
    t_merger = lookback_time(sol.cosmology, z)
    # Clip into the support so `cdf` saturates at 0 and 1.
    available = clamp(t_cut - t_merger, minimum(delay), maximum(delay))
    u, w = _gauss_legendre_nodes_weights(zero(available), cdf(delay, available), gl_rule)
    integral = zero(first(w) * local_rate)
    for (uₖ, wₖ) in zip(u, w)
        z_f = redshift_at_lookback_time(sol, t_merger + quantile(delay, uₖ))
        integral += wₖ * rate_density(formation_rate, z_f)
    end
    return integral
end

function rate_density(r::DelayConvolvedRate, z::Real)
    integral = _delay_integral(
        r.formation_rate,
        r.delay,
        r.sol,
        r.gl_rule,
        r.t_cut,
        r.local_rate,
        z,
    )
    return integral * r.local_rate / r.local_integral
end
