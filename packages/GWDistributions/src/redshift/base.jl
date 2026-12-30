using DynamicQuantities: ustrip
using Hubble: AbstractCosmology, comoving_volume_element, solve
using Distributions
using Random

"""
    AbstractRateDensity

Source-frame merger-rate density as a function of redshift. A rate holds its own parameters,
like a distribution in Distributions.jl. Subtypes implement [`rate_density`](@ref).
"""
abstract type AbstractRateDensity end

Base.broadcastable(rate::AbstractRateDensity) = Ref(rate)

"""
    rate_density(rate::AbstractRateDensity, z::Real)

Source-frame rate density at redshift `z`, as a plain number in Gpc⁻³ yr⁻¹. Broadcast it over
a grid with `rate_density.(rate, z)`.

Implement this method to define a rate for [`RedshiftDistribution`](@ref) or a formation rate
for [`DelayConvolvedRate`](@ref). Convert quantities to plain numbers in the constructor.

    struct PowerLawRate{T <: Real} <: AbstractRateDensity
        R₀::T
        γ::T
    end
    GWDistributions.rate_density(r::PowerLawRate, z::Real) = r.R₀ * (1 + z)^r.γ
"""
function rate_density end

# Tables and integrals strip no units, so a rate that carries them would be off by the factor
# between its unit and Gpc⁻³ yr⁻¹.
function _check_plain_rates(rates)
    any(_is_quantity, rates) &&
        throw(ArgumentError(
            "the rate must be a plain number in Gpc⁻³ yr⁻¹, not a quantity",
        ))
    return nothing
end

# Observer-frame dN/(dt dz), in the volume units of `Rₘ` and the all-sky `dVcdz`.
_differential_merger_rate(z, Rₘ, dVcdz) = @. Rₘ / (1 + z) * dVcdz

"""
    RedshiftDistribution(rate::AbstractRateDensity, cosmology; minimum_redshift = 0.0,
                         maximum_redshift = 10.0, n_grid = 1000)

Detector-frame redshift distribution induced by a source-frame merger-rate density
`ψ(z)`,

    p(z) ∝ ψ(z) / (1 + z) · dV_c/dz,

tabulated on a linear grid and wrapped in an [`InterpolatedDistribution`](@ref), which owns
the normalization, `logpdf`, `cdf`, `quantile` and `rand`.

`cosmology` is a `Hubble.AbstractCosmology` and sets the all-sky volume element `dV_c/dz`. It
is stored without units as `d.cosmology`, so every result is a plain number even when its
`H₀` is a quantity. The rate is stored as `d.rate`. For a [`DelayConvolvedRate`](@ref), pass
the cosmology that the rate was built with.

If [`rate_density`](@ref) returns a quantity, even a dimensionless one, building the table
throws an `ArgumentError`. Note that `minimum_redshift = 0` puts a zero-density node at the
left edge, since `dV_c/dz` vanishes at `z = 0`.

    c = Hubble.FlatLCDM(67.66, 0.30966)
    RedshiftDistribution(MadauDickinson(; γ = 2.7, κ = 3.0, zₚ = 2.0), c)
"""
struct RedshiftDistribution{
    R <: AbstractRateDensity,
    C <: AbstractCosmology,
    D <: InterpolatedDistribution,
} <:
    ContinuousUnivariateDistribution
    rate::R
    cosmology::C
    dist::D
end

function RedshiftDistribution(
    rate::AbstractRateDensity,
    cosmology::AbstractCosmology;
    minimum_redshift::Real = 0.0,
    maximum_redshift::Real = 10.0,
    n_grid::Integer = 1000,
)
    z = collect(range(minimum_redshift, maximum_redshift, n_grid))
    c = ustrip(cosmology)
    dVc = 4π .* comoving_volume_element(solve(c; grid = z))
    ψ = rate_density.(rate, z)
    _check_plain_rates(ψ)
    y = _differential_merger_rate(z, ψ, dVc)
    return RedshiftDistribution(rate, c, InterpolatedDistribution(z, y))
end

normalizer(d::RedshiftDistribution) = normalizer(d.dist)
Base.minimum(d::RedshiftDistribution) = minimum(d.dist)
Base.maximum(d::RedshiftDistribution) = maximum(d.dist)
Base.eltype(d::RedshiftDistribution) = eltype(d.dist)
Distributions.insupport(d::RedshiftDistribution, v::Real) = insupport(d.dist, v)
Distributions.logpdf(d::RedshiftDistribution, v::Real) = logpdf(d.dist, v)
Distributions.cdf(d::RedshiftDistribution, v::Real) = cdf(d.dist, v)
Distributions.quantile(d::RedshiftDistribution, q::Real) = quantile(d.dist, q)
Random.rand(rng::AbstractRNG, d::RedshiftDistribution) = rand(rng, d.dist)

"""
    rate_density(d::RedshiftDistribution, z::Real)

Source-frame merger rate density of `d.rate` at `z`, in Gpc⁻³ yr⁻¹.
"""
rate_density(d::RedshiftDistribution, z::Real) = rate_density(d.rate, z)

"""Redshift grid the table was built on (the interpolant abscissa)."""
redshift_grid(d::RedshiftDistribution) = d.dist.x

"""
    observer_merger_rate(d) -> Real

Total merger rate in mergers per second, `1e-9 ∫ ψ(z)/(1+z) dV_c/dz dz / yr`, with `ψ` in
Gpc⁻³ yr⁻¹.
"""
observer_merger_rate(d::RedshiftDistribution) = 1.0e-9 * normalizer(d) / JULIAN_YEAR_SEC

"""
    differential_merger_rate(d::RedshiftDistribution, z) -> Real

Observer-frame merger rate per unit redshift, in mergers per second, from the table of `d`.
It integrates over `z` to [`observer_merger_rate`](@ref)`(d)`.
"""
differential_merger_rate(d::RedshiftDistribution, z::Real) = observer_merger_rate(d) *
    pdf(d, z)
