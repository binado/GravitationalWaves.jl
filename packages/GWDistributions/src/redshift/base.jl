import Hubble
using DynamicQuantities: ustrip
using Hubble: solve
using Distributions
using Random

"""
    AbstractRateDensity

Source-frame rate model. Subtypes implement [`rate_density`](@ref)
to evaluate the rate at a redshift with the supplied parameters.
"""
abstract type AbstractRateDensity end

Base.broadcastable(model::AbstractRateDensity) = Ref(model)

"""
    rate_density(model::AbstractRateDensity, z::Real, params)

Source-frame rate density at redshift `z`, as a plain number in Gpc⁻³ yr⁻¹.
`params` is the original parameter `NamedTuple`, including any quantities.
Implement this method to define a model for [`RedshiftDistribution`](@ref)
or a formation rate for [`DelayConvolvedRate`](@ref). Annotate `z::Real`: an untyped `z` is
ambiguous with the vector method below.
"""
function rate_density end

# Work that depends on `params` but not on `z`, done once before evaluating a rate at many
# redshifts. Evaluate the prepared model using rate_density with the same `params`.
# Models that depend on the cosmology implement the method that takes the factory.
_prepare_rate(model::AbstractRateDensity, params) = model
_prepare_rate(model::AbstractRateDensity, params, cosmology) = _prepare_rate(model, params)

# A table strips no units, so a rate that carries them would give a wrong normalizer.
function _check_plain_rates(rates)
    any(_is_quantity, rates) &&
        throw(ArgumentError(
            "the rate function must return a plain number in Gpc⁻³ yr⁻¹, not a quantity",
        ))
    return nothing
end

"""
    rate_density(model::AbstractRateDensity, z::AbstractVector, params; cosmology = Hubble.cosmology)

Source-frame rate density at each redshift in `z`, in order, as plain numbers in
Gpc⁻³ yr⁻¹. Work that does not depend on redshift, such as the normalization of
[`DelayConvolvedRate`](@ref), is done once per call. If the model returns a quantity, even a
dimensionless one, this throws an `ArgumentError`.
`cosmology(params)` supplies the lookback times for delayed rates. The scalar
`DelayConvolvedRate` method accepts the same keyword. Custom models receive the factory only
through `GWDistributions._prepare_rate(model, params, cosmology)`.
"""
function rate_density(
    model::AbstractRateDensity,
    z::AbstractVector{<:Real},
    params::NamedTuple;
    cosmology = nothing,
)
    factory = isnothing(cosmology) ? Hubble.cosmology : cosmology
    prepared = _prepare_rate(model, params, factory)
    # A model with nothing to prepare may have its own vector method, which takes no keyword.
    # `nothing` marks the call that comes back here when it has none.
    prepared === model && !isnothing(cosmology) && return rate_density(model, z, params)
    return _rate_grid(prepared, z, params)
end

function _rate_grid(prepared, z, params)
    rate = rate_density.(Ref(prepared), z, Ref(params))
    _check_plain_rates(rate)
    return rate
end

# Observer-frame dN/(dt dz), in the volume units of `Rₘ` and the all-sky `dVcdz`.
_differential_merger_rate(z, Rₘ, dVcdz) = @. Rₘ / (1 + z) * dVcdz

"""
    RedshiftDistribution(model::AbstractRateDensity; params, minimum_redshift = 0.0,
                         maximum_redshift = 10.0, n_grid = 1000, cosmology = Hubble.cosmology)

Detector-frame redshift distribution induced by a source-frame merger-rate density
`ψ(z)`,

    p(z | θ) ∝ ψ(z) / (1 + z) · dV_c/dz,

tabulated on a linear grid and wrapped in an [`InterpolatedDistribution`](@ref), which owns
the normalization, `logpdf`, `cdf`, `quantile` and `rand`.

The factory `cosmology(params)` sets the volume element and any delay lookback times. A custom
model that wraps a delayed rate must forward it, as described in [`rate_density`](@ref).
The resolved cosmology is available as `d.cosmology`. By default,
`params` is a `NamedTuple` holding the cosmology keys of Hubble (`H₀`, `Ωₘ`,
optionally `w0`, `wa`) plus the rate model parameters. `H₀` is a plain number in km/s/Mpc or a DynamicQuantities quantity with
inverse-time dimensions; every result is a plain number either way.

[`rate_density`](@ref)`(model, z, params)` receives `params` as given, including any
quantities, and must return a plain number in Gpc⁻³ yr⁻¹. If it returns a quantity, even a
dimensionless one, building the table throws an `ArgumentError`.

The all-sky `dV_c/dz` comes from a `CosmologySolution` from `solve` on this redshift grid.
Note that `minimum_redshift = 0` puts a zero-density node at the left edge, since `dV_c/dz`
vanishes at `z = 0`.
"""
struct RedshiftDistribution{
    S <: AbstractRateDensity,
    P <: NamedTuple,
    C <: Hubble.AbstractCosmology,
    D <: InterpolatedDistribution,
} <:
    ContinuousUnivariateDistribution
    source_frame::S
    params::P
    cosmology::C
    dist::D
end

function RedshiftDistribution(
    model::AbstractRateDensity;
    params::NamedTuple,
    minimum_redshift::Real = 0.0,
    maximum_redshift::Real = 10.0,
    n_grid::Integer = 1000,
    cosmology = Hubble.cosmology,
)
    z = collect(range(minimum_redshift, maximum_redshift, n_grid))
    c = ustrip(cosmology(params))
    sol = solve(c; grid = z)
    dVc = 4π .* Hubble.comoving_volume_element(sol)
    rate = rate_density(model, z, params; cosmology = Returns(c))
    y = _differential_merger_rate(z, rate, dVc)
    return RedshiftDistribution(model, params, c, InterpolatedDistribution(z, y))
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
    rate_density(d::RedshiftDistribution, z::AbstractVector)

Source-frame merger rate density in Gpc⁻³ yr⁻¹ at `z`, with the parameters used to build
`d`. If the model is [`DelayConvolvedRate`](@ref), this is the rate after applying the delay.
To evaluate a model with other parameters, call [`rate_density`](@ref)`(model, z, params)`.
"""
function rate_density(d::RedshiftDistribution, z::Real)
    prepared = _prepare_rate(d.source_frame, d.params, Returns(d.cosmology))
    return rate_density(prepared, z, d.params)
end
rate_density(d::RedshiftDistribution, z::AbstractVector{<:Real}) = rate_density(
    d.source_frame,
    z,
    d.params;
    cosmology = Returns(d.cosmology),
)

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
