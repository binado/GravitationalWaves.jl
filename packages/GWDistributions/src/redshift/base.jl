import Hubble
using DynamicQuantities: ustrip
using Hubble: cosmology, solve
using Distributions
using Random

"""
    AbstractSourceFrameDensity

Source-frame rate model. Subtypes implement [`source_frame_density`](@ref)
to evaluate the rate at a redshift with the supplied parameters.
"""
abstract type AbstractSourceFrameDensity end

Base.broadcastable(model::AbstractSourceFrameDensity) = Ref(model)

"""
    source_frame_density(model::AbstractSourceFrameDensity, z::Real, params)

Source-frame rate density at redshift `z`, as a plain number in Gpc⁻³ yr⁻¹.
`params` is the original parameter `NamedTuple`, including any quantities.
Implement this method to define a model for [`RedshiftDistribution`](@ref)
or a formation rate for [`TimeDelayed`](@ref). Annotate `z::Real`: an untyped `z` is
ambiguous with the vector method below.
"""
function source_frame_density end

# Work that depends on `params` but not on `z`, done once before evaluating a rate at many
# redshifts. Evaluate the prepared model using source_frame_density with the same `params`.
_prepare_rate(model::AbstractSourceFrameDensity, params) = model

# A table strips no units, so a rate that carries them would give a wrong normalizer.
function _check_plain_rates(rates)
    any(_is_quantity, rates) &&
        throw(ArgumentError(
            "the rate function must return a plain number in Gpc⁻³ yr⁻¹, not a quantity",
        ))
    return nothing
end

"""
    source_frame_density(model::AbstractSourceFrameDensity, z::AbstractVector, params)

Source-frame rate density at each redshift in `z`, in order, as plain numbers in
Gpc⁻³ yr⁻¹. Work that does not depend on redshift, such as the normalization of
[`TimeDelayed`](@ref), is done once per call. If the model returns a quantity, even a
dimensionless one, this throws an `ArgumentError`.
"""
function source_frame_density(
    model::AbstractSourceFrameDensity,
    z::AbstractVector{<:Real},
    params::NamedTuple,
)
    prepared = _prepare_rate(model, params)
    rate = source_frame_density.(Ref(prepared), z, Ref(params))
    _check_plain_rates(rate)
    return rate
end

"""
    RedshiftDistribution(model::AbstractSourceFrameDensity; params, minimum_redshift = 0.0,
                         maximum_redshift = 10.0, n_grid = 1000)

Detector-frame redshift distribution induced by a source-frame merger-rate density
`ψ(z)`,

    p(z | θ) ∝ ψ(z) / (1 + z) · dV_c/dz,

tabulated on a linear grid and wrapped in an [`InterpolatedDistribution`](@ref), which owns
the normalization, `logpdf`, `cdf`, `quantile` and `rand`.

`params` is a `NamedTuple` holding the cosmology keys of Hubble (`H₀`, `Ωₘ`,
optionally `w0`, `wa`) plus the rate model parameters. The
modified-propagation keys `Ξ₀` and `Ξₙ` are used by [`distance_ratio`](@ref) when
present. `H₀` is a plain number in km/s/Mpc or a DynamicQuantities quantity with
inverse-time dimensions; every result is a plain number either way.

[`source_frame_density`](@ref)`(model, z, params)` receives `params` as given, including any
quantities, and must return a plain number in Gpc⁻³ yr⁻¹. If it returns a quantity, even a
dimensionless one, building the table throws an `ArgumentError`.

The all-sky `dV_c/dz` comes from a `CosmologySolution` from `solve` on this redshift grid.
Note that `minimum_redshift = 0` puts a zero-density node at the left edge, since `dV_c/dz`
vanishes at `z = 0`.
"""
struct RedshiftDistribution{
    S <: AbstractSourceFrameDensity,
    P <: NamedTuple,
    D <: InterpolatedDistribution,
} <:
    ContinuousUnivariateDistribution
    source_frame::S
    params::P
    dist::D
end

function RedshiftDistribution(
    model::AbstractSourceFrameDensity;
    params::NamedTuple,
    minimum_redshift::Real = 0.0,
    maximum_redshift::Real = 10.0,
    n_grid::Integer = 1000,
)
    # Ignoring the former keys would silently give the propagation of general relativity.
    (haskey(params, :xi_0) || haskey(params, :xi_n)) &&
        throw(ArgumentError("`xi_0` and `xi_n` were renamed; use `Ξ₀` and `Ξₙ`"))
    z = collect(range(minimum_redshift, maximum_redshift, n_grid))
    sol = solve(ustrip(cosmology(params)); grid = z)
    dVc = 4π .* Hubble.comoving_volume_element(sol)
    rate = source_frame_density(model, z, params)
    y = @. rate / (1 + z) * dVc
    return RedshiftDistribution(model, params, InterpolatedDistribution(z, y))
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
    merger_rate(d, z)

Source-frame merger rate `ψ(z)` in Gpc⁻³ yr⁻¹, evaluated at `z` with the
parameters used to build `d`. If the model is [`TimeDelayed`](@ref), this is the
rate after applying the delay.
"""
merger_rate(d::RedshiftDistribution, z::Real) = source_frame_density(
    d.source_frame,
    z,
    d.params,
)

"""
    source_frame_density(d::RedshiftDistribution, z, params)

Evaluate the supplied source-frame rate in Gpc⁻³ yr⁻¹ with the given `params`.
For a [`TimeDelayed`](@ref) model, this evaluates its formation rate.
"""
source_frame_density(d::RedshiftDistribution, z::Real, params) = source_frame_density(
    d.source_frame,
    z,
    params,
)

"""Redshift grid the table was built on (the interpolant abscissa)."""
redshift_grid(d::RedshiftDistribution) = d.dist.x

"""
    total_merger_rate(d) -> Real

Total merger rate in mergers per second, `1e-9 ∫ ψ(z)/(1+z) dV_c/dz dz / yr`, with `ψ` in
Gpc⁻³ yr⁻¹.
"""
total_merger_rate(d::RedshiftDistribution) = 1.0e-9 * normalizer(d) / JULIAN_YEAR_SEC

"""
    distance_ratio(d, z)

GW-to-EM luminosity-distance ratio `Ξ(z)`: from `Ξ₀` and `Ξₙ` when `params` has them,
else 1. The GW luminosity distance is this times Hubble's electromagnetic one,

    Hubble.luminosity_distance(Hubble.cosmology(d.params), z) * distance_ratio(d, z)

which is in Mpc, and carries units when `H₀` does.
"""
function distance_ratio(d::RedshiftDistribution, z::Real)
    if haskey(d.params, :Ξ₀)
        return exp(_log_gw_em_ratio(z, d.params.Ξ₀, d.params.Ξₙ))
    end
    return one(float(z))
end
