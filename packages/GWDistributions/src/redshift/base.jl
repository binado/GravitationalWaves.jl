import Hubble
using DynamicQuantities: @us_str, ustrip
using Hubble: cosmology, solve
using Distributions
using Random

"""
    AbstractSourceFrame

Source-frame merger-rate model. A subtype implements
[`source_frame_distribution`](@ref)`(sf, z)`, the rate density at one redshift.

[`RedshiftInterpolatedDistribution`](@ref) tabulates that density against a
caller-supplied volume element and does not keep the source-frame model.
"""
abstract type AbstractSourceFrame end

# Scalar in broadcast: `source_frame_distribution.(sf, z)` must not iterate fields.
Base.broadcastable(sf::AbstractSourceFrame) = Ref(sf)

"""
    RedshiftInterpolatedDistribution(sf, differential_comoving_volume, z_grid)

Detector-frame redshift density on `z_grid`,

    y(z) = (dV_c/dz) · ψ(z) / (1 + z),

wrapped in an [`InterpolatedDistribution`](@ref). `differential_comoving_volume` is the
all-sky element (the `4π` is already in the array) and is stored as given: this
constructor does not call `solve` or read a cosmology. When `sf` is a
[`MadauDickinsonSourceFrame`](@ref), `ψ` is already in events s⁻¹ Mpc⁻³, so
[`normalizer`](@ref) is the merger rate in events/sec.

[`RedshiftDistribution`](@ref) is the other constructor: it rebuilds the volume from a
cosmology `params` `NamedTuple`, and its normalizer is the raw Gpc⁻³ yr⁻¹ integral.
"""
struct RedshiftInterpolatedDistribution{D <: InterpolatedDistribution} <:
    ContinuousUnivariateDistribution
    dist::D
end

function RedshiftInterpolatedDistribution(
    sf::AbstractSourceFrame,
    differential_comoving_volume::AbstractVector{<:Real},
    z_grid::AbstractVector{<:Real},
)
    length(differential_comoving_volume) == length(z_grid) ||
        throw(DimensionMismatch(
            "differential_comoving_volume and z_grid must have the same length",
        ))
    y = differential_comoving_volume .*
        source_frame_distribution.(Ref(sf), z_grid) ./
        (1 .+ z_grid)
    return RedshiftInterpolatedDistribution(InterpolatedDistribution(z_grid, y))
end

normalizer(d::RedshiftInterpolatedDistribution) = normalizer(d.dist)
Base.minimum(d::RedshiftInterpolatedDistribution) = minimum(d.dist)
Base.maximum(d::RedshiftInterpolatedDistribution) = maximum(d.dist)
Base.eltype(d::RedshiftInterpolatedDistribution) = eltype(d.dist)
Distributions.insupport(d::RedshiftInterpolatedDistribution, v::Real) = insupport(d.dist, v)
Distributions.logpdf(d::RedshiftInterpolatedDistribution, v::Real) = logpdf(d.dist, v)
Distributions.cdf(d::RedshiftInterpolatedDistribution, v::Real) = cdf(d.dist, v)
Distributions.quantile(d::RedshiftInterpolatedDistribution, q::Real) = quantile(d.dist, q)
Random.rand(rng::AbstractRNG, d::RedshiftInterpolatedDistribution) = rand(rng, d.dist)

"""
    RedshiftDistribution(; params, source_frame_distribution, minimum_redshift = 0.0,
                         maximum_redshift = 10.0, n_grid = 1000)

Detector-frame redshift distribution induced by a source-frame merger-rate density
`ψ(z)`,

    p(z | θ) ∝ ψ(z) / (1 + z) · dV_c/dz,

tabulated on a linear grid and wrapped in an [`InterpolatedDistribution`](@ref), which owns
the normalization, `logpdf`, `cdf`, `quantile` and `rand`.

`params` is a `NamedTuple` holding the cosmology keys of Hubble (`H₀`, `Ωₘ`,
optionally `w0`, `wa`) plus whatever `source_frame_distribution(z, params)` reads; the
modified-propagation keys `xi_0` and `xi_n` are used by [`distance_ratio`](@ref) when
present. `H₀` is a plain number in km/s/Mpc or a DynamicQuantities quantity with
inverse-time dimensions. A quantity gives [`luminosity_distance`](@ref),
[`gw_luminosity_distance`](@ref) and [`differential_comoving_volume`](@ref) units; every
other result stays a plain number. The `source_frame_distribution` callback receives
`params` as given and must return a plain number.

Luminosity distance and all-sky `dV_c/dz` are the on-grid values of a
`CosmologySolution` from `solve` on this redshift grid. Between nodes they are
interpolated linearly, and outside the grid they are clamped. Note that
`minimum_redshift = 0` puts a zero-density node at the left edge, since `dV_c/dz`
vanishes at `z = 0`.
"""
struct RedshiftDistribution{
    R,
    P <: NamedTuple,
    D <: InterpolatedDistribution,
    V <: AbstractVector,
} <:
    ContinuousUnivariateDistribution
    merger_rate_fn::R
    params::P
    dist::D
    luminosity_distance_grid::V
    differential_comoving_volume_grid::V
end

function RedshiftDistribution(;
    params::NamedTuple,
    source_frame_distribution,
    minimum_redshift::Real = 0.0,
    maximum_redshift::Real = 10.0,
    n_grid::Integer = 1000,
)
    z = collect(range(minimum_redshift, maximum_redshift, n_grid))
    # Grid-only: off-grid queries below interpolate these tabulated values.
    sol = solve(ustrip(cosmology(params)); grid = z)
    dVc = 4π .* Hubble.comoving_volume_element(sol)
    rate = [source_frame_distribution(zi, params) for zi in z]
    y = @. rate / (1 + z) * dVc
    return RedshiftDistribution(
        source_frame_distribution,
        params,
        InterpolatedDistribution(z, y),
        Hubble.luminosity_distance(sol),
        dVc,
    )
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

Source-frame merger rate `ψ(z)` evaluated pointwise at the hyperparameters `d` was built
with (not interpolated from the grid). For a time-delayed distribution this is the delayed
rate.
"""
merger_rate(d::RedshiftDistribution, z::Real) = d.merger_rate_fn(z, d.params)

# The user-supplied shape: the rate itself, except for a time-delayed rate, where it is
# the formation rate.
_source_frame(f) = f

"""
    source_frame_distribution(d, z, params)

The supplied source-frame rate shape `ψ(z)` evaluated with `params` (the formation rate
for a time-delayed distribution).
"""
source_frame_distribution(d::RedshiftDistribution, z::Real, params) = _source_frame(
    d.merger_rate_fn,
)(z, params)

"""Redshift grid the table was built on (the interpolant abscissa)."""
redshift_grid(d::RedshiftDistribution) = d.dist.x

"""Number of grid nodes."""
n_grid(d::RedshiftDistribution) = length(d.dist.x)

"""
    total_merger_rate(d) -> Real

Total merger rate in mergers per second, `1e-9 ∫ ψ(z)/(1+z) dV_c/dz dz / yr`, with `ψ` in
Gpc⁻³ yr⁻¹.
"""
total_merger_rate(d::RedshiftDistribution) = 1.0e-9 * normalizer(d) / JULIAN_YEAR_SEC

"""
    luminosity_distance(d, z)

Luminosity distance in Mpc at `z`, clamped outside the grid. A quantity in symbolic Mpc when
`d.params.H₀` is a quantity, else a plain number.
"""
luminosity_distance(d::RedshiftDistribution, z::Real) = _attach_units(
    _interp(z, d.dist.x, d.luminosity_distance_grid),
    us"Constants.Mpc",
    d.params.H₀,
)

"""
    distance_ratio(d, z)

GW-to-EM luminosity-distance ratio `Ξ(z)`: from `xi_0` and `xi_n` when `params` has them,
else 1.
"""
function distance_ratio(d::RedshiftDistribution, z::Real)
    if haskey(d.params, :xi_0)
        return exp(_log_gw_em_ratio(z, d.params.xi_0, d.params.xi_n))
    end
    return one(float(z))
end

"""
    gw_luminosity_distance(d, z)

Gravitational-wave luminosity distance in Mpc: [`luminosity_distance`](@ref) times
[`distance_ratio`](@ref). Carries units when `luminosity_distance` does.
"""
gw_luminosity_distance(d::RedshiftDistribution, z::Real) = luminosity_distance(d, z) *
    distance_ratio(d, z)

"""
    differential_comoving_volume(d, z)

All-sky `dV_c/dz` in Mpc³ at `z`, clamped outside the grid. A quantity in symbolic Mpc³ when
`d.params.H₀` is a quantity, else a plain number.
"""
differential_comoving_volume(d::RedshiftDistribution, z::Real) = _attach_units(
    _interp(z, d.dist.x, d.differential_comoving_volume_grid),
    us"Constants.Mpc^3",
    d.params.H₀,
)
