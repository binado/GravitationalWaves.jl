# GWDistributions.jl

[![CI](https://github.com/binado/GravitationalWaves.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/binado/GravitationalWaves.jl/actions/workflows/CI.yml)

Population-distribution building blocks for gravitational-wave source modeling, ported from the
Python/NumPyro `astrogwb.distributions` and built on [Distributions.jl](https://github.com/JuliaStats/Distributions.jl):

- `RedshiftDistribution`: detector-frame redshift density `ψ(z)/(1+z) · dV_c/dz` for any source-frame
  rate `ψ`, with `madau_dickinson_redshift_distribution` and
  `madau_dickinson_time_delayed_redshift_distribution` (mergers delayed from a formation rate by a
  delay-time distribution) as ready-made factories. Its normalizer is the raw Gpc⁻³ yr⁻¹ integral;
  `total_merger_rate` converts that to events/sec. The default grid stays 1000 nodes on `[0, 10]`;
- `MadauDickinsonSourceFrame` (`zpeak`, `R₀`) and `RedshiftInterpolatedDistribution`: the same
  detector-frame density built from a caller-supplied all-sky `dV_c/dz`. The source-frame method is
  already events s⁻¹ Mpc⁻³, so the table's normalizer is events/sec;
- `InterpolatedDistribution`: tabulated density with trapezoid normalizer, `cdf` and `quantile`;
- `MaxOfTwoNormals`, `MaxOfTwoUniforms`, `OrderedUniformSourceMassPair`, `OrderedGaussianMassPair`,
  `PowerLawDelay` (smooth through `α = -1`) and `UniformCosine`, each with closed-form `cdf`/`quantile`
  where the law has one;
- `UniformAlignedSpin` (`Uniform(-a_max, a_max)`, COBA default `0.05`) and `UniformTidal`
  (`Uniform(0, lambda_max)`, COBA default `2000`). `AlignedSpinChiSimple` is a different law;
- the default BBH mass law (`DefaultBBHPrimaryMass` / `DefaultBBHMassPair` with `planck_taper`).

Cosmology comes from [Hubble.jl](https://github.com/binado/Hubble.jl).
`params` is a `NamedTuple` holding its keys (`H₀`, `Ωₘ`, optionally `w0`, `wa`) next to the rate
parameters (`γ`, `κ`, `z_peak`, optional `local_merger_rate`) and the optional modified-propagation
keys `xi_0`, `xi_n`, so a single tuple feeds both `cosmology(params)` and the distribution.
`RedshiftDistribution` tabulates luminosity distance and all-sky `dV_c/dz` from a
`CosmologySolution` (`solve` on the redshift grid).

## Installation

```julia
using Pkg
Pkg.add([
    PackageSpec(name = "Distributions"),
    PackageSpec(url = "https://github.com/binado/Hubble.jl"),
    PackageSpec(url = "https://github.com/binado/GravitationalWaves.jl", subdir = "packages/GWDistributions"),
])
```

## Example

```julia
using Distributions
using GWDistributions

params = (H₀ = 67.66, Ωₘ = 0.30966, γ = 2.7, κ = 3.0, z_peak = 2.0, local_merger_rate = 17.0)  # R₀ in Gpc⁻³ yr⁻¹

d = madau_dickinson_redshift_distribution(; params)
logpdf(d, 0.5)           # detector-frame density at z = 0.5
rand(d, 10)              # 10 redshift samples
total_merger_rate(d)     # mergers per second
luminosity_distance(d, 0.5)

# Mergers delayed from the same formation rate by p(τ) ∝ 1/τ on [0.02, 13] Gyr
td = madau_dickinson_time_delayed_redshift_distribution(;
    params, time_delay_distribution = PowerLawDelay(-1.0, 0.02, 13.0),
)
merger_rate(td, 0.0)     # == local_merger_rate
```

Everything is differentiable with ForwardDiff: quadratures have a fixed order, and Hubble's
`redshift_at_lookback_time` supports dual numbers.

### Units

A plain `H₀` is in km/s/Mpc. `H₀` can also be a
[DynamicQuantities.jl](https://github.com/JuliaPhysics/DynamicQuantities.jl) quantity with
inverse-time dimensions, which then gives the distances and the volume units. Add
DynamicQuantities to your environment to write one:

```julia
using DynamicQuantities: @us_str
using GWDistributions
using Distributions: logpdf
import Hubble

params = (; H₀ = 67.66us"km/s/Constants.Mpc", Ωₘ = 0.30966,
    γ = 2.7, κ = 3.0, z_peak = 2.0, local_merger_rate = 17.0)

d = madau_dickinson_redshift_distribution(; params)
luminosity_distance(d, 0.5)           # symbolic Mpc
gw_luminosity_distance(d, 0.5)        # symbolic Mpc
differential_comoving_volume(d, 0.5)  # symbolic Mpc³, all sky
logpdf(d, 0.5)                        # plain number
total_merger_rate(d)                  # plain number, mergers per second

# Quadrature over nodes, weights and rates in Gpc⁻³ yr⁻¹, without a distribution
total_merger_rate([0.5], [1.0], [17.0], Hubble.cosmology(params))  # plain number, mergers per second
```

- Only those three functions return quantities. Densities, samples, distance ratios, rates,
  normalizers and the stored grids stay plain numbers.
- `H₀` is the only field that accepts a quantity. The others stay plain numbers in their
  documented units, such as `local_merger_rate` in Gpc⁻³ yr⁻¹ and delays in Gyr, whether or not
  `H₀` has units. Quantities in other fields are unsupported and are not checked for.
- An `H₀` with the wrong dimensions throws a `DynamicQuantities.DimensionError`.
- Rate functions receive `params` as given, including the quantity `H₀`, and must return plain
  numbers.

Write `import Hubble`, not `using Hubble`, next to `using GWDistributions`. Both packages export
`luminosity_distance`, so with two `using` statements the unqualified name is ambiguous.

## Development

Run these commands from `packages/GWDistributions` in the monorepo:

```
just fmt             # format with Fatou
just lint            # lint with Fatou
just test            # Pkg.test() on Julia 1.12
```

## License

MIT; see [LICENSE](LICENSE).
