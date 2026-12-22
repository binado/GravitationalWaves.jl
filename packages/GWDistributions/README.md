# GWDistributions.jl

[![CI](https://github.com/binado/GravitationalWaves.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/binado/GravitationalWaves.jl/actions/workflows/CI.yml)

Population-distribution building blocks for gravitational-wave source modeling, built on [Distributions.jl](https://github.com/JuliaStats/Distributions.jl) and [Hubble.jl](https://github.com/binado/Hubble.jl), matching the behavior of `astrogwb.distributions`.

- **Redshift**: `RedshiftDistribution`, `madau_dickinson_redshift_distribution`, `madau_dickinson_time_delayed_redshift_distribution`, `MadauDickinsonSourceFrame`, `RedshiftInterpolatedDistribution`, and `PowerLawDelay`.
- **Mass**: `DefaultBBHPrimaryMass`, `DefaultBBHMassPair` (with `planck_taper`), `OrderedUniformSourceMassPair`, and `OrderedGaussianMassPair`.
- **Spin, tidal & orientation**: `UniformAlignedSpin`, `AlignedSpinChiSimple`, `UniformTidal`, `UniformCosine`, `MaxOfTwoNormals`, `MaxOfTwoUniforms`, and `InterpolatedDistribution`.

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

A single `params` NamedTuple feeds both `Hubble.cosmology(params)` and the distribution factories:

```julia
using Distributions, GWDistributions
import Hubble

params = (H₀ = 67.66, Ωₘ = 0.30966, γ = 2.7, κ = 3.0, z_peak = 2.0, local_merger_rate = 17.0)

d = madau_dickinson_redshift_distribution(; params)
logpdf(d, 0.5)           # detector-frame density at z = 0.5
rand(d, 10)              # 10 redshift samples
total_merger_rate(d)     # mergers per second

# Modified GW propagation (reads xi_0, xi_n from params)
Hubble.luminosity_distance(Hubble.cosmology(params), 0.5) * distance_ratio(d, 0.5)

# Mergers delayed by p(τ) ∝ 1/τ on [0.02, 13] Gyr
td = madau_dickinson_time_delayed_redshift_distribution(;
    params, time_delay_distribution = PowerLawDelay(-1.0, 0.02, 13.0),
)
merger_rate(td, 0.0)     # == local_merger_rate
```

All distributions are differentiable with ForwardDiff via fixed-order Gauss–Legendre quadrature.

## Units

The fields below accept a plain number or a [DynamicQuantities.jl](https://github.com/JuliaPhysics/DynamicQuantities.jl) quantity in any unit with the same dimensions. Quantities are converted at construction, plain numbers and quantities can be mixed, and wrong dimensions throw a `DimensionError`.

| Fields | Unit of a plain number |
| --- | --- |
| `H₀` in `params` | km s⁻¹ Mpc⁻¹ |
| `local_merger_rate` in `params`, `R₀` of `MadauDickinsonSourceFrame` | Gpc⁻³ yr⁻¹ |
| `m_break`, `μ1`, `σ1`, `μ2`, `σ2`, `m1_low`, `δm1`, `m_high` of `DefaultBBHPrimaryMass` and `DefaultBBHMassPair` | solar mass |
| `m2_low`, `δm2` of `DefaultBBHMassPair` | solar mass |
| `mass_mean`, `mass_sigma` of `OrderedGaussianMassPair` | solar mass |
| `low`, `high` of `OrderedUniformSourceMassPair` | solar mass |
| `low`, `high` of `PowerLawDelay` | Gyr |

These two models are equivalent:

```julia
using DynamicQuantities: @us_str
using GWDistributions

params = (; H₀ = 67.66, Ωₘ = 0.30966, γ = 2.7, κ = 3.0,
    z_peak = 2.0, local_merger_rate = 17.0)
plain = madau_dickinson_time_delayed_redshift_distribution(;
    params, time_delay_distribution = PowerLawDelay(-1.0, 0.02, 13.0),
)

params_u = (; H₀ = 67.66us"km/s/Constants.Mpc", Ωₘ = 0.30966, γ = 2.7, κ = 3.0,
    z_peak = 2.0, local_merger_rate = 17.0e-9us"Constants.Mpc^-3 * yr^-1")
quantity = madau_dickinson_time_delayed_redshift_distribution(;
    params = params_u,
    time_delay_distribution = PowerLawDelay(-1.0, 20.0us"Myr", 13.0us"Gyr"),
)

total_merger_rate(quantity) ≈ total_merger_rate(plain)  # true; mergers per second

# Masses work the same way.
OrderedGaussianMassPair(; mass_mean = 1.33, mass_sigma = 0.09)
OrderedGaussianMassPair(;
    mass_mean = 1.33us"Constants.M_sun", mass_sigma = 0.09us"Constants.M_sun",
)
```

- Results and evaluation points are plain numbers. Evaluate redshift distributions at a redshift, and mass and delay distributions in the units above. `total_merger_rate` is in mergers per second and `merger_rate` in Gpc⁻³ yr⁻¹. A delay built from 20 Myr has `minimum` 0.02, and its density is per Gyr.
- Rate functions you supply receive `params` as given, including any quantities, and must return plain numbers in Gpc⁻³ yr⁻¹. Building a table from a rate that returns a quantity throws an `ArgumentError`.
- A rate, mass or delay already in the unit listed above keeps its exact value until the constructor applies its usual numeric promotion. Other units and expanded inputs (`u"..."`) can round in the last digit, which matters when two bounds are meant to be equal.
- One `Constants.M_sun` equals a plain mass of 1. DynamicQuantities and LAL use slightly different solar masses, so masses given in kg are offset by about 3.5e-10 (relative) from the LAL scale.
- Units do not distinguish source-frame from detector-frame masses. These masses are source-frame.
- Expanding a `Float32` rate can underflow to zero before this package sees it. Use symbolic units (`us"..."`) or `Float64`.

## Development

From the repository root:

```sh
just test-pkg GWDistributions
just fmt
just lint
```

## License

MIT; see [LICENSE](LICENSE).
