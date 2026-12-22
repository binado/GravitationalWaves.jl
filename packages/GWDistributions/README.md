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

A plain `H₀` is in km/s/Mpc. `H₀` is the only field that also accepts a [DynamicQuantities.jl](https://github.com/JuliaPhysics/DynamicQuantities.jl) quantity with inverse-time dimensions:

```julia
using DynamicQuantities: @us_str
using GWDistributions
import Hubble

params = (; H₀ = 67.66us"km/s/Constants.Mpc", Ωₘ = 0.30966,
    γ = 2.7, κ = 3.0, z_peak = 2.0, local_merger_rate = 17.0)

d = madau_dickinson_redshift_distribution(; params)
total_merger_rate(d)  # plain number, mergers per second
```

Units are accepted on input only; all outputs are plain numbers. Other fields keep their documented units (`Gpc⁻³ yr⁻¹`, `Gyr`), and rate callbacks receive `params` untouched.

## Development

From the repository root:

```sh
just test-pkg GWDistributions
just fmt
just lint
```

## License

MIT; see [LICENSE](LICENSE).
