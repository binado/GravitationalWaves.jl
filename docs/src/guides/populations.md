# Populations

`GWDistributions` provides Distributions.jl population building blocks matching
`astrogwb.distributions`, using `Hubble.jl` for background cosmology.

## Redshift and time-delay distributions

A single `params` NamedTuple supplies both Hubble keys (`H₀`, `Ωₘ`, optional `w0`, `wa`)
and rate parameters (`γ`, `κ`, `z_peak`, optional `local_merger_rate`, `xi_0`, `xi_n`):

```@example populations
using Distributions, GWDistributions
import Hubble

params = (H₀ = 67.66, Ωₘ = 0.30966, γ = 2.7, κ = 3.0, z_peak = 2.0, local_merger_rate = 17.0)
d = madau_dickinson_redshift_distribution(; params)

td = madau_dickinson_time_delayed_redshift_distribution(;
    params, time_delay_distribution = PowerLawDelay(-1.0, 0.02, 13.0),
)

(;
    logpdf_z05 = logpdf(d, 0.5),
    total_rate = total_merger_rate(d),
    delayed_z0 = merger_rate(td, 0.0),
    gw_dL = Hubble.luminosity_distance(Hubble.cosmology(params), 0.5) * distance_ratio(d, 0.5),
)
```

All distributions use fixed-order Gauss–Legendre quadrature so ForwardDiff duals propagate.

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

The model below is the delayed model above, with units:

```@example populations
using DynamicQuantities: @us_str

params_u = (; H₀ = 67.66us"km/s/Constants.Mpc", Ωₘ = 0.30966, γ = 2.7, κ = 3.0,
    z_peak = 2.0, local_merger_rate = 17.0e-9us"Constants.Mpc^-3 * yr^-1")
tdu = madau_dickinson_time_delayed_redshift_distribution(;
    params = params_u,
    time_delay_distribution = PowerLawDelay(-1.0, 20.0us"Myr", 13.0us"Gyr"),
)

(; plain = total_merger_rate(td), quantity = total_merger_rate(tdu))
```

Masses work the same way:

```@example populations
Msun = us"Constants.M_sun"
bns = OrderedGaussianMassPair(; mass_mean = 1.33, mass_sigma = 0.09)
bns_u = OrderedGaussianMassPair(; mass_mean = 1.33Msun, mass_sigma = 0.09Msun)

(; plain = logpdf(bns, (1.4, 1.3)), quantity = logpdf(bns_u, (1.4, 1.3)))
```

- Results and evaluation points are plain numbers. Evaluate redshift distributions at a redshift, and mass and delay distributions in the units above. `total_merger_rate` is in mergers per second and `merger_rate` in Gpc⁻³ yr⁻¹. A delay built from 20 Myr has `minimum` 0.02, and its density is per Gyr.
- Rate functions you supply receive `params` as given, including any quantities, and must return plain numbers in Gpc⁻³ yr⁻¹. Building a table from a rate that returns a quantity throws an `ArgumentError`.
- A rate, mass or delay already in the unit listed above keeps its exact value until the constructor applies its usual numeric promotion. Other units and expanded inputs (`u"..."`) can round in the last digit, which matters when two bounds are meant to be equal.
- One `Constants.M_sun` equals a plain mass of 1. DynamicQuantities and LAL use slightly different solar masses, so masses given in kg are offset by about 3.5e-10 (relative) from the LAL scale.
- Units do not distinguish source-frame from detector-frame masses. These masses are source-frame.
- Expanding a `Float32` rate can underflow to zero before this package sees it. Use symbolic units (`us"..."`) or `Float64`.
