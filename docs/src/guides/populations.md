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

A plain `H₀` is in km/s/Mpc. `H₀` is the only field that also accepts a
`DynamicQuantities.jl` quantity with inverse-time dimensions. All outputs remain plain
numbers:

```@example populations
using DynamicQuantities: @us_str

params_u = (; H₀ = 67.66us"km/s/Constants.Mpc", Ωₘ = 0.30966,
    γ = 2.7, κ = 3.0, z_peak = 2.0, local_merger_rate = 17.0)
du = madau_dickinson_redshift_distribution(; params = params_u)
total_merger_rate(du)
```
