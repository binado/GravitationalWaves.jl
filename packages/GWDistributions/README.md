# GWDistributions.jl

[![CI](https://github.com/binado/GravitationalWaves.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/binado/GravitationalWaves.jl/actions/workflows/CI.yml)

Population-distribution building blocks for gravitational-wave source modeling, built on [Distributions.jl](https://github.com/JuliaStats/Distributions.jl) and [Hubble.jl](https://github.com/binado/Hubble.jl), matching the behavior of `astrogwb.distributions`.

- **Redshift**: `RedshiftDistribution`, `MadauDickinson`, `DelayConvolvedRate`, and `PowerLawDelay`.
- **Mass**: `DefaultBBHPrimaryMass`, `DefaultBBHMassPair` (with `planck_taper`), `OrderedUniformSourceMassPair`, and `OrderedGaussianMassPair`.
- **Spin, tidal & orientation**: `UniformAlignedSpin`, `AlignedSpinChiSimple`, `UniformTidal`, `UniformCosine`, `MaxOfTwoNormals`, `MaxOfTwoUniforms`, and `InterpolatedDistribution`.
- **Populations**: `Population`, `Named`, `colnames`, `extrinsic`, and `unit_transform`.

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

Rates hold their own parameters, and the cosmology is a [Hubble.jl](https://github.com/binado/Hubble.jl) object.

```julia
using Distributions, GWDistributions
import Hubble

c = Hubble.FlatLCDM(67.66, 0.30966)
rate = MadauDickinson(; γ = 2.7, κ = 3.0, zₚ = 2.0, R₀ = 17.0)
rate_density(rate, 1.0)     # source-frame rate at z = 1 in Gpc⁻³ yr⁻¹

d = RedshiftDistribution(rate, c)
logpdf(d, 0.5)              # detector-frame log density at z = 0.5
rand(d, 10)                 # 10 redshift samples
observer_merger_rate(d)     # mergers per second

# Luminosity distance in Mpc
Hubble.luminosity_distance(d.cosmology, 0.5)

# Mergers delayed by p(τ) ∝ 1/τ on [0.02, 13] Gyr. The lookback times need the cosmology.
delayed = DelayConvolvedRate(rate, PowerLawDelay(-1.0, 0.02, 13.0), c)
rate_density(delayed, 0.0)          # local merger rate R₀
td = RedshiftDistribution(delayed, c)
differential_merger_rate(td, 1.0)   # observed mergers per second per unit redshift
```

Pass the same cosmology to `DelayConvolvedRate` and `RedshiftDistribution`. For inference, write one function from your parameters to the rate and cosmology:

```julia
function redshifts(Λ)
    c = Hubble.FlatLCDM(100 * Λ.h, Λ.Ωₘ)
    formation = MadauDickinson(; Λ.γ, Λ.κ, Λ.zₚ, Λ.R₀)
    return RedshiftDistribution(DelayConvolvedRate(formation, PowerLawDelay(Λ.α, 0.02, 13.0), c), c)
end
redshifts((; h = 0.6766, Ωₘ = 0.30966, γ = 2.7, κ = 3.0, zₚ = 2.0, R₀ = 17.0, α = -1.0))
```

`DelayConvolvedRate` accepts `n_delay_nodes` and `maximum_formation_redshift`. Set the merger grid with `minimum_redshift`, `maximum_redshift` and `n_grid` on `RedshiftDistribution`.

`DelayConvolvedRate` uses fixed-order Gauss–Legendre quadrature so ForwardDiff can differentiate through the delay integral.

### Rates on your own grid

To integrate on your own redshift nodes without building a distribution, broadcast the rate over the grid and reuse one cosmology solution. The weights are for `dz`.

```julia
z = range(0.1, 2.0; length = 200)
weights = fill(step(z), length(z))  # trapezoid rule
weights[[1, end]] ./= 2

sol = Hubble.solve(c; grid = z)
observer_merger_rate(sol, weights, rate_density.(delayed, z))  # mergers per second
```

### Custom source-frame rates

Subtype `AbstractRateDensity` and implement `rate_density(rate, z::Real)`, which returns a plain number in Gpc⁻³ yr⁻¹.

```julia
struct PowerLawRate{T <: Real} <: AbstractRateDensity
    R₀::T
    γ::T
end
GWDistributions.rate_density(r::PowerLawRate, z::Real) = r.R₀ * (1 + z)^r.γ

custom = PowerLawRate(17.0, 2.7)
RedshiftDistribution(custom, c)
RedshiftDistribution(DelayConvolvedRate(custom, PowerLawDelay(-1, 0.02, 13), c), c)
```

## Populations

Pass joint laws as positional arguments and independent univariate laws as keywords.
Joint columns come first, followed by the keyword columns in declaration order.
This order also determines which random draws and quasi-Monte Carlo coordinates each law receives.
Use `Named{(:x, :y)}(law)` to assign column names to a multivariate distribution.

```julia
using GWDistributions, Distributions, Random, StructArrays

rng = Xoshiro(42)
pop = Population(OrderedUniformSourceMassPair(; low = 1.0, high = 2.5);
    inclination = UniformCosine(),
)
keys(pop)                         # (:source_frame_mass_1, :source_frame_mass_2, :inclination)
colnames(pop)                     # (:source_frame_mass_1, :source_frame_mass_2, :inclination)
length(pop)                       # 3 scalar coordinates
pop[:source_frame_mass_1]         # the full joint law for either mass column
masses = pop[(:source_frame_mass_1, :source_frame_mass_2)]
merge(masses, pop[(:inclination,)])

row = rand(rng, pop)              # flat NamedTuple
events = rand(rng, pop, 1024)     # StructVector of flat NamedTuples
length(events)                    # 1024 events
propertynames(events)             # the fields, equal to colnames(pop)
events[1]                         # one row
events.source_frame_mass_1        # first component column
StructArrays.components(events)   # all columns, as a NamedTuple of vectors

logpdf(masses, events)            # 1024 joint mass log densities
logpdf(pop, row)                  # one event gives a number
```

`logpdf` accepts a `StructVector`, a named tuple of vectors or one event. It ignores fields that the population does not have, and throws an `ArgumentError` for missing ones.

`extrinsic(z)` adds isotropic sky positions and orientations, in radians, to a redshift distribution. Merge it with the intrinsic parameters:

```julia
z = RedshiftDistribution(
    MadauDickinson(; γ = 2.7, κ = 3.0, zₚ = 2.0),
    Hubble.FlatLCDM(67.66, 0.30966),
)
full = merge(pop, extrinsic(z))   # adds redshift, right_ascension, declination,
                                  # polarization_angle and coa_phase
rand(rng, full, 1024)
```

### Quasi-Monte Carlo draws

Install and import [QuasiMonteCarlo.jl](https://github.com/SciML/QuasiMonteCarlo.jl) to call its `sample` function on a population. The result has the same type and fields as `rand(pop, n)`:

```julia
import QuasiMonteCarlo
net = QuasiMonteCarlo.sample(1024, full, QuasiMonteCarlo.SobolSample())
```

The count must be positive, and a power of two for `SobolSample`. Built-in transforms cover univariate laws that implement `quantile`, products of those laws, multivariate normals and lognormals, and both ordered mass pairs. For another joint law, add a method that maps points of the unit hypercube, one per column, to a matrix of samples of the same size:

```julia
function GWDistributions.unit_transform(law::MyLaw, U::AbstractMatrix{<:Real})
    # U is length(law) × n
end
```

The [populations guide](../../docs/src/guides/populations.md) has a complete custom law.

## Units

The fields below accept a plain number or a [DynamicQuantities.jl](https://github.com/JuliaPhysics/DynamicQuantities.jl) quantity in any unit with the same dimensions. Quantities are converted at construction, plain numbers and quantities can be mixed, and wrong dimensions throw a `DimensionError`.

| Fields | Unit of a plain number |
| --- | --- |
| `H₀` of the cosmology | km s⁻¹ Mpc⁻¹ |
| `R₀` of `MadauDickinson` | Gpc⁻³ yr⁻¹ |
| `m_break`, `μ₁`, `σ₁`, `μ₂`, `σ₂`, `m₁_low`, `δm₁`, `m_high` of `DefaultBBHPrimaryMass` and `DefaultBBHMassPair` | solar mass |
| `m₂_low`, `δm₂` of `DefaultBBHMassPair` | solar mass |
| `μ`, `σ` of `OrderedGaussianMassPair` | solar mass |
| `low`, `high` of `OrderedUniformSourceMassPair` | solar mass |
| `low`, `high` of `PowerLawDelay` | Gyr |

These two models are equivalent:

```julia
using DynamicQuantities: @us_str
using GWDistributions

import Hubble

c = Hubble.FlatLCDM(67.66, 0.30966)
rate = MadauDickinson(; γ = 2.7, κ = 3.0, zₚ = 2.0, R₀ = 17.0)
plain = RedshiftDistribution(DelayConvolvedRate(rate, PowerLawDelay(-1.0, 0.02, 13.0), c), c)

c_u = Hubble.FlatLCDM(67.66us"km/s/Constants.Mpc", 0.30966)
rate_u = MadauDickinson(; γ = 2.7, κ = 3.0, zₚ = 2.0, R₀ = 17.0e-9us"Constants.Mpc^-3 * yr^-1")
delay_u = PowerLawDelay(-1.0, 20.0us"Myr", 13.0us"Gyr")
quantity = RedshiftDistribution(DelayConvolvedRate(rate_u, delay_u, c_u), c_u)

observer_merger_rate(quantity) ≈ observer_merger_rate(plain)  # true; mergers per second

# Masses work the same way.
OrderedGaussianMassPair(; μ = 1.33, σ = 0.09)
OrderedGaussianMassPair(;
    μ = 1.33us"Constants.M_sun", σ = 0.09us"Constants.M_sun",
)
```

- Results and evaluation points are plain numbers. Evaluate redshift distributions at a redshift, and mass and delay distributions in the units above. `observer_merger_rate` is in mergers per second and `rate_density` in Gpc⁻³ yr⁻¹. A delay built from 20 Myr has `minimum` 0.02, and its density is per Gyr.
- Custom rates must return plain numbers. Building a table or a delayed rate from a rate that returns a quantity throws an `ArgumentError`.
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
