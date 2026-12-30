# Populations

`GWDistributions` provides Distributions.jl population building blocks matching
`astrogwb.distributions`, using `Hubble.jl` for background cosmology.

## Redshift and time-delay distributions

A rate holds its own parameters, and the cosmology is a `Hubble.jl` object:

```@example populations
using Distributions, GWDistributions
import Hubble

c = Hubble.FlatLCDM(67.66, 0.30966)
rate = MadauDickinson(; γ = 2.7, κ = 3.0, zₚ = 2.0, R₀ = 17.0)
d = RedshiftDistribution(rate, c)

delayed = DelayConvolvedRate(rate, PowerLawDelay(-1.0, 0.02, 13.0), c)
td = RedshiftDistribution(delayed, c)

(;
    logpdf_z05 = logpdf(d, 0.5),
    total_rate = observer_merger_rate(d),
    delayed_z0 = rate_density(td, 0.0),
    dL = Hubble.luminosity_distance(d.cosmology, 0.5),
)
```

`DelayConvolvedRate` treats its first argument as a formation rate and integrates over
the delay distribution using fixed-order Gauss–Legendre quadrature. It rescales
the result so that `R₀` remains the merger rate density at redshift zero. Its cosmology sets
the lookback times, so pass the same one to `RedshiftDistribution`.

To supply a custom rate, subtype `AbstractRateDensity`, store its parameters as fields and
implement `GWDistributions.rate_density(rate, z::Real)` in Gpc⁻³ yr⁻¹.
You can pass the rate directly to `RedshiftDistribution` or wrap it in `DelayConvolvedRate`.

Broadcast `rate_density.(rate, z)` to evaluate a rate on a grid. `rate_density(d, z)` gives the
source-frame rate of a `RedshiftDistribution`, and
`differential_merger_rate(d, z)` and `observer_merger_rate(d)` give the observed rate.

## Population

Pass joint laws as positional arguments and independent univariate laws as keywords.
Joint columns come first, followed by the keyword columns in declaration order.
This order also determines which random draws and quasi-Monte Carlo coordinates each law receives.
Use `Named{(:x, :y)}(law)` to assign column names to a multivariate distribution.

```@example populations
using Random

rng = Xoshiro(42)
pop = Population(OrderedUniformSourceMassPair(; low = 1.0, high = 2.5);
    inclination = UniformCosine(),
)

(; columns = keys(pop), coordinates = length(pop))
```

The mass pair draws a named tuple with the larger mass first. Both `keys(pop)` and
`colnames(pop)` list all scalar columns. Looking up `pop[:source_frame_mass_1]` or
`pop[:source_frame_mass_2]` returns the same joint law. To score a marginal density,
use the corresponding marginal distribution.

Select a subpopulation with a tuple of column names. Include all coordinates of each selected joint law. Use `merge` to combine populations with disjoint columns.

```@example populations
masses = pop[(:source_frame_mass_1, :source_frame_mass_2)]
angles = pop[(:inclination,)]

(; law = pop[:inclination], merged = colnames(merge(masses, angles)))
```

### Drawing events

`rand(rng, pop)` draws one event as a flat named tuple:

```@example populations
row = rand(rng, pop)
```

`rand(rng, pop, n)` draws `n` independent events as a `StructVector` from [StructArrays.jl](https://github.com/JuliaArrays/StructArrays.jl). It is a vector of events that stores each field as a column. Both forms use the default generator when `rng` is omitted.

```@example populations
using StructArrays

events = rand(rng, pop, 1024)

(; count = length(events), fields = propertynames(events), first_event = events[1])
```

`length(events)` is the number of events, not of columns. Read one column as a property, or get all of them as a named tuple of vectors, for code that works on columns, with `StructArrays.components`:

```@example populations
columns = StructArrays.components(events)

(; one = events.source_frame_mass_1 === columns.source_frame_mass_1, all = keys(columns))
```

### Scoring events

`logpdf` gives one log density per event, summed over the entries. A joint entry is scored with its joint density. Columns that the population does not have are ignored, so a selection scores part of each event:

```@example populations
total = logpdf(pop, events)
mass_only = logpdf(masses, events)

(; count = length(total), splits = total ≈ mass_only .+ logpdf(angles, events))
```

A named tuple of vectors and a single event are also accepted. The single event gives a number:

```@example populations
(; from_columns = logpdf(pop, columns) == total, from_row = logpdf(pop, events[1]))
```

A missing column throws an `ArgumentError`.

### Sky position, orientation and redshift

`extrinsic(z)` is the population of a redshift distribution `z` with isotropic sky positions and orientations, in radians. Merge it with the intrinsic parameters. It has no inclination, so that entry comes from the other population:

```@example populations
full = merge(pop, extrinsic(d))
catalogue = rand(rng, full, 1024)

(; columns = colnames(full), finite = all(isfinite, logpdf(full, catalogue)))
```

Distances are not included. Compute them from `catalogue.redshift` with Hubble, as in the first example. For modified gravitational-wave propagation, multiply them by your own ratio.

### Quasi-Monte Carlo draws

Import [QuasiMonteCarlo.jl](https://github.com/SciML/QuasiMonteCarlo.jl) to draw low-discrepancy events. The result has the same type and columns as `rand(pop, n)`:

```@example populations
import QuasiMonteCarlo

net = QuasiMonteCarlo.sample(1024, full, QuasiMonteCarlo.SobolSample())

(; same_type = typeof(net) == typeof(catalogue), finite = all(isfinite, logpdf(full, net)))
```

The number of events must be positive, and a power of two for `SobolSample`. The points of a net are not independent. Scramble the net with a seeded generator for reproducible randomized draws:

```@example populations
scramble = QuasiMonteCarlo.OwenScramble(; base = 2, rng = Xoshiro(1))
scrambled = QuasiMonteCarlo.sample(1024, full, QuasiMonteCarlo.SobolSample(; R = scramble))

(; iid = mean(catalogue.source_frame_mass_1), qmc = mean(scrambled.source_frame_mass_1), exact = 2.0)
```

### Custom joint laws

Univariate laws that implement `quantile`, products of those laws, multivariate normals and lognormals, and both ordered mass pairs support quasi-Monte Carlo draws. A custom joint law needs a `GWDistributions.unit_transform` method, which maps points of the unit hypercube to samples. Its input has one row per dimension and one column per event, and its output must have the same size.

This law is uniform on a disk. The `Named` wrapper assigns its two coordinates to `spin_x` and `spin_y` and delegates the transform to the underlying law.

```@example populations
struct UniformDisk <: ContinuousMultivariateDistribution
    radius::Float64
end

Base.length(::UniformDisk) = 2
Distributions.insupport(d::UniformDisk, x::AbstractVector) = hypot(x...) <= d.radius
Distributions._logpdf(d::UniformDisk, x::AbstractVector) =
    insupport(d, x) ? -log(π * d.radius^2) : -Inf

function GWDistributions.unit_transform(d::UniformDisk, U::AbstractMatrix{<:Real})
    r = d.radius .* sqrt.(U[1, :])
    ϕ = 2π .* U[2, :]
    return stack((r .* cos.(ϕ), r .* sin.(ϕ)); dims = 1)
end

# `rand` needs its own method. This one reuses the transform.
Distributions._rand!(rng::AbstractRNG, d::UniformDisk, x::AbstractVector{<:Real}) =
    copyto!(x, unit_transform(d, rand(rng, 2, 1)))

disk = Population(Named{(:spin_x, :spin_y)}(UniformDisk(0.9)))
disk_net = QuasiMonteCarlo.sample(256, disk, QuasiMonteCarlo.SobolSample())

(; columns = colnames(disk), iid = rand(rng, disk), finite = all(isfinite, logpdf(disk, disk_net)))
```

A joint law without a `unit_transform` method still works with `rand` and `logpdf`. Quasi-Monte Carlo draws from it throw a `MethodError`.

A law can also name its own columns, as the mass pairs do. Subtype `Distribution{Distributions.NamedTupleVariate{(:x, :y)}, Continuous}` and define `length(law)`, `rand(rng, law)`, which returns a `NamedTuple` with those fields, and `logpdf(law, x::NamedTuple)`. `Population` then takes the law without `Named`.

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

The model below is the delayed model above, with units:

```@example populations
using DynamicQuantities: @us_str

c_u = Hubble.FlatLCDM(67.66us"km/s/Constants.Mpc", 0.30966)
rate_u = MadauDickinson(; γ = 2.7, κ = 3.0, zₚ = 2.0, R₀ = 17.0e-9us"Constants.Mpc^-3 * yr^-1")
delay_u = PowerLawDelay(-1.0, 20.0us"Myr", 13.0us"Gyr")
tdu = RedshiftDistribution(DelayConvolvedRate(rate_u, delay_u, c_u), c_u)

(; plain = observer_merger_rate(td), quantity = observer_merger_rate(tdu))
```

Masses work the same way:

```@example populations
Msun = us"Constants.M_sun"
bns = OrderedGaussianMassPair(; μ = 1.33, σ = 0.09)
bns_u = OrderedGaussianMassPair(; μ = 1.33Msun, σ = 0.09Msun)

(; plain = logpdf(bns, (1.4, 1.3)), quantity = logpdf(bns_u, (1.4, 1.3)))
```

- Results and evaluation points are plain numbers. Evaluate redshift distributions at a redshift, and mass and delay distributions in the units above. `observer_merger_rate` is in mergers per second and `rate_density` in Gpc⁻³ yr⁻¹. A delay built from 20 Myr has `minimum` 0.02, and its density is per Gyr.
- Rates you supply must return plain numbers in Gpc⁻³ yr⁻¹. Building a table or a delayed rate from a rate that returns a quantity throws an `ArgumentError`.
- A rate, mass or delay already in the unit listed above keeps its exact value until the constructor applies its usual numeric promotion. Other units and expanded inputs (`u"..."`) can round in the last digit, which matters when two bounds are meant to be equal.
- One `Constants.M_sun` equals a plain mass of 1. DynamicQuantities and LAL use slightly different solar masses, so masses given in kg are offset by about 3.5e-10 (relative) from the LAL scale.
- Units do not distinguish source-frame from detector-frame masses. These masses are source-frame.
- Expanding a `Float32` rate can underflow to zero before this package sees it. Use symbolic units (`us"..."`) or `Float64`.
