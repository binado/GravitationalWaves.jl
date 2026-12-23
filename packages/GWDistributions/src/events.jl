using Distributions

"""
    extrinsic(z::RedshiftDistribution) -> Population

[`Population`](@ref) of redshifts drawn from `z` and isotropic sky positions and orientations.
Angles are in radians. The entries are independent and in this order:

- `redshift`: the law `z`.
- `right_ascension`: uniform on `[0, 2π]`.
- `declination`: density `cos(δ) / 2` on `[-π/2, π/2]`, the law of `π/2 - θ` for `θ` drawn from
  [`UniformCosine`](@ref).
- `polarization_angle`: uniform on `[0, π]`.
- `coa_phase`: uniform on `[0, 2π]`.

Combine it with a population of intrinsic parameters with `merge`.

# Examples

```julia
z = madau_dickinson_redshift_distribution(;
    params = (H₀ = 67.66, Ωₘ = 0.30966, γ = 2.7, κ = 3.0, z_peak = 2.0),
)
intrinsic = Population(;
    source_frame_mass = OrderedUniformSourceMassPair(; low = 1.0, high = 2.5),
)
events = rand(merge(intrinsic, extrinsic(z)), 1024)
events.declination
```
"""
extrinsic(z::RedshiftDistribution) = Population(;
    redshift = z,
    right_ascension = Uniform(0, 2π),
    declination = Distributions.AffineDistribution(π / 2, -1.0, UniformCosine()),
    polarization_angle = Uniform(0, π),
    coa_phase = Uniform(0, 2π),
)
