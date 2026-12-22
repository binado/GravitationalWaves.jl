# Parameters and Coordinates

`GWParameterConversion` provides dependency-free conversions between gravitational-wave
source parameters following bilby's names and conventions (`mass_1 ≥ mass_2`,
`mass_ratio = mass_2 / mass_1 ≤ 1`).

## Key-driven conversions

`convert_parameters(nt, targets)` resolves the conversion route at compile time (pass
`targets` as a literal), never overwrites supplied keys, and throws
`InconsistentParametersError` when redundant inputs disagree:

```@example params
using GWParameterConversion

convert_parameters((chirp_mass = 28.1, mass_ratio = 0.8, theta_jn = 0.4), (:mass_1, :mass_2))
```

Pass `check_consistency = false` to skip redundant comparisons when inputs are guaranteed
consistent.

## Inference coordinate changes

The four mass-coordinate transforms accept exact two-key `NamedTuple`s in either order,
are smooth at equal masses, and preserve ForwardDiff duals and `BigFloat` precision.
Loading `ChangesOfVariables` and `InverseFunctions` activates optional extensions without
adding runtime dependencies:

```@example params
using ChangesOfVariables: with_logabsdet_jacobian
using InverseFunctions: inverse

x = (; chirp_mass = 28.0, mass_ratio = 0.8)
f = GWParameterConversion.chirp_mass_and_mass_ratio_to_component_masses
y, ladj = with_logabsdet_jacobian(f, x)
x_back = inverse(f)(y)
(; y, ladj, x_back)
```

`log p_y(y) = log p_x(x) - ladj`. `convert_parameters` retains inputs and adds derived
fields, so it intentionally has no Jacobian method.

## Typed parameters

`CBCParameters` combines detector-frame masses, `luminosity_distance`, `theta_jn`, and
`phase` with three type-level physics components:

| Field | Types |
|---|---|
| `spins` | `AlignedSpins(chi_1, chi_2)`, `PrecessingSpins(a_1, a_2, tilt_1, tilt_2, phi_12, phi_jl)` |
| `tides` | `NoTides()`, `Tides(lambda_1, lambda_2)` (NSBH: `Tides(0, lambda_2)`) |
| `orbit` | `QuasiCircular()`, `Eccentric(eccentricity)` |

```@example params
p = CBCParameters(; chirp_mass = 28.0, mass_ratio = 0.8, luminosity_distance = 500.0,
    theta_jn = 0.4, phase = 1.3, chi_1 = 0.5, chi_2 = -0.3)
CBCParameters(p; tides = Tides(0.0, 400.0))
```

Narrowing constructors (`AlignedSpins(::PrecessingSpins)`, `NoTides(::Tides)`,
`QuasiCircular(::Eccentric)`) validate what they drop; `PrecessingSpins(::AlignedSpins)`
always widens.
