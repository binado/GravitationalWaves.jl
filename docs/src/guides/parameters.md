# Parameters and Coordinates

`GWSourceParameters` provides lightweight conversions between gravitational-wave
source parameters following bilby's names and conventions (`mass_1 ≥ mass_2`,
`mass_ratio = mass_2 / mass_1 ≤ 1`).

## Key-driven conversions

`convert_parameters(nt, targets)` resolves the conversion route at compile time (pass
`targets` as a literal), never overwrites supplied keys, and throws
`InconsistentParametersError` when redundant inputs disagree:

```@example params
using GWSourceParameters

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
f = GWSourceParameters.masses_from_chirp
y, ladj = with_logabsdet_jacobian(f, x)
x_back = inverse(f)(y)
(; y, ladj, x_back)
```

`log p_y(y) = log p_x(x) - ladj`. `convert_parameters` retains inputs and adds derived
fields, so it intentionally has no Jacobian method.

## Samples to sources

`source_parameters` turns a sample into a `CBCParameters`, a checked compact binary. The
default `Bilby()` convention selects the source keys and ignores the rest, so a joint sample
with a sky position and arrival time can be passed as it is:

```@example params
θ = (; chirp_mass = 28.0, mass_ratio = 0.8, chi_1 = 0.2, luminosity_distance = 400.0,
    theta_jn = 0.3, phase = 0.0, ra = 1.2, dec = 0.4)
source_parameters(θ)
```

Waveform generators apply the same rule to every `NamedTuple`, so calling
`source_parameters` yourself is optional.

!!! warning "Misspelled optional keys are ignored"
    The default convention cannot tell a misspelled optional key from an unrelated one. A
    sample with `chi1 = 0.2` gives a binary without spin, because absent spins, tides and
    eccentricity default to zero. The strict constructor `CBCParameters(θ)` rejects every
    unknown key, so use it on source-only inputs to detect typos.

```@example params
typo = (; mass_1 = 36.0, mass_2 = 29.0, chi1 = 0.2, luminosity_distance = 400.0,
    theta_jn = 0.3, phase = 0.0)
source_parameters(typo).spins
```

```@example params
try
    CBCParameters(typo)
catch err
    showerror(stdout, err)
end
```

### Symbolic names

`convert_parameters(Bilby(), θ)` renames the keys of a sample written in the usual symbols, and `convert_parameters(Symbolic(), θ)` does the reverse. Other keys pass through:

```@example params
θ_symbols = (; ℳ = 28.0, q = 0.8, χ₁ = 0.2, d_L = 400.0, θ_JN = 0.3, ϕ_c = 0.0,
    α = 1.2, δ = 0.4, ψ = 0.7, t_c = 1126259462.25)
convert_parameters(Bilby(), θ_symbols)
```

`q` is `m₂ / m₁ ≤ 1`, as everywhere outside the surrogate kernels. The docstring of `Symbolic` lists all symbols. `source_parameters(Symbolic(), θ_symbols)` builds the source directly.

`source_parameters(Catalog(), event)` reads the columns of event catalogs, such as `source_frame_mass_1`, `redshift` and `spin_1z`; its docstring lists them.

Models need the whole sample converted, because detector projection takes `ra`, `dec`, `psi` and `geocent_time` from the sample itself. `convert_parameters(Bilby())` returns the conversion as a function, so `model ∘ convert_parameters(Bilby())` takes symbolic samples, and `fisher` of it labels its result with the symbols.

A symbolic spin, tide or eccentricity key passed without conversion throws, because those parameters default to zero and the key would otherwise be ignored.

### Custom conventions

To use other coordinates, define a method of `source_parameters` on a type you own. The type
can hold context such as a cosmology:

```@example params
struct LogDistance end

function GWSourceParameters.source_parameters(::LogDistance, θ::NamedTuple)
    return CBCParameters(;
        chirp_mass = θ.Mc, mass_ratio = θ.q,
        luminosity_distance = exp(θ.log_distance),
        theta_jn = acos(θ.cos_inclination), phase = θ.phase,
        chi_1 = θ.χ₁, chi_2 = θ.χ₂,
    )
end

sample = (; Mc = 28.0, q = 0.8, log_distance = 6.0, cos_inclination = 0.9, phase = 0.0,
    χ₁ = 0.2, χ₂ = 0.0, ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
source = source_parameters(LogDistance(), sample)
```

Every generator accepts `source`. The sample itself is unchanged and still supplies the sky
position for detector projection.

`GWInference` models take one sample for both the waveform and the projection. To sample in
your own coordinates, add the source in bilby's names and compose:

```@example params
add_source(θ) = merge(θ, NamedTuple(source_parameters(LogDistance(), θ)))
add_source(sample)
```

`model ∘ add_source` then works with `GaussianLikelihood` and `fisher`.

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

Every constructor throws an `ArgumentError` that names the field unless:

- all values are finite, and masses and distance are positive;
- `mass_1 ≥ mass_2`. A relative excess of `16 eps` is accepted, because rounding in
  equal-mass conversions can produce it. Neither mass is changed;
- the signed spins `chi_1`, `chi_2` are in `[-1, 1]` and the magnitudes `a_1`, `a_2` in
  `[0, 1]`. Describe an anti-aligned spin with a negative `chi` or a tilt of `π`, not with a
  negative magnitude;
- tides are nonnegative and `0 ≤ eccentricity < 1`.

Angles are not wrapped.

### Traced calls

Calls traced by Reactant skip these physical checks, because traced values are unknown while
compiling. Check concrete values on the host before compiling and calling: `CBCParameters(θ)`
checks the binary, and an ordinary `hphc(f, θ, g)` also checks what the model supports.
ForwardDiff duals carry concrete values and are checked.
