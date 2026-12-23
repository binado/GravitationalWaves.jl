# GWSourceParameters.jl

Dependency-free conversions between gravitational-wave source parameters following [bilby](https://bilby-dev.github.io/bilby/)'s names and conventions (`mass_1 ≥ mass_2`, `mass_ratio = mass_2 / mass_1 ≤ 1`). Arguments accept generic real-valued `Number` types for ForwardDiff and other AD tools.

## Usage

```julia
using GWSourceParameters

# Key-driven: derives requested targets at compile time without overwriting inputs
convert_parameters((chirp_mass = 28.1, mass_ratio = 0.8, theta_jn = 0.4), (:mass_1, :mass_2))

mc = chirp_mass(36.0, 29.0)
q = mass_ratio(36.0, 29.0)
m1, m2 = GWSourceParameters.chirp_mass_and_mass_ratio_to_component_masses(mc, q)
```

`convert_parameters(nt, targets)` covers all mass parameters (plus `_source` variants given `redshift`), `spin_1z`, `spin_2z`, `chi_eff`, and `chi_p`, and throws `InconsistentParametersError` when redundant inputs disagree. Pass `check_consistency = false` to skip redundant checks when inputs are guaranteed consistent.

Also provided: `effective_spin`, `effective_precessing_spin`, and `spins_to_lal_frame` (a pure-Julia equivalent of `XLALSimInspiralTransformPrecessingNewInitialConditions`).

## Inference coordinate changes

The specialized mass-coordinate conversions are public (qualified or explicitly imported) and support exact two-key `NamedTuple`s in either order, including equal masses:

```julia
x = (; chirp_mass = 28.0, mass_ratio = 0.8)
f = GWSourceParameters.chirp_mass_and_mass_ratio_to_component_masses
masses = f(x)                                                        # (; mass_1, mass_2)
GWSourceParameters.component_masses_to_chirp_mass_and_mass_ratio(masses)

total = GWSourceParameters.component_masses_to_total_mass_and_mass_ratio(masses)
GWSourceParameters.total_mass_and_mass_ratio_to_component_masses(total)
```

Load `ChangesOfVariables` and/or `InverseFunctions` to enable analytic log-determinant Jacobians and inverses (no extra runtime dependencies):

```julia
using ChangesOfVariables: with_logabsdet_jacobian
using InverseFunctions: inverse

y, ladj = with_logabsdet_jacobian(f, x)      # log p_y(y) = log p_x(x) - ladj
inverse(f)(y)                                # recovers x
```

`convert_parameters` retains inputs and adds derived fields, so it has no Jacobian method.

## Samples to sources

`source_parameters` turns a sample into a checked `CBCParameters`. The default `Bilby()` convention selects the source keys and ignores the rest, so a joint sample can be passed as is:

```julia
θ = (; chirp_mass = 28.0, mass_ratio = 0.8, chi_1 = 0.2, luminosity_distance = 400.0,
    theta_jn = 0.3, phase = 0.0, ra = 1.2, dec = 0.4)
source = source_parameters(θ)
```

Misspelled optional keys are ignored too. Use the strict `CBCParameters(θ)` on source-only inputs to detect them.

`convert_parameters(Bilby(), θ)` renames the keys of a sample written in the usual symbols, and `convert_parameters(Symbolic(), θ)` does the reverse. Other keys pass through:

```julia
θ_symbols = (; ℳ = 28.0, q = 0.8, χ₁ = 0.2, d_L = 400.0, θ_JN = 0.3, ϕ_c = 0.0,
    α = 1.2, δ = 0.4, ψ = 0.7, t_c = 1126259462.25)
convert_parameters(Bilby(), θ_symbols)
```

`q` is `m₂ / m₁ ≤ 1`, as everywhere outside the surrogate kernels. The docstring of `Symbolic` lists all symbols. `source_parameters(Symbolic(), θ_symbols)` builds the source directly.

Models need the whole sample converted, because detector projection takes `ra`, `dec`, `psi` and `geocent_time` from the sample itself. `convert_parameters(Bilby())` returns the conversion as a function, so `model ∘ convert_parameters(Bilby())` takes symbolic samples, and `fisher` of it labels its result with the symbols.

A symbolic spin, tide or eccentricity key passed without conversion throws, because those parameters default to zero and the key would otherwise be ignored.

To use other coordinates, define a method on a type you own:

```julia
struct LogDistance end

function GWSourceParameters.source_parameters(::LogDistance, θ::NamedTuple)
    return CBCParameters(;
        chirp_mass = θ.Mc, mass_ratio = θ.q,
        luminosity_distance = exp(θ.log_distance),
        theta_jn = acos(θ.cos_inclination), phase = θ.phase,
        chi_1 = θ.χ₁, chi_2 = θ.χ₂,
    )
end
```

## Typed parameters

`CBCParameters` combines detector-frame masses, `luminosity_distance`, `theta_jn`, and `phase` with three type-level physics components:

| Field | Types |
|---|---|
| `spins` | `AlignedSpins(chi_1, chi_2)`, `PrecessingSpins(a_1, a_2, tilt_1, tilt_2, phi_12, phi_jl)` |
| `tides` | `NoTides()`, `Tides(lambda_1, lambda_2)` (NSBH: `Tides(0, lambda_2)`) |
| `orbit` | `QuasiCircular()`, `Eccentric(eccentricity)` |

```julia
p = CBCParameters(; chirp_mass = 28.0, mass_ratio = 0.8, luminosity_distance = 500.0,
    theta_jn = 0.4, phase = 1.3, chi_1 = 0.5, chi_2 = -0.3)
# CBCParameters{Float64, AlignedSpins{Float64}, NoTides, QuasiCircular}

CBCParameters(36.0, 29.0, 500.0, 0.4, 1.3, AlignedSpins(0.5, -0.3))
CBCParameters(p; tides = Tides(0.0, 400.0))
NamedTuple(p)
```

Narrowing constructors (`AlignedSpins(::PrecessingSpins)`, `NoTides(::Tides)`, `QuasiCircular(::Eccentric)`) validate what they drop; `PrecessingSpins(::AlignedSpins)` always widens.

Every constructor throws an `ArgumentError` naming the field unless values are finite, `mass_1 ≥ mass_2 > 0`, the distance is positive, `chi_1` and `chi_2` are in `[-1, 1]`, `a_1` and `a_2` in `[0, 1]`, tides are nonnegative and `0 ≤ eccentricity < 1`. Angles are not wrapped. `mass_2` may exceed `mass_1` by a relative `16 eps`, which absorbs rounding in equal-mass conversions; neither mass is changed.

With Reactant loaded, checks on traced values are skipped because those values are unknown while compiling. Check concrete values on the host first. Waveform packages can apply the same rule through `GWSourceParameters.require(condition, message)`.

## Conventions and AD

- Masses must be finite and positive with `mass_1 ≥ mass_2`, `0 < mass_ratio ≤ 1`, and `1 + redshift > 0`. Closed-form mass-ratio cubic solves throw `DomainError` when `(chirp_mass / mass)^5 > 27/4`.
- The four mass-coordinate transforms and their log Jacobians are smooth at equal masses and preserve ForwardDiff duals and `BigFloat` precision.
- Derivatives of spin/frame conversions are supported at smooth interior points; boundary switches (aligned tilts, zero in-plane spin norms, `chi_p` ties) are evaluated separately.

## Tests

From the repository root (reference checks compare against bilby fixtures generated by `python/generate.py`):

```sh
just test-pkg GWSourceParameters
```

The Reactant extension has a separate environment, which CI does not run:

```sh
julia --project=packages/GWSourceParameters/test/reactant -e 'using Pkg; Pkg.instantiate(); include("packages/GWSourceParameters/test/reactant/runtests.jl")'
```

## License

GPL-2.0-or-later; see [LICENSE](LICENSE). The mass and spin conversions are ported from bilby, whose MIT notice is kept in [LICENSE.bilby](LICENSE.bilby).
