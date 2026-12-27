# SurrogateWaveforms

Differentiable Julia ports of the `NRSur7dq4` and `NRSur7dq4v2` numerical-relativity surrogates from [gwsurrogate](https://github.com/sxs-collaboration/gwsurrogate), supporting ForwardDiff and Mooncake.

## Usage

`NRSur7dq4` and `NRSur7dq4v2` build generators that implement the [AbstractWaveforms](../AbstractWaveforms) time-domain higher-mode contract (`spherical_modes`, `AbstractWaveforms.hphc`, `hphc!`, and `FourierTransformed`). They take the same parameters as the other backends: a named tuple with bilby's names, a `CBCParameters` from [GWSourceParameters](../GWSourceParameters), or the value prepared by `waveform_parameters`:

```julia
using AbstractWaveforms, SurrogateWaveforms

g = NRSur7dq4(; fref = 25.0)   # downloads and caches the model data on first use
θ = (; mass_1 = 40.0, mass_2 = 20.0, a_1 = 0.6, a_2 = 0.5, tilt_1 = 0.9, tilt_2 = 2.0,
     phi_12 = 0.7, phi_jl = 1.1, luminosity_distance = 500.0, theta_jn = 0.6, phase = 0.4)
(; t, h) = hphc(θ, g; dt = 1 / 4096)

p = waveform_parameters(g, θ)   # checked once, reusable with g on any grid
h = hphc(range(-0.2; step = 1 / 4096, length = 800), p, g)
```

- `path` selects another HDF5 file. Every call reads the whole file (17 MB, or 78 MB for `NRSur7dq4v2`). To build many generators from one copy of the model, use `SurrogateWaveforms.PrecessingGenerator(model; fref)` with `model = SurrogateWaveforms.PrecessingSurrogate(:NRSur7dq4)`.
- `mass_ratio` is `mass_2 / mass_1 ≤ 1`, as everywhere in bilby. The generator converts it to the model's `q = mass_1 / mass_2`.
- Spins are defined at `fref`. Precessing spins need `fref > 0`. Aligned spins (`chi_1`, `chi_2`, or tilts of 0 or π) also work with `fref = 0`, the start of the model.
- Precessing modes depend on `theta_jn` and `phase`, because bilby defines the spin angles relative to the total angular momentum and the line of sight. One set of modes therefore serves many viewing angles only for aligned spins.
- Binaries with `mass_1 / mass_2 > 4` or a spin magnitude above 0.8 are outside the trained range and throw an `ArgumentError`. Pass `extrapolate = true` to the generator to allow `mass_1 / mass_2 ≤ 6` and any spin magnitude up to 1, with lower accuracy. The dimensionless kernels do not check the range.
- Nonzero tides or eccentricity throw an `ArgumentError`. So do the keys of the former Cartesian interface: `spin_1`, `spin_2`, `inclination`, `phi_ref`, `init_quat` and `init_orbphase`.

The dimensionless kernels keep the model's own conventions, with `q = mass_1 / mass_2 ≥ 1` and Cartesian spins in the LAL source frame:

```julia
sur = SurrogateWaveforms.CoorbitalSurrogate(:NRSur7dq4)
h = SurrogateWaveforms.coorbital_modes(sur, q, chiA, chiB)

dyn = SurrogateWaveforms.DynamicsSurrogate(:NRSur7dq4)
out = SurrogateWaveforms.dynamics(dyn, q, chiA0, chiB0; t_ref = -100.0)
```

Precompilation runs a small artificial model, so the first waveform of a session does not wait for the solver and the splines to compile. When editing the package, you can turn this off with `PrecompileTools`: set its preference `precompile_workload` to `false` for `SurrogateWaveforms`.

Set `GWSURROGATES_DATA_DIR` to a directory containing `NRSur7dq4.h5` / `NRSur7dq4v2.h5` to skip downloading.

| Component | Notes |
|---|---|
| `NRSur7dq4`, `NRSur7dq4v2`, `PrecessingGenerator` | Shared TD higher-mode interface in SI strain (modes summed at `(iota, π/2 - phase)`) |
| `PrecessingSurrogate`, `inertial_modes` | Full pipeline: dynamics, coorbital modes, Wigner-D rotation, resampling, `₋₂Y_ℓm` sum |
| `CoorbitalSurrogate`, `coorbital_modes` | Coorbital-frame modes from node fits and EIM basis (v2 blends two subdomains) |
| `DynamicsSurrogate`, `dynamics` | 11-variable precession ODE, solved by `VCABM4` of OrdinaryDiffEq with steps at the nodes of the model |
| `spline_columns`, `spline_root` | Natural cubic splines from FastInterpolations: resampling and the reference time |
| `guarded_sqrt`, `rescale_to_norm` | Norm and rescaling with finite AD gradients at zero spin |
| `t_ref_from_omega` | Reference time from orbital frequency, with continuous first derivatives |

## Differentiation

ForwardDiff and Mooncake differentiate the kernels, coorbital surrogate, dynamics integration, and full strain for both models (Enzyme and Reactant are out of scope), also through the reference time set by `fref`. For Mooncake, a package extension supplies the derivatives of the orbit from one forward pass and those of the splines from their transpose. Zero-spin magnitudes use `guarded_sqrt` (zero gradient at exact zero spin).

## Differences from gwsurrogate

The target is a small mismatch in ET and CE noise, not equality sample by sample.

- **Integrator.** `gwsurrogate` steps with a fourth-order Adams–Bashforth scheme and restores the spin magnitudes after each step. This package adds a corrector on the same nodes (`VCABM4`) and removes the part of the fitted derivatives that changes the magnitudes.
- **Reference time.** `gwsurrogate` interpolates the orbital frequency linearly between nodes and moves to the nearest node with an Euler step. This package uses a cubic spline and a midpoint step.
- **Final interval.** The C++ spline of `gwsurrogate` (`_spline_interp.cpp`, `hunt`) selects the wrong interval for an isolated point in the final interval of a short knot window. This package uses the correct one.

Largest mismatches, maximized over time and phase, for 60 random precessing binaries at 75 and 300 solar masses and four reference frequencies. The converged solution solves the same equations with small adaptive steps:

| | `gwsurrogate` scheme and this package | `gwsurrogate` scheme and converged | This package and converged |
|---|---|---|---|
| Trained range (`q ≤ 4`, spins up to 0.8) | 3e-4 (median 1e-5) | 3e-4 | 2e-5 |
| Extrapolated (`q ≤ 6`, spins up to 1) | 3e-3 (median 6e-5) | 1.5e-3 (`NRSur7dq4` only) | 7e-5 (`NRSur7dq4` only) |

The nodes are too coarse to integrate from the ringdown back through the merger. This only affects `dynamics` and `inertial_modes` called with a `t_ref` after the merger, which `fref` never selects.

## Tests

From the repository root (model data downloads to Scratch or comes from `GWSURROGATES_DATA_DIR`):

```sh
just test-pkg SurrogateWaveforms
just test-integration-surrogates   # ForwardDiff/Mooncake acceptance (no Python needed)
just test-reference-surrogates     # live comparison via SurrogatePyCallWaveforms
```

## Data

Model files `NRSur7dq4.h5` and `NRSur7dq4v2.h5` come from Zenodo record [10.5281/zenodo.22257361](https://doi.org/10.5281/zenodo.22257361) (CC-BY-4.0). Cite the record and Field et al., [JOSS 10(107), 7073](https://joss.theoj.org/papers/10.21105/joss.07073) if you use them.

## License

MIT; see [LICENSE](LICENSE).
