# GravitationalWaves.jl

A collection of composable Julia packages for gravitational-wave modeling. The repository is a
Julia workspace; each package has its own dependencies, tests, version, and public API.

| Package | Purpose | License |
|---------|---------|---------|
| [AbstractWaveforms](packages/AbstractWaveforms) | Waveform-generator interface using GWSeries shared by the waveform packages | MIT |
| [FrequencyDomainWaveforms](packages/FrequencyDomainWaveforms) | Native TaylorF2, IMRPhenomD and IMRPhenomX waveforms, including precession and higher modes | GPL-2.0-or-later |
| [TimeDomainWaveforms](packages/TimeDomainWaveforms) | Native, differentiable time-domain IMRPhenomT and IMRPhenomTHM waveforms | GPL-2.0-or-later |
| [LALWaveforms](packages/LALWaveforms) | Direct calls to LALSimulation frequency-domain waveforms | GPL-2.0-or-later |
| [GWParameterConversion](packages/GWParameterConversion) | Differentiable mass, spin, and frame conversions | GPL-2.0-or-later |
| [GWDetectors](packages/GWDetectors) | Native, differentiable detector geometry, antenna patterns, timing, and FD projection | MIT |
| [GWDistributions](packages/GWDistributions) | Population distributions for masses, spins, orientations, and redshifts | MIT |
| [GWSeries](packages/GWSeries) | Sample/channel series, reconstructible metadata, and physical AbstractFFTs plans | MIT |
| [GWNoise](packages/GWNoise) | Read PSD/ASD tables and sample stationary Gaussian strain noise | MIT |
| [GWMatchedFiltering](packages/GWMatchedFiltering) | Joint frequency-domain metrics, inner products, and SNRs with correlated detector noise | MIT |
| [GWInference](packages/GWInference) | Detector signals, Gaussian log-likelihood ratios and Fisher matrices | MIT |
| [SurrogateWaveforms](packages/SurrogateWaveforms) | Differentiable NRSur7dq4 numerical-relativity surrogate (in progress) | MIT |
| [AbstractWaveformsTests](packages/AbstractWaveformsTests) | Shared contract, reference-generator and gradient test suites for AbstractWaveforms backends | MIT |
| [SurrogatePyCallWaveforms](packages/SurrogatePyCallWaveforms) | PyCall adapter around upstream `gwsurrogate`, used as a reference generator (local only) | MIT |

## Installation

Install individual packages by subdirectory. Until the packages are registered, add their
unregistered runtime dependencies in the same Pkg operation. This example installs the native
frequency-domain backend and detector projection:

```julia
using Pkg

repo = "https://github.com/binado/GravitationalWaves.jl"
Pkg.add([
    PackageSpec(url = repo, subdir = "packages/GWParameterConversion"),
    PackageSpec(url = repo, subdir = "packages/AbstractWaveforms"),
    PackageSpec(url = repo, subdir = "packages/FrequencyDomainWaveforms"),
    PackageSpec(url = repo, subdir = "packages/GWSeries"),
    PackageSpec(url = repo, subdir = "packages/GWDetectors"),
])
```

For `LALWaveforms`, use `packages/LALWaveforms` in place of `packages/FrequencyDomainWaveforms`.
To run the detector example below with both backends, include both specs.
For population distributions:

```julia
Pkg.add([
    PackageSpec(name = "Distributions"),
    PackageSpec(url = "https://github.com/binado/BackgroundCosmology.jl"),
    PackageSpec(url = repo, subdir = "packages/GWDistributions"),
])
```

## General registration order

Register each package with Registrator's `subdir=packages/<Package>` option.
Each stage can be submitted once the compatible versions in its prerequisite stages
are available in General. The workspace root has no package to register.

| Stage | Packages | Runtime prerequisites from this repository |
|-------|----------|--------------------------------------------|
| 1 | `GWSeries`, `GWParameterConversion`, `GWNoise`, `GWMatchedFiltering` | None |
| 2 | `AbstractWaveforms`, `GWDetectors` | `GWSeries` |
| 3 | `TimeDomainWaveforms` | `AbstractWaveforms`, `GWParameterConversion`, `GWSeries` |
| 3 | `FrequencyDomainWaveforms`, `LALWaveforms` | `AbstractWaveforms`, `GWParameterConversion` |
| 3 | `AbstractWaveformsTests` | `AbstractWaveforms`, `GWMatchedFiltering`, `GWSeries` |
| 3 | `GWInference` | `AbstractWaveforms`, `GWDetectors`, `GWMatchedFiltering`, `GWSeries` |
| 3, when ready for public release | `SurrogateWaveforms` | `AbstractWaveforms` |

`GWDistributions` can be registered independently of those stages once General
has a compatible `BackgroundCosmology` 0.5.x release. Its Git URL lets the workspace
use it today, but does not satisfy General's dependency requirement.
`SurrogatePyCallWaveforms` is a local reference adapter outside the workspace and
this registration plan.

This order follows package installation dependencies. For example,
`AbstractWaveforms` uses `AbstractWaveformsTests` only during testing, while
`AbstractWaveformsTests` depends on `AbstractWaveforms` at runtime. Keep using
the workspace for cross-package tests while registrations are pending.

See [General's requirements](https://github.com/JuliaRegistries/General)
and [Registrator's subdirectory instructions](https://github.com/JuliaRegistries/Registrator.jl#registering-a-package-in-a-subdirectory).

## LALWaveforms

Frequency-domain compact-binary waveforms from [LALSimulation](https://lscsoft.docs.ligo.org/lalsuite/lalsimulation/),
called directly through `ccall`, with [bilby](https://bilby-dev.github.io/bilby/)'s parameter names, units and
parameter-to-LAL conversions.

```julia
using LALWaveforms, GWSeries

generator = LALWaveformGenerator("IMRPhenomXPHM"; reference_frequency = 50.0, minimum_frequency = 20.0)
f = 0.0:0.25:1024.0
params = (
    mass_1 = 36.0, mass_2 = 29.0,          # detector-frame solar masses
    luminosity_distance = 500.0,           # Mpc
    theta_jn = 0.4, phase = 1.3,
    a_1 = 0.5, a_2 = 0.3, tilt_1 = 1.0, tilt_2 = 0.6, phi_12 = 0.3, phi_jl = 4.0,
)
h = hphc(f, params, generator)  # FrequencySeries with plus and cross channels
```

`LALWaveformGenerator` builds the LAL waveform dictionary once; reuse it across calls. Optional parameters
(`a_1, a_2, tilt_1, tilt_2, phi_12, phi_jl, eccentricity`) default to 0, and unknown keys throw. Instead of
`mass_1`/`mass_2` you may pass any other mass parameters that
[GWParameterConversion](packages/GWParameterConversion) can convert (for example `chirp_mass` and `mass_ratio`).

Scope for now: frequency domain only (wrap in `FourierTransformed` for time-domain output), uniform frequency bins aligned with DC, detector-frame masses.
`IMRPhenomXAS_NRTidalv3` in FrequencyDomainWaveforms accepts `lambda_1` and `lambda_2`; the other native generators do not.

## FrequencyDomainWaveforms: native, differentiable waveforms

[`packages/FrequencyDomainWaveforms`](packages/FrequencyDomainWaveforms) provides the same interface in pure Julia (no LAL install),
for TaylorF2, IMRPhenomD, IMRPhenomXAS, IMRPhenomXAS_NRTidalv3, IMRPhenomXP and IMRPhenomXPHM.
All six support ForwardDiff. The four aligned models also support Mooncake, Enzyme and
an [optional Reactant extension](packages/FrequencyDomainWaveforms#enzyme-and-reactant).

```julia
using FrequencyDomainWaveforms, GWSeries

generator = IMRPhenomD()
h = hphc(0.0:0.25:1024.0, params, generator)  # FrequencySeries of plus and cross
```

Both packages implement the interface of [`AbstractWaveforms`](packages/AbstractWaveforms): a concrete
`AbstractWaveformGenerator` (`TaylorF2()`, `IMRPhenomD()`, `IMRPhenomXAS()`, `LALWaveformGenerator("...")`) and the generic
`hphc(f, params, generator)` and `hphc!(out, f, params, generator)`, plus `validate_parameters(f, params, generator)`
for the parameter checks. `domain(generator)` determines whether the range or uniform vector
contains frequencies in Hz or peak-relative times in seconds. `FourierTransformed(generator)`
switches the output domain. Both forms return a series with plus and cross channels.
FrequencyDomainWaveforms does not check parameter values in `hphc`; run `validate_parameters` on the host first
(see its [README](packages/FrequencyDomainWaveforms)). LALWaveforms still validates.
Loading both with `using` is unambiguous, and generic code can take any backend.

## Detector projection

[`GWDetectors`](packages/GWDetectors) composes with both waveform backends:

```julia
using GWDetectors, GWSeries

f = 0.0:0.25:512.0
sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
detector = detectors.H1  # built-ins: H1, L1, V1, K1; use Detector(...) for custom geometry
for generator in (IMRPhenomD(), LALWaveformGenerator("IMRPhenomD"))
    polarizations = hphc(f, params, generator)
    strain = project_fd(polarizations, sky, detector; start_time=1126259460.0, channel=:H1)
end
```

It uses a long-wavelength response evaluated at one reference time and supports
uniform frequency domains. The package uses StaticArrays.jl and supports
ForwardDiff and Mooncake. See its
[README](packages/GWDetectors/README.md) for timing conventions, custom tilted or
nonorthogonal arms, and leap-table coverage.

For noise-weighted comparisons of projected strains, see
[GWMatchedFiltering](packages/GWMatchedFiltering/README.md). It works on plain ordered multi-detector
Fourier arrays and either independent PSDs or full Hermitian cross-spectral
matrices. Whitening-factor preparation (`GWNoise.whitening_factor`) is separate from repeated
inner products, SNRs, and fixed-PSD Gaussian likelihood ratios. Layout measurements have a standalone
[benchmark harness](benchmarks/GWMatchedFiltering).

## Single-detector injection

With GWNoise and GWMatchedFiltering installed alongside the native backend and
GWDetectors, the same frequency range can drive generation, projection and noise
preparation. A single channel stays a vector throughout the analysis.

```julia
using FrequencyDomainWaveforms, GWDetectors, GWNoise, GWMatchedFiltering, GWSeries
using Random, LinearAlgebra

f = 0.0:0.25:512.0
g = IMRPhenomD(; minimum_frequency = 20.0)
p = (; mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0, theta_jn = 0.4, phase = 1.3)
sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
pol = parent(hphc(f, p, g))
h = project_fd(pol, sky, detectors.H1; frequencies = f, start_time = 1126259460.0)

S = band_psd(TabulatedPSD(sensitivities.H1), f; fmin = 20.0)
noise = GaussianNoise(S, step(f))
metric = NoiseMetric(whitening_factor(noise), step(f))
data = h + rand(Xoshiro(42), noise)
dot(h, metric, data)  # complex noise-weighted inner product
log_likelihood_ratio(h, data, metric)
```

For repeated evaluations, reuse `noise` and `metric` and fill existing buffers with
`hphc!(pol, f, p, g)`, `project_fd!`, `whiten!` (destination-first) and `rand!(rng, noise, buf)`.
For migration, explicitly import the
[GWSeries checks](packages/GWSeries/README.md) and [specialized mass conversions](packages/GWParameterConversion/README.md#inference-coordinate-changes)
you use. These functions remain public and are now accessed by qualification or explicit import.

## Pointing the package at LAL

LAL is not bundled. Provide the directory holding `liblal` and `liblalsimulation` in one of two ways
(the environment variable wins):

- `LALWAVEFORMS_LIBDIR=/path/to/libs`
- `LALWaveforms.set_libdir!("/path/to/libs")`, saved as a preference, or
  `LALWaveforms.set_libdir_from_python!()` to take it from the `lalsuite` wheel in the active Python environment.

The `lalsuite` wheels carry the libraries in `lal/.dylibs/` (macOS) or `lalsuite.libs/` (Linux).
Loading is lazy. Creating an `LALWaveformGenerator` loads the libraries and reports how to configure them if they are missing.

## Development and tests

From the repository root, instantiate the workspace and test each package:

```sh
julia --project -e 'using Pkg; Pkg.instantiate(; workspace = true)'
julia --project=packages/AbstractWaveforms -e 'using Pkg; Pkg.test()'
julia --project=packages/GWDistributions -e 'using Pkg; Pkg.test()'
julia --project=packages/GWParameterConversion -e 'using Pkg; Pkg.test()'
julia --project=packages/FrequencyDomainWaveforms -e 'using Pkg; Pkg.test()'
julia --project=packages/GWDetectors -e 'using Pkg; Pkg.test()'
```

The waveform tests require the reference setup below for full coverage.

The default suites include ForwardDiff and LAL reference checks. Heavy acceptance suites (AD and SNR)
run separately, locally, rather than in CI:

```sh
just test-integration              # all suites except Reactant, including FD, TD and Python references
just test-integration-waveforms    # ForwardDiff, Mooncake and Enzyme waveform gradients
just test-integration-td-waveforms # TD waveform gradients
just test-reference-waveforms      # FD references against LAL
just test-reference-td-waveforms   # TD references against LAL
just test-reactant-waveforms       # optional compiled CPU waveforms and Enzyme gradients
just test-integration-detectors    # detector gradients (ForwardDiff and Mooncake)
```

These recipes require Julia 1.12 or newer and `just`. Set `JULIA='julia +1.12'`
to select a Julia version. The Julia acceptance recipes need no LAL or Python;
the aggregate also runs the reference recipes, which require their configured
libraries and Python interpreter. The Reactant suite runs separately in its own environment.
Run the affected acceptance suite before submitting numerical or AD changes.

Every package uses independently discoverable TestItems, with TestItemRunner under
`Pkg.test()`. The optional single positional test argument selects items by tags:

| `test_args` | Selection |
|---|---|
| `[]` or `["default"]` | Items without `:integration` (the CI suite; local only for SurrogatePyCallWaveforms) |
| `["integration"]` | Items with `:integration`, excluding `:reference` |
| `["reference"]` | All items tagged `:reference`, including items also tagged `:integration` |
| `["all"]` | Every item in the package |

Unknown selections and multiple arguments fail before any item executes. For example:

```sh
julia --startup-file=no --check-bounds=yes --project=packages/GWSeries -e 'using Pkg; Pkg.test(test_args=["integration"])'
```

Acceptance tests live under each owning package's `test/` directory. Test dependencies,
including Mooncake where used, are resolved and may be precompiled even for the default
selection, increasing initial installation cost. Numerical packages gain no runtime
dependencies from this migration. PyCall remains confined to SurrogatePyCallWaveforms,
which stays outside workspace membership and CI. Fixture-based reference and lightweight
AD tests remain in the default selection; live reference selections fail if required
libraries, Python imports, or data are unavailable.

The reference tests compare against bilby output generated locally (not committed):

```sh
uv sync --project python
uv run --project python python python/generate.py
uv run --project python python python/generate_detectors.py
export LALWAVEFORMS_LIBDIR=$(uv run --project python python python/libdir.py)
julia --project=packages/LALWaveforms -e 'using Pkg; Pkg.test()'
```

Julia loads `libopenlibm` globally, so on Linux LAL's libm calls resolve to it instead of glibc. Output is bit-identical to Python on macOS, but differs at the ulp level on Linux (up to ~1e-6 for IMRPhenomT, whose time-domain pipeline amplifies it), so `cases.json` carries a per-case `rtol`.

To get bit-for-bit agreement with Python on Linux, start Julia with glibc's libm forced ahead of openlibm (`LD_PRELOAD` is read by the dynamic loader at process start, so it must be set before launching Julia; the path varies by distro, and it affects every native library in the process):

```sh
LD_PRELOAD=/lib/x86_64-linux-gnu/libm.so.6 julia --project
```

The `TimeDomainWaveforms` CI job uses this preload for its in-process LAL
references; without it, high-spin time-domain results differ beyond the reference
bounds on Linux.

Without fixtures the reference tests warn and skip; with `CI=true` they fail.
FD and TD LAL comparisons need the library directory above but not bilby fixtures;
missing LAL libraries warn locally in default runs and fail in CI or explicit
reference runs. Binding and evaluation errors are not skipped.

For the native surrogate waveform reference fixtures and model data alone:

```sh
uv sync --project python/surrogates --locked
uv run --project python/surrogates python python/generate_surrogates.py --data-dir reference/surrogates-data --download
export GWSURROGATES_DATA_DIR="$PWD/reference/surrogates-data"
```

### Acceptance ownership

Shared cases come from `packages/AbstractWaveformsTests/data/parameters.csv`:
solar masses, Mpc, radians, and dimensionless Cartesian spins in the LAL source frame
at the reference epoch, with inclination measured from orbital angular momentum.
The aligned FD generators need only spin magnitudes and tilts of 0 or π. XP and XPHM also use `phi_jl` and `phi_12`. Surrogates use total mass,
q = m1/m2 (the inverse of bilby's mass ratio), Cartesian spins, and observer azimuth
π/2 - phi_ref. Case selection follows generator capabilities; precessing cases
are never projected onto aligned models.

- [GWSeries](packages/GWSeries/README.md): physical Fourier AD and metadata regression.
- [GWDetectors](packages/GWDetectors/README.md): geometry, timing and projection AD.
- [GWMatchedFiltering](packages/GWMatchedFiltering/README.md): composed likelihoods, vectors and windows.
- [GWInference](packages/GWInference/README.md) covers Turing, detector networks and Fisher forecasting.
- [FrequencyDomainWaveforms](packages/FrequencyDomainWaveforms/README.md): waveform AD, SNR, Jacobians and live LAL comparison.
- [SurrogateWaveforms](packages/SurrogateWaveforms/README.md): native kernels, dynamics, waveform AD and SNR.
- [AbstractWaveforms](packages/AbstractWaveforms/README.md): shared harmonic assembly AD.
- [SurrogatePyCallWaveforms](packages/SurrogatePyCallWaveforms/README.md): native-vs-gwsurrogate reference comparison.

### Acceptance SNR conventions

The FD grid is 0:0.5:1024 Hz; generators use 20–1024 Hz. The TD grid has 432 samples
starting at -0.2 seconds with dt=1/2048 s. The reference is the first dynamics node
(`f_ref=0`), and spins are specified in that reference frame. The window has start
and end Planck widths of 0.02 and 0.005 seconds; 80 zero samples are appended after
windowing, for N=512, df=4 Hz. There is no taper-power renormalization. The Fourier
convention is dt*rfft along rows, with no epoch phase factor. An overall epoch
phase would leave this objective unchanged. Native FD outputs are not tapered.

Fixed response coefficients (Fplus,Fcross)=(0.7,0.3) combine both polarizations.
Each model/case is checked with both bundled ET-D (`ET_000A_18_ETD_hlf`) and CE
reference (`cosmic_explorer_strain`) curves. These are one-sided PSDs in strain²/Hz,
read through GWNoise with log-log interpolation. The analysis band is 20–512 Hz
intersected with table/grid coverage. Only active bins are interpolated; no PSD
extrapolation is permitted. GWMatchedFiltering supplies 4df normalization and
excludes DC; the TD metric explicitly receives N and excludes even-length Nyquist.
Native FD grids have no inferred time length.

Configuration, windows, padding buffers, model data, grids, and PSD metrics are
prepared outside differentiation. Only waveform parameters are differentiated.
Mass/distance coordinates are scaled by their fixture values, spins/angles by one.
FD tilt signs are fixed at preparation, so the local signed-spin coordinate is
smooth at zero. Shared PSD preparation lives at
`packages/AbstractWaveformsTests/test/support/snr.jl`. Gradients are compared
componentwise after division by base SNR,
with rtol 1e-8 (FD) / 1e-6 (TD) and atol 1e-8. Values use rtol 1e-10. Finite-difference
spot checks use smooth aligned FD and generic-precession TD cases; boundary and
zero-spin cases compare backend conventions without asserting differentiability
where the physical parameterization has a kink. Every case tests cache reuse at
a nearby distance and the analytic inverse-distance derivative. A phase-sensitive
overlap checks the phase derivative that an SNR norm can miss.

### PSD provenance follow-up

Reuse the maintainer-supplied GWNoise tables verbatim; do not duplicate them here.
Their exact external source/version and licensing attribution were not supplied.
Resolving that attribution remains an explicit follow-up, not a completed claim
of this test migration. GWNoise documents units and validates frequency coverage.

## Formatting

Code is formatted and linted with [Fatou](https://fatou.dev) (install it with
`curl --proto '=https' --tlsv1.2 -sSf https://fatou.dev/install | sh` or
`cargo install fatou`):

```sh
just fmt        # format in place
just fmt-check  # fail if anything is unformatted (what CI runs)
just lint       # lint, and apply safe fixes with `just lint-fix`
```

## Licenses

The root [LICENSE](LICENSE) and every package except `GWSeries`, `AbstractWaveforms`, `GWDetectors`, `GWDistributions`, `GWNoise`, `GWMatchedFiltering`, `GWInference`, `SurrogateWaveforms`, `AbstractWaveformsTests` and `SurrogatePyCallWaveforms` use GPL-2.0-or-later.
`GWSeries` ([LICENSE](packages/GWSeries/LICENSE)), `AbstractWaveforms` ([LICENSE](packages/AbstractWaveforms/LICENSE)), `GWDetectors` ([LICENSE](packages/GWDetectors/LICENSE)), `GWDistributions` ([LICENSE](packages/GWDistributions/LICENSE)), `GWNoise` ([LICENSE](packages/GWNoise/LICENSE)), `GWMatchedFiltering` ([LICENSE](packages/GWMatchedFiltering/LICENSE)), `GWInference` ([LICENSE](packages/GWInference/LICENSE)), `SurrogateWaveforms` ([LICENSE](packages/SurrogateWaveforms/LICENSE)), `AbstractWaveformsTests` ([LICENSE](packages/AbstractWaveformsTests/LICENSE)) and `SurrogatePyCallWaveforms` ([LICENSE](packages/SurrogatePyCallWaveforms/LICENSE)) are MIT.
