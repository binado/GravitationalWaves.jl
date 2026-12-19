# AbstractWaveforms

The interface shared by the gravitational-wave waveform backends. A concrete
`AbstractWaveformGenerator` holds the model configuration and can be reused across parameter draws.

Pass a range or a uniformly spaced vector to `hphc`. The generator determines
the units and the result. Both series have channels `(:plus, :cross)`.

```julia
using AbstractWaveforms, FrequencyDomainWaveforms, TimeDomainWaveforms

g = IMRPhenomD()
domain(g) == FrequencyDomain
f = 0.0:0.25:1024.0                 # Hz
H = hphc(f, params, g)              # FrequencySeries, referenced to merger
hphc!(H, params, g)                 # reuse the series and its coordinates

model = IMRPhenomT()
domain(model) == TimeDomain
t = -0.5:1/4096:0.05                # seconds relative to peak
h = hphc(t, params, model)          # TimeSeries
span = hphc(params, model; dt = 1/4096)
```

Use `parent(h)` for the sample matrix. To reuse a plain matrix, call
`hphc!(out, t, params, model)` with a one-based `(length(t), 2)` destination.
A series destination supplies its own coordinates and must match the generator's
domain. Frequency destinations require zero start and reference times.
Native in-place kernels write directly. Other generators evaluate once and copy.

### Transforming between domains

`FourierTransformed(g)` reverses `domain(g)`. Call `g` directly for its native
output. All transforms use GWSeries and require a loaded AbstractFFTs backend.

```julia
using FFTW

w = FourierTransformed(model; taper = (0.2, 0.0))
H = hphc(f, params, w; time_samples = 8192)  # f must lie below 1/(2 dt)
band = hphc(20.0:0.25:512.0, params, w; time_samples = 8192)
long = range(-3.5; step = 1 / 4096, length = 16384)  # longer than the signal
h = hphc(long, params, FourierTransformed(g))
```

Time to frequency requires the FFT length `N`, as `time_samples = N` or recorded in a
`SpectralGrid`, because a band alone does not determine the sampling rate.
The model span must fit in `N` samples at `dt = 1/(N * step(f))`. The wrapper
optionally applies a Planck taper (start and end widths in seconds), zero-pads,
transforms and references the phase to merger at zero. Bins outside the model
bounds are zero.

For frequency to time, the wrapper evaluates the dual spectrum from DC, shifts
to the first requested time and inverts. Content longer than `length(t) * step(t)`
wraps around. Both directions require explicit coordinates.

`validate_parameters(f, params, generator)` checks FD inputs where supported and returns `nothing`
on success. Run it on the host before evaluating a native FD waveform. The generic fallback
accepts everything. For a `FourierTransformed` model, pass the coordinates you pass to
`hphc`; the inner validator receives their dual.

Every generator provides `approximant`, `reference_frequency`, `minimum_frequency` and `maximum_frequency`.
Capability queries are `domain`, `supports_tides`, `spin_support` (`:none`, `:aligned` or `:precessing`)
and `is_differentiable`. The AD query refers to allocating evaluation with fixed grids and model
configuration. Each backend documents its supported AD engines and parameter coordinates.

The [AbstractWaveformsTests](../AbstractWaveformsTests) package provides shared contract checks,
including `test_generator_contract(g; params, f)` for frequency-domain generators.

MIT; see [LICENSE](LICENSE).

## Aligned-spin quadrupole interface

Generators for aligned-spin, quadrupole-only radiation subtype
`AlignedSpinQuadrupolarWaveformGenerator{D} <: AbstractWaveformGenerator{D}`.
Frequency-domain generators (`AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}`)
implement

```julia
amplitude_phase(f, params, generator) -> (; amplitude, phase)
```

The returned real vectors describe the inclination-independent strain
`amplitude .* exp.(im .* phase)`. Amplitude is nonnegative and includes distance normalization;
phase is analytic and unwrapped, including reference-phase alignment and model time shifts.
Both vectors are zero at DC and outside configured or intrinsic model support. Phase is zero
wherever amplitude vanishes. Frequencies are in Hz and phase is in radians.

The inherited `polarizations` evaluates `amplitude_phase` once and applies the inclination factors
`(1 + cos(theta_jn)^2)/2` for plus and `-im * cos(theta_jn)` for cross.
Time-domain quadrupolar generators (`AlignedSpinQuadrupolarWaveformGenerator{TimeDomain}`) supply
their own `AbstractWaveforms.polarizations` method.
Generators continue to store fixed configuration.

Native FD generators also write caller-owned buffers in place through `hphc!`, and `amplitude_phase!(amplitude, phase, f, params, generator)`
returns a named tuple of the two real buffers. Each call overwrites the output, including inactive bins.

## Higher modes in either domain

Subtype `HigherModesWaveformGenerator{D}` and implement `spherical_modes` for `D`:

```julia
# time domain: at given times, and over the model's own span
spherical_modes(t, params, generator) -> (; t, mode_indices, modes)
spherical_modes(params, generator; dt) -> (; t, mode_indices, modes)
# frequency domain
spherical_modes(f, params, generator) -> (; mode_indices, positive, negative)
```

The inherited `hphc` evaluates it once and sums H = Σ ₋₂Yₗₘ hₗₘ = hplus - im * hcross. Wrap the
generator in `FourierTransformed` to change domain. Modes are standard spin-weight -2 spherical modes in a fixed
inertial/source frame, normalized by luminosity distance and excluding observer inclination.
Each backend documents its frame and reference-phase convention. TD times are seconds and
modes are physical strain. `mode_indices` is a nonempty ordered tuple of unique signed `(l,m)`
labels, with `2 ≤ l ≤ 5`, including `m=0`; matrices have shape `(sample, mode)`.

FD `positive[i,j]` is h̃ⱼ(f[i]) and `negative[i,j]` is h̃ⱼ(-f[i]), in the same row order.
DC values agree, and both branches vanish outside configured or intrinsic support. The existing
nonnegative, uniform grid contract applies. The assembler independently sums H(f) and H(-f),
then returns `(H(f) + conj(H(-f)))/2` and `im*(H(f) - conj(H(-f)))/2`. It does not assume
any symmetry between signed modes. TD assembly returns `real(H)` and `-imag(H)`.

Backend helpers `mode_angles`, `mode_sum`, and `sylm_m2` are public.
`mode_angles(params, generator)` defaults to `(params.theta_jn, 0)` with reference phase already
in the modes. Override it for another viewing convention. The half-angle harmonic polynomial
supports finite derivatives at the poles and preserves promoted numeric types. Angular
coefficients are computed once per call, independently of sample count.

AbstractWaveformsTests also provides `test_modes_td_contract` and `test_modes_fd_contract`.
Use `viewing_params` to check mode independence with a second observer configuration.
The small committed `test/harmonics.csv` oracle is regenerated with
`uv run --project python/surrogates python python/surrogates/generate_harmonics.py`.

## Implementing a backend

The `AbstractWaveformGenerator` docstring states the full contract. Every generator subtypes
`AbstractWaveformGenerator{D}` (or one of its subfamilies with `{D}`), which derives `domain`,
defines `approximant`, `reference_frequency`, `minimum_frequency`, `maximum_frequency` and
`spin_support`, and gets its polarizations from modes, from amplitude and phase (FD quadrupole),
or from a direct implementation of `AbstractWaveforms.polarizations`:

```julia
import AbstractWaveforms: FrequencyDomain, AbstractWaveformGenerator, polarizations
struct MyGenerator <: AbstractWaveformGenerator{FrequencyDomain} end
polarizations(f::AbstractRange{<:Real}, params::NamedTuple, g::MyGenerator) = ...
```

`polarizations` takes raw coordinates and returns a plain plus/cross matrix; `hphc(x, params, g)`
checks the grid, calls it and wraps the result. It never transforms between domains. In the time
domain it may accept irregular times. A backend may override an inherited method if the result is
the same up to rounding, and may add `AbstractWaveforms.polarizations!(out, x, params, g)` to
write in place.

## Migration

| Previous name | Current name |
| --- | --- |
| `hphc_fd(f, p, g)`, `hphc_td(t, p, g)` | `AbstractWaveforms.polarizations(f, p, g)`, `AbstractWaveforms.polarizations(t, p, g)` |
| `hphc_fd!(out, f, p, g)`, `hphc_td!(out, t, p, g)` | `AbstractWaveforms.polarizations!(out, f, p, g)`, `AbstractWaveforms.polarizations!(out, t, p, g)` |
| `hphc_td(g, p; dt)` | `hphc(p, g; dt)` |
| `waveform_modes_fd(f, p, g)` | `spherical_modes(f, p, g)` |
| `waveform_modes_td(g, p; times = t)`, `waveform_modes_td(g, p; dt)` | `spherical_modes(t, p, g)`, `spherical_modes(p, g; dt)` |
| `amplitude_phase_fd`, `amplitude_phase_fd!` | `amplitude_phase`, `amplitude_phase!` |

| Previous input | Current call |
| --- | --- |
| `SpectralGrid(f)` or `TimeGrid(t)` | Still accepted; the result is a series, so use `parent` for the matrix |
| Frequency series prototype | `hphc(frequencies(s), p, g; time_samples = time_samples(s))` |
| Time series prototype | `hphc(TimeGrid(times(s); reference = reference_time(s)), p, g)` |
| Irregular times supported by a backend | `AbstractWaveforms.polarizations(t, p, g)` |

Do not pass absolute detector GPS times as peak-relative waveform coordinates; detector
projection applies arrival-time placement separately. Use `h[:, :plus]` on series, `h[:, 1]`
on matrices, and `flatten(h)` for series storage plus reconstructible metadata.

## Local acceptance tests

Shared harmonic assembly AD covers mode sums and both FD and TD polarization assembly, including poles, using ForwardDiff, Mooncake and finite differences.

From the repository root, run `just test-integration-assembly`. These `:integration` items are excluded
from default `Pkg.test()` and CI. See the [selection and SNR conventions](../../README.md#development-and-tests).
