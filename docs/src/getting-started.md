# Getting Started

## Installation

Until the packages are registered in General, install individual packages by subdirectory
together with any unregistered runtime dependencies in the same `Pkg.add` call.

Native frequency-domain waveforms and detector projection:

```julia
using Pkg

repo = "https://github.com/binado/GravitationalWaves.jl"
Pkg.add([
    PackageSpec(url = repo, subdir = "packages/GWSourceParameters"),
    PackageSpec(url = repo, subdir = "packages/AbstractWaveforms"),
    PackageSpec(url = repo, subdir = "packages/FrequencyDomainWaveforms"),
    PackageSpec(url = repo, subdir = "packages/GWSeries"),
    PackageSpec(url = repo, subdir = "packages/GWDetectors"),
])
```

For `LALWaveforms`, substitute `packages/LALWaveforms` for `packages/FrequencyDomainWaveforms`.
For population distributions:

```julia
Pkg.add([
    PackageSpec(name = "Distributions"),
    PackageSpec(url = "https://github.com/binado/Hubble.jl"),
    PackageSpec(url = repo, subdir = "packages/GWDistributions"),
])
```

## LAL setup

`LALWaveforms` does not bundle LAL. Point it at the directory holding `liblal` and
`liblalsimulation` with either (the environment variable takes precedence):

- `LALWAVEFORMS_LIBDIR=/path/to/libs`
- `LALWaveforms.set_libdir!("/path/to/libs")` (saved as a preference), or
  `LALWaveforms.set_libdir_from_python!()` to detect it from `lalsuite` in the active
  Python environment.

Loading is lazy: creating an `LALWaveformGenerator` loads the libraries and reports how to
configure them if they are missing.

For visual walkthroughs, see the executable examples for [frequency-domain waveforms](examples/fd-waveforms.md), [time-domain waveforms](examples/td-waveforms.md), [populations](examples/population.md), [detector PSDs and noise](examples/noise-and-psd.md), and [Fisher matrices](examples/fisher.md).

## Shared conventions

- **Masses**: detector-frame solar masses, ordered `mass_1 ≥ mass_2`, with `mass_ratio = mass_2 / mass_1 ≤ 1`.
- **Distances and angles**: luminosity distance in Mpc; angles in radians; sky coordinates following bilby (`ra`, `dec`, `psi`, `geocent_time`).
- **Samples**: one `NamedTuple` with bilby's names can hold source, sky and time coordinates. Each function reads the keys it needs and ignores the others, including misspelled optional ones (see [Samples to sources](guides/parameters.md#Samples-to-sources)).
- **Times and frequencies**: sample times relative to a `reference_time` (absolute time is `reference_time + start_time`) in GPS seconds; frequencies in Hz.
- **Array layout**: `(sample, channel)` for `GWSeries`, waveforms, and plain multi-channel strain arrays (a vector is a single channel). Correlated PSD/whitening blocks use `(channel, channel, frequency)`.
- **Fourier normalization**: physical one-sided transforms `dt * rfft(x, 1)` with inner product `4Δf Σₖ (W aₖ)† (W bₖ)`.
