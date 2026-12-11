# LALWaveforms

Frequency-domain compact-binary waveforms from LALSimulation, with bilby
parameter names and units. See the [workspace installation instructions](../../README.md#installation)
for installing the package and its sibling dependencies.

Provide the directory containing `liblal` and `liblalsimulation` through
`LALWAVEFORMS_LIBDIR` or `LALWaveforms.set_libdir!`. The package loads before
the libraries are configured. It needs them when a waveform is first evaluated.

```julia
using LALWaveforms

generator = LALWaveformGenerator("IMRPhenomD"; minimum_frequency = 20.0)
f = 0.0:0.25:1024.0
params = (mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0,
    theta_jn = 0.4, phase = 1.3)
h = hphc_fd(f, params, generator)  # plus and cross columns
```

See the [LAL library setup](../../README.md#pointing-the-package-at-lal) for
using libraries from a Python `lalsuite` wheel.
