# LALWaveforms

Frequency-domain compact-binary waveforms from LALSimulation, with bilby
parameter names and units. See the [workspace installation instructions](../../README.md#installation)
for installing the package and its sibling dependencies.

Provide the directory containing `liblal` and `liblalsimulation` through
`LALWAVEFORMS_LIBDIR` or `LALWaveforms.set_libdir!`. The package loads before
the libraries are configured. Creating an `LALWaveformGenerator` loads them.

```julia
using LALWaveforms

generator = LALWaveformGenerator("IMRPhenomD"; minimum_frequency = 20.0)
f = 0.0:0.25:1024.0  # A band such as 20.0:0.25:1024.0 also works when aligned with DC.
params = (mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0,
    theta_jn = 0.4, phase = 1.3)
h = generator(f, params)  # equivalent to hphc_fd(f, params, generator)
```

`supports_frequency_domain(generator)` describes the adapter's available output, including
approximants LAL itself evaluates through its time-domain pipeline.

See the [LAL library setup](../../README.md#pointing-the-package-at-lal) for
using libraries from a Python `lalsuite` wheel.
