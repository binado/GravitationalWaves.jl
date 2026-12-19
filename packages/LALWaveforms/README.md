# LALWaveforms

Frequency- and time-domain compact-binary waveforms from LALSimulation, with bilby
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
h = hphc(f, params, generator)  # FrequencySeries
hphc!(h, params, generator)  # overwrites h
```

`hphc` accepts uniform frequencies and returns a `FrequencySeries` with channels
`(:plus, :cross)`. `hphc!` evaluates LAL once and copies into the destination.
The default constructor selects LAL's native domain, preferring frequency when
both are available. Use `LALWaveformGenerator{FrequencyDomain}("IMRPhenomT")`
or `LALWaveformGenerator{TimeDomain}("TaylorF2")` to request conversion.
For TD, `hphc(params, LALWaveformGenerator("IMRPhenomT"); dt = 1/4096)`
returns a copied `TimeSeries` on LAL's own time span; explicit time grids are
not supported. `maximum_frequency` is not supported for TD generators.
Load an FFT backend such as FFTW and use `FourierTransformed(generator)` for
the opposite domain.

Call `validate_parameters(params, generator; dt)` before TD evaluation to check
that the converted component masses are finite and positive. `hphc` does not
perform this physical validation; LAL can crash on invalid masses for some models.

Optional `lambda_1` and `lambda_2` parameters (or `Tides` in `CBCParameters`)
specify nonnegative tidal deformabilities. Constructor `lal_dict` accepts
string or symbol keys with floating-point, Int32-representable integer, or
string values. These entries override standard PN, tidal and mode defaults;
nonzero per-call tidal values replace both dictionary tidal values for that call.

See the [LAL library setup](../../README.md#pointing-the-package-at-lal) for
using libraries from a Python `lalsuite` wheel.
