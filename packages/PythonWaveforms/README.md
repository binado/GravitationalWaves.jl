# PythonWaveforms

Waveforms evaluated by upstream Python packages through [PythonCall](https://github.com/JuliaPy/PythonCall.jl), behind the [AbstractWaveforms](../AbstractWaveforms) interface. They are the references for the native implementations in this repository. The package needs a configured Python, so it is outside the root workspace and CI.

| Generator | Python package | Reference for |
|---|---|---|
| `PyGWSurrogateGenerator` | `gwsurrogate` 1.2.0 | [SurrogateWaveforms](../SurrogateWaveforms) |
| `PySEOBNRGenerator` | `pyseobnr` 0.3.7 | [EOBWaveforms](../EOBWaveforms) |

## Setup

Each Python package has its own pinned environment under `python/`. A Julia process uses one Python, so choose the environment of the generator you need before starting Julia. From the repository root:

```sh
export JULIA_CONDAPKG_BACKEND=Null

# gwsurrogate
uv sync --project python/surrogates --locked
export JULIA_PYTHONCALL_EXE="$PWD/python/surrogates/.venv/bin/python"

# or pyseobnr, whose build needs GSL and SWIG (`apt install libgsl-dev swig`)
CFLAGS=-DPyInt_FromLong=PyLong_FromLong uv sync --project python/seobnr --locked
export JULIA_PYTHONCALL_EXE="$PWD/python/seobnr/.venv/bin/python"

julia --project=packages/PythonWaveforms -e 'using Pkg; Pkg.instantiate()'
```

## Usage

Generators take the same parameters as the native ones: a named tuple with bilby's names or a `CBCParameters` from [GWSourceParameters](../GWSourceParameters). Evaluation is not differentiable.

### gwsurrogate

The generator reads an existing HDF5 model file, for example the one that `SurrogateWaveforms` has cached:

```julia
using PythonWaveforms, SurrogateWaveforms

path = SurrogateWaveforms.data_path(:NRSur7dq4)
g = PyGWSurrogateGenerator(:NRSur7dq4; path, fref = 25.0)
p = (mass_1 = 40.0, mass_2 = 20.0, a_1 = 0.6, a_2 = 0.5, tilt_1 = 0.9, tilt_2 = 2.0,
    phi_12 = 0.7, phi_jl = 1.1, luminosity_distance = 500.0, theta_jn = 0.6, phase = 0.4)
(; t, h) = polarizations(p, g; dt = 1 / 4096)
```

- Spins are defined at `fref`. Precessing spins need `fref > 0`. Aligned spins also work with `fref = 0`, the start of the model.
- Binaries with `mass_1 / mass_2 > 4` or a spin magnitude above 0.8 are outside the trained range and throw an `ArgumentError`. Pass `extrapolate = true` to the generator to allow `mass_1 / mass_2 ≤ 6` and any spin magnitude up to 1; `gwsurrogate` then still warns.
- Nonzero tides or eccentricity throw an `ArgumentError`. So do the keys of the former Cartesian interface: `spin_1`, `spin_2`, `inclination`, `phi_ref`, `init_quat` and `init_orbphase`.

### pySEOBNR

```julia
using PythonWaveforms

g = PySEOBNRGenerator(; fmin = 20.0, modes = ((2, 2), (3, 3)))
p = (mass_1 = 40.0, mass_2 = 25.0, chi_1 = 0.3, chi_2 = -0.15,
    luminosity_distance = 500.0, theta_jn = 0.7, phase = 0.4)
(; t, h) = polarizations(p, g; dt = 1 / 4096)
```

Other keywords go to pySEOBNR's `GenerateWaveform`. Evaluation is on upstream's own time grid.

## Tests

Each recipe builds the Python environment and runs that package's tests, including the comparison with the native generator:

```sh
just test-reference-surrogates   # SurrogateWaveforms with gwsurrogate
just test-reference-seobnr       # EOBWaveforms with pySEOBNR
```

## License

MIT; see [LICENSE](LICENSE). The Python packages have their own licenses: gwsurrogate is MIT and pySEOBNR is GPL-3.0-or-later.
