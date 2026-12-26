# PythonWaveforms

Waveforms evaluated by upstream Python packages through [PythonCall](https://github.com/JuliaPy/PythonCall.jl), behind the [AbstractWaveforms](../AbstractWaveforms) interface. They are the references for the native implementations in this repository. The package needs a configured Python, so it is outside the root workspace and CI.

| Generator | Python package | Reference for |
|---|---|---|
| `PySEOBNRGenerator` | `pyseobnr` 0.3.7 | [EOBWaveforms](../EOBWaveforms) |

## Setup

`python/seobnr` pins the Python environment. Building it needs GSL and SWIG (`apt install libgsl-dev swig`). From the repository root:

```sh
CFLAGS=-DPyInt_FromLong=PyLong_FromLong uv sync --project python/seobnr --locked
export JULIA_CONDAPKG_BACKEND=Null
export JULIA_PYTHONCALL_EXE="$PWD/python/seobnr/.venv/bin/python"
julia --project=packages/PythonWaveforms -e 'using Pkg; Pkg.instantiate()'
```

## Usage

```julia
using PythonWaveforms

g = PySEOBNRGenerator(; fmin = 20.0, modes = ((2, 2), (3, 3)))
p = (mass_1 = 40.0, mass_2 = 25.0, chi_1 = 0.3, chi_2 = -0.15,
    luminosity_distance = 500.0, theta_jn = 0.7, phase = 0.4)
(; t, h) = hphc(p, g; dt = 1 / 4096)
```

Other keywords go to pySEOBNR's `GenerateWaveform`. Evaluation is on upstream's own time grid and is not differentiable.

## Tests

```sh
just test-reference-seobnr   # builds the Python environment and compares EOBWaveforms with pySEOBNR
```

## License

MIT; see [LICENSE](LICENSE). pySEOBNR itself is GPL-3.0-or-later.
