# SurrogatePyCallWaveforms

Local-only adapter calling upstream `gwsurrogate` through `PyCall` and implementing the [AbstractWaveforms](../AbstractWaveforms) time-domain mode contract as a reference oracle for [SurrogateWaveforms](../SurrogateWaveforms). It is intentionally outside the root workspace and CI matrix.

## Build PyCall with uv's interpreter

From the repository root, sync the pinned `python/surrogates` environment and set `PYTHON` **before** instantiating and building `PyCall`:

```sh
uv sync --project python/surrogates --locked
export PYTHON="$(uv run --project python/surrogates python -c 'import sys; print(sys.executable)')"
julia --project=packages/SurrogatePyCallWaveforms -e 'using Pkg; Pkg.instantiate(); Pkg.build("PyCall")'
julia --project=packages/SurrogatePyCallWaveforms -e 'using PyCall; println(PyCall.python)'
```

Setting `PYTHON` only at runtime does not switch an existing `PyCall` build; re-run `Pkg.build("PyCall")` after changing interpreters.

## Usage

Reuse an existing HDF5 model file from `SurrogateWaveforms`' Scratch cache or a local directory (this adapter does not download a second copy):

```julia
using AbstractWaveforms, SurrogateWaveforms, SurrogatePyCallWaveforms

path = SurrogateWaveforms.data_path(:NRSur7dq4)
g = PyCallGenerator("NRSur7dq4"; path, reference_frequency = 25.0)
θ = (; mass_1 = 40.0, mass_2 = 20.0, a_1 = 0.6, a_2 = 0.5, tilt_1 = 0.9, tilt_2 = 2.0,
     phi_12 = 0.7, phi_jl = 1.1, luminosity_distance = 500.0, theta_jn = 0.6, phase = 0.4)
h = hphc(θ, g; dt = 1 / 4096)
```

Generators take the same parameters as [SurrogateWaveforms](../SurrogateWaveforms): a named tuple with bilby's names, a `CBCParameters` from [GWSourceParameters](../GWSourceParameters), or the value prepared by `waveform_parameters(g, θ)`. Modes are summed at `(iota, π/2 - phase)`. Evaluation is not differentiable.

- `mass_ratio` is `mass_2 / mass_1 ≤ 1`. The adapter passes `mass_1 / mass_2` to `gwsurrogate`.
- Spins are defined at `reference_frequency`. Precessing spins need `reference_frequency > 0`. Aligned spins also work with `reference_frequency = 0`, the start of the model.
- Binaries with `mass_1 / mass_2 > 4` or a spin magnitude above 0.8 are outside the trained range and throw an `ArgumentError`. Pass `extrapolate = true` to the generator to allow `mass_1 / mass_2 ≤ 6` and any spin magnitude up to 1; `gwsurrogate` then still warns.
- Nonzero tides or eccentricity throw an `ArgumentError`. So do the keys of the former Cartesian interface: `spin_1`, `spin_2`, `inclination`, `phi_ref`, `init_quat` and `init_orbphase`.

## Tests

From the repository root:

```sh
julia --project=packages/SurrogatePyCallWaveforms -e 'using Pkg; Pkg.test()'
just test-reference-surrogates   # syncs python/surrogates, rebuilds PyCall, compares vs native
```

## License

MIT; see [LICENSE](LICENSE).
