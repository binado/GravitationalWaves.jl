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
using SurrogateWaveforms, SurrogatePyCallWaveforms

path = SurrogateWaveforms.data_path(:NRSur7dq4)
g = SurrogatePyCallWaveforms.load_generator(path; model = :NRSur7dq4, ell_max = 4, f_ref = 25.0)
h = AbstractWaveforms.hphc(params, g; dt = 1 / 4096)
```

Generators accept `total_mass`, `luminosity_distance`, `mass_ratio`, `spin_1`, `spin_2`, `inclination`, and `phi_ref` (plus optional `init_orbphase`, `init_quat`). Modes follow the viewing convention `(inclination, π/2 - phi_ref)`. Evaluation is not differentiable.

## Tests

From the repository root:

```sh
julia --project=packages/SurrogatePyCallWaveforms -e 'using Pkg; Pkg.test()'
just test-reference-surrogates   # syncs python/surrogates, rebuilds PyCall, compares vs native
```

## License

MIT; see [LICENSE](LICENSE).
