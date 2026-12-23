# LALWaveforms agent guidance

Direct `ccall` bindings to LALSimulation waveforms matching bilby's parameters, units, and arithmetic.

- Preserve bilby's operation order, including `((2π) * dt) * f` time shifts and `Float64(π)` comparisons.
- Keep library loading lazy: `__init__` must never throw without LAL installed (`LALWAVEFORMS_LIBDIR` overrides saved Preferences; load on the first `lal()` call).
- Register new XLAL symbols in `LIBLAL_SYMBOLS` / `LIBSIM_SYMBOLS` (`src/library.jl`) to preserve type-stable `LALFunctions` pointer fields.
- `GC.@preserve` the generator around every `ccall` using `dict.ptr`, and destroy returned LAL series and temporary tidal dictionaries in `finally`.
- Wrap XLAL calls with `clear_errno!` → `ccall` → `check(rc, name, fns)` so errors raise `LALError`.
- Invalid masses can crash LAL. Keep `waveform_parameters` as the only path from user input to a `ccall`, and check the `Float64` SI values there before the spin-frame call. Check the grid and `dt` at evaluation.
- Keep per-case `rtol` in `python/cases.json` for Linux `libopenlibm` vs `glibc` libm differences.
