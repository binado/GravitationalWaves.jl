# PythonWaveforms agent guidance

PythonCall adapters around upstream Python waveform packages, used as references for the native ones.

- Keep this package outside the root workspace and CI: it needs a configured Python (`JULIA_CONDAPKG_BACKEND=Null` and `JULIA_PYTHONCALL_EXE`).
- Give each upstream package its own file in `src/` and its own `uv` project under `python/`.
- Accept and reject the same parameters as the native generator, without sharing its private code.
- Leave harmonic assembly to `AbstractWaveforms`, with the viewing angles `(theta_jn, π/2 - phase)`.
