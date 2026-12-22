# SurrogatePyCallWaveforms agent guidance

Local PyCall adapter around upstream `gwsurrogate` used as a reference generator.

- Keep this package outside root `Project.toml` workspace membership and CI (local reference adapter only; PyCall requires a configured Python).
- Set `PYTHON` before instantiating/building PyCall and rebuild PyCall after changing interpreters (setting `PYTHON` at runtime does not switch an existing build).
- Reuse HDF5 files from `SurrogateWaveforms`' Scratch cache or a supplied directory; do not download a second copy.
- Leave harmonic assembly to `AbstractWaveforms` and preserve the viewing convention `(inclination, π/2 - phi_ref)`.
