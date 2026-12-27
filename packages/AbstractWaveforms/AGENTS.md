# AbstractWaveforms agent guidance

Shared frequency- and time-domain waveform-generator interfaces and harmonic assembly.

- Keep backend physics and domain restrictions in backend packages; never impose FD-only assumptions on TD generators.
- The `AbstractWaveformGenerator` docstring is the backend contract: update it with any interface change, and keep shared contract checks in `AbstractWaveformsTests/src/contract.jl` (never local `test/contract.jl`).
- Checking and converting parameters is private to each backend. Inherited assembly passes the raw `params` on, calls `spherical_modes` or `amplitude_phase` once per call, and reads angles only through `mode_angles(params, g)`.
- Any backend override of inherited assembly must match inherited assembly up to rounding.
- `FourierTransformed` of a time-domain generator requires `ntimes` at construction; never infer it from the frequency band.
- FD mode assembly must not assume conjugate or sign symmetry between `+m`/`-m` or `+f`/`-f` branches (that fails for precessing waveforms). Modes exclude observer inclination.
- Keep grids and generators fixed during numerical work, keep host validation outside backend kernels, and preserve promoted numeric types and finite pole derivatives in harmonic assembly.
