# EOBWaveforms agent guidance

Port of pySEOBNR's aligned-spin `SEOBNRv5HM`.

- The goal is a small mismatch with pySEOBNR in the noise of third-generation detectors, not pointwise parity. `PythonWaveforms` holds that comparison (`just test-reference-seobnr`); run it after any change to the physics.
- `test/components.toml` holds reference values computed by pySEOBNR. Do not regenerate them from this package.
- Everything that needs the orbital evolution goes through `mode_table`, and its derivatives through `mode_table_jacobian`. AD backends must not differentiate through the solver.
- The first and second derivatives of the Hamiltonian are generated from its definition during precompilation (`src/hamiltonian_derivatives.jl`), so the Hamiltonian must stay traceable: no branches on its arguments.
- Never nest ForwardDiff numbers: the order of their tags is lost once precompiled. Derivatives with respect to the parameters use ForwardDiff, and time derivatives use `Jet` in `src/derivatives.jl`.
- The postadiabatic inspiral carries its derivatives at fixed radius. Use `fixed_time_state` wherever a time enters.
- Roots are searched on plain values, followed by one Newton step that carries first derivatives.
- Code derived from pySEOBNR stays GPL-3.0-or-later. Do not copy it into the other packages, and record changes to the equations in `NOTICE.md`.
