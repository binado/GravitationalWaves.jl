# FrequencyDomainWaveforms agent guidance

Native differentiable frequency-domain waveforms with LALSimulation as the numerical reference.

- When LAL, papers, and Ripple disagree on formulas, conventions, or branches, LAL wins. Algebraically equivalent reformulations are allowed only to fix catastrophic cancellation, platform rounding, or AD singularities — verify in higher precision and document inline.
- Exceptions to retain: `IMRPhenomXAS_NRTidalv3` follows Ripple commit `3a61e76` (including its grid-dependent merger alignment), and `TaylorF2` retains LAL's grid-step-dependent `-1/Δf` shift.
- Keep `validate_parameters` on the host, outside kernels. Kernels must stay generic over `Real`, type-stable, and free of `try`/`catch`.
- Preserve numerical and AD stability choices: direct component-mass differences (finite equal-mass derivatives), regular near-zero-spin ISCO evaluation, normalized intermediate-amplitude coordinates, pivoted StaticArrays collocation solves differentiating both matrix and RHS, and lazy piecewise branches with zero amplitude and phase outside support.
- `ext/FDEnzymeExt.jl` and `ext/FDReactantExt/` mirror `src/` and are not run by default CI. Keep them in sync with `xas_solve`, the `*_sample`/`*_amplitude_phase` split, `xas_isco`, `xas_peak_shift`, `planck_taper`, and `nrtidalv3_grid_phase`.
- `just test-reactant-waveforms` is separate from CI and from `just test-integration`.
