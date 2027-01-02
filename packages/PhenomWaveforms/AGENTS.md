# PhenomWaveforms agent guidance

Native differentiable Phenom waveforms, `TaylorF2` and `TaylorT3`, with LALSimulation as the numerical reference.

- When LAL, papers, and Ripple disagree on formulas, conventions, or branches, LAL wins.
- Exceptions to retain: `IMRPhenomXAS_NRTidalv3` follows Ripple commit `3a61e76` (including its grid-dependent merger alignment), and `TaylorF2` retains LAL's grid-step-dependent `-1/Δf` shift.
- `TaylorF2` adds nonspinning 4PN and 4.5PN terms (arXiv:2304.11185) to LAL's 3.5PN phase, and uses them by default; compare with LAL at `pn_phase_order = 7`. Keep them in `TaylorF2HigherPhasing`: `IMRPhenomD` builds on `TaylorF2Phasing`, which must stay at 3.5PN.
- `TaylorT3` follows arXiv:2304.11185 to 4.5PN order, beyond LAL's 3.5PN. Its frequency and phase coefficients come from one expansion, and its times are relative to the formal coalescence. Never let `fmax` move the time origin or the reference phase.
- `waveform_parameters` is the only path from user input to a kernel. Check the source and compute grid-independent coefficients there, through `require`; check the grid and the cutoff in `check_evaluation`, before any sample is written. Prepared values are trusted, immutable, and hold no grid or buffer.
- Every frequency-domain model throws `ArgumentError` when the grid or `fmax` ends at or below the starting frequency, and every model except `TaylorF2` when its mass-dependent cutoff does. A valid grid above the cutoff or `fmax` gives zeros.
- Keep checks outside kernels and independent of dual partials. Kernels must stay generic over `Real`, type-stable, and free of `try`/`catch`.
- Preserve numerical and AD stability choices: direct component-mass differences (finite equal-mass derivatives), regular near-zero-spin ISCO evaluation, normalized intermediate-amplitude coordinates, pivoted StaticArrays collocation solves differentiating both matrix and RHS, and lazy piecewise branches with zero amplitude and phase outside support.
- `IMRPhenomT` takes its remnant from `xas_final_state` and `xas_ringdown`; do not copy fits between models. Generic helpers of one model carry its prefix (`phenomd_`, `xas_`, `phenomt_`).
- `ext/PhenomEnzymeExt.jl` and `ext/PhenomReactantExt/` mirror `src/` and are not run by default CI. Keep them in sync with `xas_solve`, the `*_sample`/`*_amplitude_phase` split, `xas_isco`, `xas_peak_shift`, `planck_taper`, and `nrtidalv3_grid_phase`.
- `just test-reactant-phenom-waveforms` is separate from CI and from `just test-integration`.
