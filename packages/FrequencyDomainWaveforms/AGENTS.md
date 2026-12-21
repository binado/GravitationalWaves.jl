# FrequencyDomainWaveforms agent guidance

FrequencyDomainWaveforms implements native differentiable FD models with LALSimulation as the numerical reference.

- Prefer LAL over papers or Ripple when they disagree for formulas, conventions,
  and branches. Algebraically equivalent reformulations are allowed when LAL's
  operation order causes catastrophic cancellation, platform-sensitive rounding,
  or AD singularities; verify them in higher precision and document them inline.
  Scope is uniform `AbstractRange` grids, detector-frame masses, aligned spins,
  and quasi-circular binaries. `IMRPhenomXAS_NRTidalv3` is the tidal exception:
  its corrections follow ripple commit 3a61e76 (NRTidalv3 on PhenomXAS), including
  that model's grid-dependent merger alignment. Evaluate supplied frequencies directly,
  including nonzero starts; TaylorF2 retains LAL's grid-step-dependent `-1/Δf` shift.
- Run `validate_parameters` on the host; keep grids and generators fixed and
  `maximum_frequency` positive. Kernels remain generic over `Real`, type stable,
  and free of `try`/`catch`; ordinary indexing and parameter branches are allowed.
- Each model owns `amplitude_phase`: prepare coefficients once, then loop over
  one scalar amplitude/phase kernel. Use lazy piecewise branches; zero amplitude
  and phase outside support and preserve the shared polarization convention.
- Preserve PhenomD's exclusive edge `f < Δf * floor(min(0.2 / M, f_max) / Δf)`
  (`M` in seconds), and PhenomXAS's inclusive cutoff at `0.3 / M_sec`.
- Preserve direct component-mass differences, regular near-zero-spin ISCO evaluation,
  and normalized intermediate-amplitude coordinates. Use pivoted StaticArrays
  collocation solves and differentiate both matrix and RHS.
- `ext/FDEnzymeExt.jl` (reverse rule for `xas_solve`) and `ext/FDReactantExt/`
  (traced replacements, including a pivoted elimination for `xas_solve`) mirror
  `src`. Keep them in sync with `xas_solve`, the `*_sample`/`*_amplitude_phase`
  split, `xas_isco`, `xas_peak_shift`, `planck_taper` and `nrtidalv3_grid_phase`.
- Default `Pkg.test()` runs LAL reference checks when libraries are available and
  warns and skips them locally when they are missing. CI and explicit
  `just test-reference-waveforms` require configured LAL libraries. Run
  `just test-integration-waveforms` for ForwardDiff/Mooncake/Enzyme acceptance, and
  `just test-reactant-waveforms` for the optional Reactant suite (not in CI).

See the [README](README.md) for model details; use the
[testing guide](../../README.md#development-and-tests) for current reference-suite setup.
