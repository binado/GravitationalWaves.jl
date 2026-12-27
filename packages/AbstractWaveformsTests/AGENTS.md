# AbstractWaveformsTests agent guidance

Shared contract, reference-generator, and gradient suites for `AbstractWaveforms` backends.

- Keep `src/contract.jl` lightweight enough for ordinary `Pkg.test()`. Heavy reference and AD suites belong in consumer packages' `:integration` / `:reference` test items.
- Contracts take the backend's source value through the required `source`; never add a source-physics dependency such as `GWSourceParameters`. Evaluate both `params` and `source` for every operation.
- Aligned fixtures and coordinates use signed `chi_1` and `chi_2`, never negative magnitudes. Check viewing-angle invariance for aligned sources only.
- Route every AD backend and finite-difference call through `DifferentiationInterface`, and preserve `ext/AbstractWaveformsTestsMooncakeExt.jl`'s non-differentiable handling of `FixedObjective`.
- Select `data/parameters.csv` rows by generator capability; never silently project precessing cases onto aligned-spin models.
- Keep grids, PSD metrics, windows, and model data outside differentiation.
- Do not add JET tests here: contract checks intentionally call method-less interface functions.
