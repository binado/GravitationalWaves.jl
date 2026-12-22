# AbstractWaveformsTests agent guidance

Shared contract, reference-generator, and gradient suites for `AbstractWaveforms` backends.

- Keep `src/contract.jl` lightweight enough for ordinary `Pkg.test()`. Heavy reference and AD suites belong in consumer packages' `:integration` / `:reference` test items.
- Route every AD backend and finite-difference call through `DifferentiationInterface`, and preserve `ext/AbstractWaveformsTestsMooncakeExt.jl`'s non-differentiable handling of `FixedObjective`.
- Select `data/parameters.csv` rows by generator capability; never silently project precessing cases onto aligned-spin models.
- Keep grids, PSD metrics, windows, and model data outside differentiation.
- Do not add JET tests here: contract checks intentionally call method-less interface functions.
