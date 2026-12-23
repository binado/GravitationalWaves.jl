# GWInference

Build a multi-detector signal model once and reuse it for Bayesian inference (including Turing.jl) and Fisher matrix forecasts. Any callable returning a complex strain vector or `(frequency, detector)` matrix works.

## Forecast and inject a signal

```julia
using GWInference, GWMatchedFiltering, GWDetectors, GWSeries, FrequencyDomainWaveforms

grid = SpectralGrid(1.0, 129, 1126259460.0, nothing)
g = TaylorF2(; minimum_frequency = 20.0, maximum_frequency = 128.0)
model = DetectorSignal(g, (detectors.H1, detectors.L1), grid)
θ = (;
    mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0,
    theta_jn = 0.4, phase = 1.3, ra = 1.2, dec = -0.4, psi = 0.7,
    geocent_time = 1126259462.25,
)

# Flat ASD of 1e-23 above 20 Hz
W = [f >= 20 ? 1.0e23 : 0.0 for f in grid, _ in 1:2]
metric = NoiseMetric(W, step(grid))
parameters = (:mass_1, :phase)
Γ = fisher(model, θ, metric; parameters)

data = model(θ)  # zero-noise injection
ℓ = GaussianLikelihood(model, data, metric)
ℓ(θ)                        # log-likelihood ratio: (h|d) - (h|h)/2
GWInference.signal(ℓ, θ)    # not exported
GWInference.residual(ℓ, θ)
fisher(ℓ, θ; parameters)
```

The same sample `θ` supplies the source to the waveform and the sky position and time to the projection, so it stays unchanged when you switch generators. A misspelled optional source key, such as `chi1`, is ignored like any other key.

`DetectorSignal` projects into every detector in tuple order; supply data and whitening columns in the same order. For a `FourierTransformed` time-domain model, pass `time_samples` (either on the `SpectralGrid` / `FrequencySeries` prototype or as a keyword). See [GWMatchedFiltering](../GWMatchedFiltering) for whitening conventions.

## Turing

Install `Turing` in your analysis environment:

```julia
using Turing

@model function binary(likelihood, fixed)
    mass_1 ~ Uniform(30, 45)
    phase ~ Uniform(0, 2π)
    @addlogprob! likelihood((; fixed..., mass_1, phase))
end

chain = sample(binary(ℓ, θ), NUTS(), 1000)
```

## Fisher information

`fisher` returns a `DimArray` wrapping a `Symmetric` matrix with `:row` and `:column` labelled by `parameters` (defaults to all keys of `θ`). Select entries with `Γ[row = At(:mass_1), column = At(:phase)]` or unwrap with `parent(Γ)`. To change coordinates, pass a composed model such as `model ∘ add_source`, where `add_source` adds the source in bilby's names to the sample (see [Parameters and Coordinates](../../docs/src/guides/parameters.md#Custom-conventions)).

ForwardDiff is the default; for generators without dual-number support, load `FiniteDiff` and `DifferentiationInterface` and pass `backend = AutoFiniteDiff()`.

## Tests

From the repository root:

```sh
just test-pkg GWInference
just test-integration-inference
```

## License

MIT; see [LICENSE](LICENSE).
