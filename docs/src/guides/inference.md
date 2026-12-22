# Matched Filtering and Inference

## Noise metrics and inner products

`GWMatchedFiltering` operates on plain `(frequency, channel)` complex arrays (or vectors
for one channel) using a whitening factor `W = L⁻¹` (`L L† = S`) with zeros on inactive
bins:

- `(nf, nc)` real (`1 / √S`) for independent channels (`DiagonalFilter()`).
- `(nc, nc, nf)` lower triangular for correlated channels (`BlockFilter()`).

The inner product is `⟨a, b⟩ = 4Δf Σₖ (W aₖ)† (W bₖ)`, conjugating the first argument.

## Detector signals, likelihoods, and Fisher forecasts

`GWInference` wraps a waveform generator, detector tuple, and `SpectralGrid` into a single
callable reused for both Bayesian inference and Fisher forecasts:

```@example inference
using GWInference, GWMatchedFiltering, GWDetectors, GWSeries, FrequencyDomainWaveforms

grid = SpectralGrid(1.0, 129, 1126259460.0, nothing)
g = TaylorF2(; minimum_frequency = 20.0, maximum_frequency = 128.0)
model = DetectorSignal(g, (detectors.H1, detectors.L1), grid)
θ = (;
    mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0,
    theta_jn = 0.4, phase = 1.3, ra = 1.2, dec = -0.4, psi = 0.7,
    geocent_time = 1126259462.25,
)

W = [f >= 20 ? 1.0e23 : 0.0 for f in grid, _ in 1:2]
metric = NoiseMetric(W, step(grid))
data = model(θ)
ℓ = GaussianLikelihood(model, data, metric)
Γ = fisher(ℓ, θ; parameters = (:mass_1, :phase))
(; logL = ℓ(θ), fisher_matrix = parent(Γ))
```

`fisher` returns a `DimArray` wrapping a `Symmetric` matrix with `:row` and `:column`
labelled by `parameters`. ForwardDiff is the default; for generators without dual-number
support, load `FiniteDiff` and `DifferentiationInterface` and pass `backend = AutoFiniteDiff()`.

## Sampling with Turing

Install `Turing` in your analysis environment and pass the likelihood via `@addlogprob!`:

```julia
using Turing

@model function binary(likelihood, fixed)
    mass_1 ~ Uniform(30, 45)
    phase ~ Uniform(0, 2π)
    @addlogprob! likelihood((; fixed..., mass_1, phase))
end

chain = sample(binary(ℓ, θ), NUTS(), 1000)
```
