# Matched Filtering and Inference

## Noise metrics and inner products

`GWMatchedFiltering` accepts plain `(frequency, channel)` complex arrays (or vectors for one
channel) and `FrequencySeries`.

`NoiseMetric` accepts sampled one-sided PSDs `S` with a spacing `df`, callable PSDs with a
frequency range `f`, a `FrequencySeries` of PSDs, or `GaussianNoise` models. A `NamedTuple` of
PSDs or noise models also names the channels. The metric stores the whitening factor
`W = L⁻¹` (`L L† = S`) with zeros on inactive bins, labelled with the frequencies and channel
names it was given.

Labels are checked and plain arrays are trusted. A `FrequencySeries` must match the labels of the
metric, and two series must share one grid, start time and channel order. A plain array is matched
by position, also next to a `FrequencySeries`, so its alignment is up to you.

The layout of `W` is

- `(nf, nc)` real (`1 / √S`) for independent channels (`DiagonalFilter()`).
- `(nc, nc, nf)` lower triangular for correlated channels (`BlockFilter()`).

`dot(a, metric, b)` computes the complex inner product `⟨a, b⟩ = 4Δf Σₖ (W aₖ)† (W bₖ)`,
conjugating the first argument; `metric(a, b)` (or `inner(a, b, metric)`) returns its real part.

## Signal models, likelihoods, and Fisher forecasts

`GWInference` works with any callable `model(θ)` returning a complex strain vector, a
`(frequency, channel)` matrix, or a `GWSeries.FrequencySeries`. Wrapping your generator,
network, and grid in a small callable struct keeps top-level scripts free of non-`const`
global captures and lets you customize the forward model directly:

```@example inference
using GWInference, GWMatchedFiltering, GWDetectors, GWSeries, FrequencyDomainWaveforms

struct SignalModel{G, N, F, T}
    generator::G
    network::N
    frequencies::F
    start_time::T
end
function (m::SignalModel)(θ)
    return project(hphc(m.frequencies, θ, m.generator), θ, m.network; m.start_time)
end

f = 20.0:1.0:128.0
g = TaylorF2(; fmin = 20.0, fmax = 128.0)
network = (; detectors.H1, detectors.L1)
model = SignalModel(g, network, f, 1126259460.0)
θ = (;
    mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0,
    theta_jn = 0.4, phase = 1.3, ra = 1.2, dec = -0.4, psi = 0.7,
    geocent_time = 1126259462.25,
)

metric = NoiseMetric((; H1 = _ -> 1.0e-46, L1 = _ -> 1.0e-46), f)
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
