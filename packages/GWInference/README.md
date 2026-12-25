# GWInference

Fixed-noise Gaussian likelihoods (including Turing.jl integration) and expected Fisher information matrices for any callable signal model `θ -> strain` returning a complex strain vector, `(frequency, channel)` matrix, or `GWSeries.FrequencySeries`.

## Forecast and inject a signal

```julia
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

# Flat PSD of 1e-46 above 20 Hz, labelled by detector
metric = NoiseMetric((; H1 = _ -> 1.0e-46, L1 = _ -> 1.0e-46), f)
parameters = (:mass_1, :phase)
Γ = fisher(model, θ, metric; parameters)

data = model(θ)  # zero-noise injection (FrequencySeries with channels (:H1, :L1))
ℓ = GaussianLikelihood(model, data, metric)
ℓ(θ)                        # log-likelihood ratio: (h|d) - (h|h)/2
GWInference.signal(ℓ, θ)    # not exported
GWInference.residual(ℓ, θ)
fisher(ℓ, θ; parameters)
```

The same sample `θ` supplies the source to the waveform and the sky position and time to `project`, so it stays unchanged when you switch generators. A misspelled optional source key, such as `chi1`, is ignored like any other key.

Passing a `NamedTuple` network like `(; detectors.H1, detectors.L1)` to `project` produces a `FrequencySeries` whose channel names are checked against a `metric` with named channels, and against `data` when it is also a `FrequencySeries`. With plain arrays, supply data and PSD columns in the same order as the detectors. For a `FourierTransformed` time-domain generator, pass the FFT length in the model: `hphc(f, θ, generator; ntimes)`. See [GWMatchedFiltering](../GWMatchedFiltering) for whitening conventions.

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
