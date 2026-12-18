# GWInference

Build a detector signal once and use it for both Bayesian inference and Fisher forecasts.
Any callable returning a complex strain vector or a (frequency, detector) matrix works.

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

# Illustrative flat amplitude spectral density of 1e-23 above 20 Hz.
W = [f >= 20 ? 1.0e23 : 0.0 for f in grid, _ in 1:2]
metric = NoiseMetric(W, step(grid))
parameters = (:mass_1, :phase)
Γ = fisher(model, θ, metric; parameters)

data = model(θ)  # zero-noise injection
ℓ = GaussianLikelihood(model, data, metric)
ℓ(θ)
GWInference.signal(ℓ, θ)    # not exported
GWInference.residual(ℓ, θ)
fisher(ℓ, θ; parameters)
```

`DetectorSignal` projects the same polarizations into every detector in tuple order.
`network` must be a non-empty tuple. Use matching columns in the data and whitening factor, including a one-column
matrix for a one-detector tuple. The model stores one `SpectralGrid`: the grid you pass,
the grid of a FrequencySeries prototype (frequencies, `start_time`, `reference_time` and
`time_samples`; its samples are ignored), or one built from a frequency range with
`start_time` and `reference_time`. A time-domain model wrapped in `FourierTransformed`
needs the FFT length: the grid or prototype must record `time_samples`, or pass it
with a frequency range. Pass a `FrequencySeries` directly as observations to
`GaussianLikelihood` with a `DetectorSignal` model to check the frequency range,
epoch and metric spacing before evaluation. Detector tuples are anonymous, so
the caller still supplies columns in network order. See
[GWMatchedFiltering](../GWMatchedFiltering) for the whitening conventions,
including correlated channels and inactive bins.

The callable returns the Gaussian log likelihood ratio relative to noise alone,
`(h|d) - (h|h)/2`. The omitted term is constant for fixed data and PSD.
Absolute log evidence and fitting a variable noise spectrum require additional terms.

## Turing

Install Turing in the analysis environment. The sampler owns the prior and
parameter constraints. Here two sampled fields override the injection values.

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

The result is a `DimensionalData.DimArray` wrapping a `Symmetric` matrix. Its `:row`
and `:column` dimensions are labelled by `parameters`, which defaults to all keys of
the named tuple; select with `Γ[row = At(:mass_1), column = At(:phase)]` and use
`parent(Γ)` for the plain matrix. Select continuous real scalar parameters. To change
coordinates, pass a composed model such as `model ∘ to_component_masses`.

The calculation stacks real and imaginary parts of the whitened strain,
forms their dense Jacobian `J`, and returns `4Δf JᵀJ`. Memory scales with the
number of bins, detectors and selected parameters multiplied together.
This is expected information for fixed noise. It excludes prior curvature
and equals the negative log-likelihood Hessian at a zero-noise injection.

ForwardDiff is the default. For a generator without dual number support,
load FiniteDiff and DifferentiationInterface and pass `backend = AutoFiniteDiff()`.
Choose a smooth parameter region for either method.

From the repository root, run `just test-pkg GWInference` for analytic checks
and `just test-integration-inference` for Turing and detector network tests.
