"""Fixed-noise Gaussian likelihoods and expected Fisher information."""
module GWInference

import DimensionalData as DD
using DifferentiationInterface: AutoForwardDiff, jacobian
# fatou-ignore unused-import: loads ForwardDiff so DifferentiationInterface's AutoForwardDiff backend is available
import ForwardDiff
using GWMatchedFiltering: NoiseMetric, check_shape, whiten
import GWMatchedFiltering: log_likelihood_ratio
using GWSeries: FrequencySeries
using LinearAlgebra: Symmetric

export GaussianLikelihood, log_likelihood_ratio, fisher

"""
    GaussianLikelihood(model, data, metric)

Callable fixed-PSD Gaussian log likelihood ratio relative to noise alone.
`model` is any callable `θ -> strain` returning a complex strain vector, a
`(frequency, channel)` matrix, or a `GWSeries.FrequencySeries`. `data` is checked against
`metric` on construction (including frequency spacing and channel names when `data` is a
`FrequencySeries`), and the model output is checked on evaluation.
The noise metric and observations are held fixed during differentiation.
"""
struct GaussianLikelihood{M, D, N <: NoiseMetric}
    model::M
    data::D
    metric::N
    function GaussianLikelihood(model, data, metric::NoiseMetric)
        check_shape(data, metric)
        return new{typeof(model), typeof(data), typeof(metric)}(model, data, metric)
    end
end

_strain_values(x) = x
_strain_values(x::FrequencySeries) = parent(x)

"""Return the predicted detector strains at θ. Not exported; call as `GWInference.signal`."""
signal(ℓ::GaussianLikelihood, θ) = ℓ.model(θ)

"""Return observed minus predicted detector strains at θ. Not exported; call as `GWInference.residual`."""
function residual(ℓ::GaussianLikelihood, θ)
    h = signal(ℓ, θ)
    if h isa FrequencySeries && ℓ.data isa FrequencySeries
        return ℓ.data .- h
    end
    return _strain_values(ℓ.data) .- _strain_values(h)
end

function log_likelihood_ratio(ℓ::GaussianLikelihood, θ)
    h = signal(ℓ, θ)
    size(h) == size(ℓ.data) ||
        throw(DimensionMismatch(
            "model output has size $(size(h)) but data has size $(size(ℓ.data))",
        ))
    if h isa FrequencySeries && ℓ.data isa FrequencySeries
        return log_likelihood_ratio(h, ℓ.data, ℓ.metric)
    end
    return log_likelihood_ratio(_strain_values(h), _strain_values(ℓ.data), ℓ.metric)
end
(ℓ::GaussianLikelihood)(θ) = log_likelihood_ratio(ℓ, θ)

function Base.show(io::IO, ::MIME"text/plain", ℓ::GaussianLikelihood)
    print(io, "GaussianLikelihood: data of size ", size(ℓ.data), ", df = ", ℓ.metric.df)
    print(io, "\n  model: ", typeof(ℓ.model))
    return nothing
end

include("fisher.jl")

end
