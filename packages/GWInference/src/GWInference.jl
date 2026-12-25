"""Fixed-noise Gaussian likelihoods and expected Fisher information."""
module GWInference

using DifferentiationInterface: AutoForwardDiff, jacobian
# fatou-ignore unused-import: loads ForwardDiff so DifferentiationInterface's AutoForwardDiff backend is available
import ForwardDiff
using GWMatchedFiltering: NoiseMetric, check_shape, whiten
import GWMatchedFiltering: log_likelihood_ratio
using LinearAlgebra: Symmetric

export GaussianLikelihood, log_likelihood_ratio, fisher

"""
    GaussianLikelihood(model, data, metric)

Callable fixed-PSD Gaussian log likelihood ratio relative to noise alone.
`model` is any callable `θ -> strain` returning a complex strain vector or a
`(frequency, channel)` matrix. The shape of `data` is checked against `metric` on construction,
and the model output must have the size of `data`. Arrays are matched by position: `model`, `data`
and `metric` must share their frequencies, channel order and start time.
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

"""Return the predicted detector strains at θ. Not exported; call as `GWInference.signal`."""
signal(ℓ::GaussianLikelihood, θ) = ℓ.model(θ)

function _checked_signal(ℓ::GaussianLikelihood, θ)
    h = signal(ℓ, θ)
    size(h) == size(ℓ.data) ||
        throw(DimensionMismatch(
            "model output has size $(size(h)) but data has size $(size(ℓ.data))",
        ))
    return h
end

"""Return observed minus predicted detector strains at θ. Not exported; call as `GWInference.residual`."""
residual(ℓ::GaussianLikelihood, θ) = ℓ.data .- _checked_signal(ℓ, θ)

function log_likelihood_ratio(ℓ::GaussianLikelihood, θ)
    return log_likelihood_ratio(_checked_signal(ℓ, θ), ℓ.data, ℓ.metric)
end
(ℓ::GaussianLikelihood)(θ) = log_likelihood_ratio(ℓ, θ)

function Base.show(io::IO, ::MIME"text/plain", ℓ::GaussianLikelihood)
    print(io, "GaussianLikelihood: data of size ", size(ℓ.data), ", df = ", ℓ.metric.df)
    print(io, "\n  model: ", typeof(ℓ.model))
    return nothing
end

include("fisher.jl")

end
