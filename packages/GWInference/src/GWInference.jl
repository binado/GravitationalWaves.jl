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
`FrequencySeries`). On evaluation the model output must have the size of `data`, and a
`FrequencySeries` output must match the spacing and channel names of `metric`. If `data` is also a
`FrequencySeries`, their frequencies and epochs must agree too. Plain arrays are
trusted: only their size is checked, and they are matched by position.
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

# The size check comes first: `check_shape` accepts a vector and an `(nf, 1)` matrix alike.
function _checked_signal(ℓ::GaussianLikelihood, θ)
    h = signal(ℓ, θ)
    size(h) == size(ℓ.data) ||
        throw(DimensionMismatch(
            "model output has size $(size(h)) but data has size $(size(ℓ.data))",
        ))
    check_shape(h, ℓ.metric)
    return h
end

"""Return observed minus predicted detector strains at θ. Not exported; call as `GWInference.residual`."""
residual(ℓ::GaussianLikelihood, θ) = _subtract(ℓ.data, _checked_signal(ℓ, θ))

_subtract(d, h) = d .- h
_subtract(d::FrequencySeries, h::FrequencySeries) = d .- h
_subtract(d::FrequencySeries, h) = parent(d) .- h
_subtract(d, h::FrequencySeries) = d .- parent(h)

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
