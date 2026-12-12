"""Frequency-domain detector signals, fixed-noise likelihoods and Fisher information."""
module GWInference

using AbstractWaveforms: hphc_fd
using DifferentiationInterface: AutoForwardDiff, jacobian
import ForwardDiff
using GWDetectors: project_fd
using GWMatchedFiltering: NoiseMetric, whiten
import GWMatchedFiltering: log_likelihood_ratio
using GWSeries: SpectralGrid, FrequencySeries, frequencies, epoch
using LinearAlgebra: Symmetric

export DetectorSignal, GaussianLikelihood, signal, residual, log_likelihood_ratio, fisher

"""
    DetectorSignal(generator, network, domain)
    DetectorSignal(generator, network, frequencies; epoch)

Generate polarizations once and project them in the order of the detector tuple
`network`. Supply a SpectralGrid, a FrequencySeries prototype, or a frequency
range with a GPS epoch. The same named tuple supplies waveform and sky parameters.
The result is a plain (frequency, detector) matrix, including for one detector.
"""
struct DetectorSignal{G, N, F, E}
    generator::G
    network::N
    frequencies::F
    epoch::E
end

DetectorSignal(g, network, f::AbstractRange; epoch) = DetectorSignal(g, network, f, epoch)
DetectorSignal(g, network, grid::SpectralGrid) = DetectorSignal(g, network, parent(grid), grid.epoch)
DetectorSignal(g, network, s::FrequencySeries) = DetectorSignal(g, network, frequencies(s), epoch(s))

function (model::DetectorSignal)(θ)
    f = model.frequencies
    pol = hphc_fd(f, θ, model.generator)
    strains = project_fd.(Ref(pol), Ref(θ), model.network; frequencies = f, epoch = model.epoch)
    return reduce(hcat, strains)
end

"""
    GaussianLikelihood(model, data, metric)

Callable fixed-PSD Gaussian log likelihood ratio relative to noise alone.
`model(θ)` and `data` must have matching shapes, frequency bins and channel order;
a `DimensionMismatch` is thrown on evaluation otherwise.
The noise metric and observations are held fixed during differentiation.
"""
struct GaussianLikelihood{M, D, N <: NoiseMetric}
    model::M
    data::D
    metric::N
end

"""Return the predicted detector strains at θ."""
signal(ℓ::GaussianLikelihood, θ) = ℓ.model(θ)

"""Return observed minus predicted detector strains at θ."""
residual(ℓ::GaussianLikelihood, θ) = ℓ.data .- signal(ℓ, θ)

function log_likelihood_ratio(ℓ::GaussianLikelihood, θ)
    h = signal(ℓ, θ)
    size(h) == size(ℓ.data) ||
        throw(DimensionMismatch("model output has size $(size(h)) but data has size $(size(ℓ.data))"))
    return log_likelihood_ratio(h, ℓ.data, ℓ.metric)
end
(ℓ::GaussianLikelihood)(θ) = log_likelihood_ratio(ℓ, θ)

include("fisher.jl")

end
