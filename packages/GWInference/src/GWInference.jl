"""Frequency-domain detector signals, fixed-noise likelihoods and Fisher information."""
module GWInference

using AbstractWaveforms: hphc_fd
import DimensionalData as DD
using DifferentiationInterface: AutoForwardDiff, jacobian
import ForwardDiff
using GWDetectors: project_fd
using GWMatchedFiltering: NoiseMetric, check_shape, whiten
import GWMatchedFiltering: log_likelihood_ratio
using GWSeries: SpectralGrid, FrequencySeries, frequencies, start_time, reference_time, frequency_spacing, check_same_frequency_grid, check_coordinate
using LinearAlgebra: Symmetric

export DetectorSignal, GaussianLikelihood, log_likelihood_ratio, fisher

"""
    DetectorSignal(generator, network, domain)
    DetectorSignal(generator, network, frequencies; start_time, reference_time = 0.0)

Generate polarizations once and project them in the order of the detector tuple
`network`. Supply a SpectralGrid, a FrequencySeries prototype, or a frequency
range with a destination `start_time` and `reference_time` (absolute start `reference_time + start_time`). The same named tuple supplies waveform and sky parameters.
The result is a plain (frequency, detector) matrix, including for one detector.
`network` must be a non-empty tuple.
"""
struct DetectorSignal{G, N <: Tuple, F, S, R}
    generator::G
    network::N
    frequencies::F
    start_time::S
    reference_time::R
    function DetectorSignal(generator, network::Tuple, frequencies, start_time, reference_time)
        isempty(network) && throw(ArgumentError("network must contain at least one detector"))
        return new{typeof(generator), typeof(network), typeof(frequencies), typeof(start_time), typeof(reference_time)}(generator, network, frequencies, start_time, reference_time)
    end
end

DetectorSignal(g, network, f::AbstractRange; start_time, reference_time = 0.0) = DetectorSignal(g, network, f, start_time, reference_time)
DetectorSignal(g, network, grid::SpectralGrid) = DetectorSignal(g, network, parent(grid), start_time(grid), reference_time(grid))
DetectorSignal(g, network, s::FrequencySeries) = DetectorSignal(g, network, frequencies(s), start_time(s), reference_time(s))

function (model::DetectorSignal)(θ)
    f = model.frequencies
    pol = hphc_fd(f, θ, model.generator)
    strains = project_fd.(Ref(pol), Ref(θ), model.network; frequencies = f, start_time = model.start_time, reference_time = model.reference_time)
    return reduce(hcat, strains)
end

"""
    GaussianLikelihood(model, data, metric)

Callable fixed-PSD Gaussian log likelihood ratio relative to noise alone.
`model(θ)` and `data` must have matching shapes, frequency bins and channel order;
the data are checked against the metric on construction and the model output on evaluation,
and a `DimensionMismatch` is thrown on a mismatch.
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

# Compare labelled observations once, before repeated raw-array evaluations.
function GaussianLikelihood(model::DetectorSignal, data::FrequencySeries, metric::NoiseMetric)
    check_same_frequency_grid(model.frequencies, frequencies(data))
    df = frequency_spacing(data)
    check_coordinate(df, metric.df, df, "frequency spacings")
    # Subtract the references first: summing GPS-scale references with relative starts would round away the offset the phases keep.
    check_coordinate((model.reference_time - reference_time(data)) + model.start_time, start_time(data), inv(2 * max(df, last(frequencies(data)))), "epochs")
    return GaussianLikelihood(model, parent(data), metric)
end

"""Return the predicted detector strains at θ. Not exported; call as `GWInference.signal`."""
signal(ℓ::GaussianLikelihood, θ) = ℓ.model(θ)

"""Return observed minus predicted detector strains at θ. Not exported; call as `GWInference.residual`."""
residual(ℓ::GaussianLikelihood, θ) = ℓ.data .- signal(ℓ, θ)

function log_likelihood_ratio(ℓ::GaussianLikelihood, θ)
    h = signal(ℓ, θ)
    size(h) == size(ℓ.data) ||
        throw(DimensionMismatch("model output has size $(size(h)) but data has size $(size(ℓ.data))"))
    return log_likelihood_ratio(h, ℓ.data, ℓ.metric)
end
(ℓ::GaussianLikelihood)(θ) = log_likelihood_ratio(ℓ, θ)

function Base.show(io::IO, ::MIME"text/plain", model::DetectorSignal)
    f = model.frequencies
    print(io, "DetectorSignal: ", length(model.network), " detector(s), ", length(f), " frequency bins")
    isempty(f) || print(io, " (", first(f), " to ", last(f), " Hz)")
    print(io, "\n  generator: ", typeof(model.generator))
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", ℓ::GaussianLikelihood)
    print(io, "GaussianLikelihood: data of size ", size(ℓ.data), ", df = ", ℓ.metric.df)
    print(io, "\n  model: ", typeof(ℓ.model))
    return nothing
end

include("fisher.jl")

end
