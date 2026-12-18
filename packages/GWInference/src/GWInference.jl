"""Frequency-domain detector signals, fixed-noise likelihoods and Fisher information."""
module GWInference

using AbstractWaveforms: FrequencyDomain, domain, hphc
import DimensionalData as DD
using DifferentiationInterface: AutoForwardDiff, jacobian
# fatou-ignore unused-import: loads ForwardDiff so DifferentiationInterface's AutoForwardDiff backend is available
import ForwardDiff
using GWDetectors: project_fd
using GWMatchedFiltering: NoiseMetric, check_shape, whiten
import GWMatchedFiltering: log_likelihood_ratio
using GWSeries:
    FrequencySeries,
    SpectralGrid,
    check_coordinate,
    check_same_frequency_grid,
    frequencies,
    frequency_spacing,
    reference_time,
    start_time,
    time_samples
using LinearAlgebra: Symmetric

export DetectorSignal, GaussianLikelihood, log_likelihood_ratio, fisher

"""
    DetectorSignal(generator, network, grid::SpectralGrid)
    DetectorSignal(generator, network, series::FrequencySeries)
    DetectorSignal(generator, network, frequencies; start_time, reference_time = 0.0)

Generate polarizations once and project them in the order of the detector tuple
`network`. The model stores one `SpectralGrid`: the grid itself, the grid of a
FrequencySeries prototype, or `SpectralGrid(frequencies; start = start_time, reference = reference_time)`
for a frequency range (absolute start `reference_time + start_time`). Polarizations are
evaluated on the frequencies with the recorded FFT length when available.
Wrap a time-domain generator in `FourierTransformed` for frequency output.
The same named tuple supplies waveform and sky parameters.
The result is a plain (frequency, detector) matrix, including for one detector.
`network` must be a non-empty tuple.
"""
struct DetectorSignal{G, N <: Tuple, S <: SpectralGrid}
    generator::G
    network::N
    grid::S
    function DetectorSignal(generator, network::Tuple, grid::SpectralGrid)
        isempty(network) &&
            throw(ArgumentError("network must contain at least one detector"))
        return new{typeof(generator), typeof(network), typeof(grid)}(
            generator,
            network,
            grid,
        )
    end
end

DetectorSignal(
    g,
    network::Tuple,
    f::AbstractRange;
    start_time,
    reference_time = 0.0,
    time_samples = nothing,
) = DetectorSignal(
    g,
    network,
    SpectralGrid(f; start = start_time, reference = reference_time, time_samples),
)
DetectorSignal(g, network::Tuple, s::FrequencySeries) = DetectorSignal(
    g,
    network,
    SpectralGrid(
        frequencies(s);
        start = start_time(s),
        reference = reference_time(s),
        time_samples = time_samples(s),
    ),
)

function (model::DetectorSignal)(θ)
    grid = model.grid
    domain(model.generator) == FrequencyDomain ||
        throw(ArgumentError(
            "DetectorSignal needs frequency output. Wrap a time-domain generator in FourierTransformed.",
        ))
    pol = parent(hphc(parent(grid), θ, model.generator; time_samples = time_samples(grid)))
    strains = project_fd.(
        Ref(pol),
        Ref(θ),
        model.network;
        frequencies = parent(grid),
        start_time = start_time(grid),
        reference_time = reference_time(grid),
    )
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
function GaussianLikelihood(
    model::DetectorSignal,
    data::FrequencySeries,
    metric::NoiseMetric,
)
    grid = model.grid
    check_same_frequency_grid(parent(grid), frequencies(data))
    df = frequency_spacing(data)
    check_coordinate(df, metric.df, df, "frequency spacings")
    # Subtract the references first: summing GPS-scale references with relative starts would round away the offset the phases keep.
    check_coordinate(
        (reference_time(grid) - reference_time(data)) + start_time(grid),
        start_time(data),
        inv(2 * max(df, last(frequencies(data)))),
        "epochs",
    )
    return GaussianLikelihood(model, parent(data), metric)
end

"""Return the predicted detector strains at θ. Not exported; call as `GWInference.signal`."""
signal(ℓ::GaussianLikelihood, θ) = ℓ.model(θ)

"""Return observed minus predicted detector strains at θ. Not exported; call as `GWInference.residual`."""
residual(ℓ::GaussianLikelihood, θ) = ℓ.data .- signal(ℓ, θ)

function log_likelihood_ratio(ℓ::GaussianLikelihood, θ)
    h = signal(ℓ, θ)
    size(h) == size(ℓ.data) ||
        throw(DimensionMismatch(
            "model output has size $(size(h)) but data has size $(size(ℓ.data))",
        ))
    return log_likelihood_ratio(h, ℓ.data, ℓ.metric)
end
(ℓ::GaussianLikelihood)(θ) = log_likelihood_ratio(ℓ, θ)

function Base.show(io::IO, ::MIME"text/plain", model::DetectorSignal)
    f = parent(model.grid)
    print(
        io,
        "DetectorSignal: ",
        length(model.network),
        " detector(s), ",
        length(f),
        " frequency bins",
    )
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
