module TimeDomainWaveforms

using StaticArrays: @SMatrix, SMatrix, SVector
using LinearAlgebra: dot, lu
using GWSourceParameters:
    AlignedSpins,
    CBCParameters,
    MRSUN_SI,
    MTSUN_SI,
    NoTides,
    PC_SI,
    QuasiCircular,
    require,
    source_parameters
using AbstractWaveforms: FourierTransformed, HigherModesWaveformGenerator, hphc, hphc!
import AbstractWaveforms: FrequencyDomain, TimeDomain, domain
import AbstractWaveforms:
    approximant,
    is_differentiable,
    maximum_frequency,
    minimum_frequency,
    mode_angles,
    reference_frequency,
    spherical_modes,
    spin_support,
    waveform_parameters

export domain, TimeDomain, FrequencyDomain
export IMRPhenomT,
    IMRPhenomTHM,
    spherical_modes,
    hphc,
    hphc!,
    FourierTransformed,
    waveform_parameters

include("fits.jl")
include("remnant.jl")
include("phase.jl")
include("amplitude.jl")
include("higher_fits.jl")
include("higher_modes.jl")

"""
    IMRPhenomT(; minimum_frequency=20.0, reference_frequency=minimum_frequency)

Aligned-spin, quasi-circular black-hole waveform with the (2, ±2) modes.
Frequencies are in Hz. Evaluate with `hphc(t, params, g)` on increasing,
peak-relative times `t` in seconds, or `hphc(params, g; dt)` for the model's own duration.
The reference frequency fixes the orbital phase and must be at or below peak.
"""
struct IMRPhenomT <: HigherModesWaveformGenerator{TimeDomain}
    minimum_frequency::Float64
    reference_frequency::Float64
end

function IMRPhenomT(; minimum_frequency = 20.0, reference_frequency = minimum_frequency)
    0 < minimum_frequency <= reference_frequency ||
        throw(ArgumentError("expected 0 < minimum_frequency ≤ reference_frequency"))
    return IMRPhenomT(minimum_frequency, reference_frequency)
end
"""
    IMRPhenomTHM(; minimum_frequency=20.0, reference_frequency=minimum_frequency)

IMRPhenomT with the additional (2, ±1), (3, ±3), (4, ±4) and (5, ±5)
harmonics. The frequency settings and time origin refer to the (2,2) mode.
"""
struct IMRPhenomTHM <: HigherModesWaveformGenerator{TimeDomain}
    minimum_frequency::Float64
    reference_frequency::Float64
end

function IMRPhenomTHM(; kwargs...)
    g = IMRPhenomT(; kwargs...)
    return IMRPhenomTHM(g.minimum_frequency, g.reference_frequency)
end

const PhenomTGenerator = Union{IMRPhenomT, IMRPhenomTHM}
approximant(::IMRPhenomTHM) = "IMRPhenomTHM"
approximant(::IMRPhenomT) = "IMRPhenomT"
minimum_frequency(g::PhenomTGenerator) = g.minimum_frequency
maximum_frequency(::PhenomTGenerator) = nothing
reference_frequency(g::PhenomTGenerator) = g.reference_frequency
spin_support(::PhenomTGenerator) = :aligned
is_differentiable(::PhenomTGenerator) = true
mode_angles(p, ::PhenomTGenerator) = (p.theta_jn, pi / 2 - p.phase)

include("parameters.jl")

mode_labels(::IMRPhenomT) = ((2, 2), (2, -2))
mode_labels(::IMRPhenomTHM) = (
    (2, 2),
    (2, -2),
    (2, 1),
    (2, -1),
    (3, 3),
    (3, -3),
    (4, 4),
    (4, -4),
    (5, 5),
    (5, -5),
)

function spherical_modes(t::AbstractVector{<:Real}, params, g::PhenomTGenerator)
    return sample_modes(t, waveform_parameters(g, params))
end

function spherical_modes(params, g::PhenomTGenerator; dt)
    dt > 0 || throw(ArgumentError("expected positive dt"))
    p = waveform_parameters(g, params)
    m = p.model
    n = floor(Int, (500 - m.start) * m.seconds / dt)
    return sample_modes(range(m.start * m.seconds; step = dt, length = n), p)
end

function sample_modes(times, p)
    m = p.model
    labels = mode_labels(p.generator)
    modes = zeros(
        Complex{promote_type(typeof(m.scale), typeof(m.offset))},
        length(times),
        length(labels),
    )
    for i in eachindex(times)
        t = times[i] / m.seconds
        if m.start * m.seconds <= times[i] && t <= 500
            h = m.scale * amplitude(t, m.amp, m.ph) * cis(-(phase(t, m.ph) - m.offset))
            modes[i, 1] = h
            modes[i, 2] = conj(h)
        end
    end
    fill_harmonics!(modes, times, m, p.harmonics)
    return (; t = times, mode_indices = labels, modes)
end
end
