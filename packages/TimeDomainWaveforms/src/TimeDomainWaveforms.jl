module TimeDomainWaveforms

using StaticArrays: @SMatrix, SMatrix, SVector
using LinearAlgebra: dot, lu
using GWParameterConversion:
    AlignedSpins,
    CBCParameters,
    CBC_KEYS,
    MTSUN_SI,
    NoTides,
    PC_SI,
    QuasiCircular
using AbstractWaveforms: FourierTransformed, HigherModesWaveformGenerator, hphc!
import AbstractWaveforms: FrequencyDomain, TimeDomain, domain
import AbstractWaveforms:
    approximant,
    hphc,
    is_differentiable,
    maximum_frequency,
    minimum_frequency,
    mode_angles,
    reference_frequency,
    spherical_modes,
    spin_support,
    validate_parameters

export domain, TimeDomain, FrequencyDomain
export IMRPhenomT,
    IMRPhenomTHM,
    spherical_modes,
    hphc,
    hphc!,
    FourierTransformed,
    validate_parameters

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
struct IMRPhenomT <: HigherModesWaveformGenerator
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
struct IMRPhenomTHM <: HigherModesWaveformGenerator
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
domain(::PhenomTGenerator) = TimeDomain
spin_support(::PhenomTGenerator) = :aligned
is_differentiable(::PhenomTGenerator) = true
mode_angles(p, ::PhenomTGenerator) = (p.theta_jn, pi / 2 - p.phase)

const BBH = CBCParameters{<:Number, <:AlignedSpins, NoTides, QuasiCircular}
# Evaluation ignores keys that are not CBC parameters (sky position, arrival time), as the
# frequency-domain models do, so one named tuple can also drive detector projection.
# `validate_parameters` still rejects them.
binary(params::NamedTuple) = aligned_binary(CBCParameters(
    cbc_parameters(params);
    check_consistency = false,
))
binary(p::BBH) = p
strict_binary(params::NamedTuple) = aligned_binary(CBCParameters(
    params;
    check_consistency = false,
))
strict_binary(p::BBH) = p

cbc_parameters(params::NamedTuple) = NamedTuple{filter(in(CBC_KEYS), keys(params))}(params)

function aligned_binary(p::CBCParameters)
    p.tides isa NoTides || throw(ArgumentError("IMRPhenomT does not support tides"))
    return CBCParameters(p; spins = AlignedSpins(p.spins), orbit = QuasiCircular(p.orbit))
end

function validate_parameters(
    t::AbstractRange{<:Real},
    params::Union{NamedTuple, BBH},
    g::PhenomTGenerator,
)
    !isempty(t) && step(t) > 0 || throw(ArgumentError("expected increasing times"))
    p = strict_binary(params)
    p.mass_1 >= p.mass_2 > 0 && p.luminosity_distance > 0 ||
        throw(ArgumentError("expected ordered positive masses and positive distance"))
    max(abs(p.spins.chi_1), abs(p.spins.chi_2)) <= 1 ||
        throw(ArgumentError("spin magnitudes must not exceed one"))
    model(p, g)
    return nothing
end

function model(p, g)
    m1, m2 = p.mass_1, p.mass_2
    chi1, chi2 = p.spins.chi_1, p.spins.chi_2
    mass = m1 + m2
    seconds = mass * MTSUN_SI
    scale = mass * 1476.6250380501247 / (p.luminosity_distance * 1.0e6 * PC_SI)
    delta = (m1 - m2) / mass
    eta = (1 - delta^2) / 4
    S = (m1^2 * chi1 + m2^2 * chi2) / (m1^2 + m2^2)
    args = (eta, S, chi1 - chi2, delta)
    qnm = remnant(m1, m2, chi1, chi2)
    ph = phase_model(args, chi1, chi2, qnm)
    amp = amplitude_model(args, chi1, chi2, qnm, ph)
    start = time_at_frequency(2pi * seconds * g.minimum_frequency, ph)
    ref = g.reference_frequency == g.minimum_frequency ?
        start :
        time_at_frequency(2pi * seconds * g.reference_frequency, ph)
    return (;
        args,
        chi1,
        chi2,
        qnm,
        seconds,
        scale,
        ph,
        amp,
        start,
        offset = phase(ref, ph),
    )
end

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

spherical_modes(
    t::AbstractVector{<:Real},
    params::Union{NamedTuple, BBH},
    g::PhenomTGenerator,
) = sample_modes(t, model(binary(params), g), g)

function spherical_modes(params::Union{NamedTuple, BBH}, g::PhenomTGenerator; dt)
    dt > 0 || throw(ArgumentError("expected positive dt"))
    m = model(binary(params), g)
    n = floor(Int, (500 - m.start) * m.seconds / dt)
    return sample_modes(range(m.start * m.seconds; step = dt, length = n), m, g)
end

function sample_modes(times, m, g)
    labels = mode_labels(g)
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
    if g isa IMRPhenomTHM
        for j in 3:2:length(labels)
            l, k = labels[j]
            fill_harmonic!(modes, j, times, m, l, Val(k))
        end
    end
    return (; t = times, mode_indices = labels, modes)
end

hphc(::Type{TimeDomain}, t::AbstractVector{<:Real}, p::BBH, g::PhenomTGenerator) = hphc(
    TimeDomain,
    t,
    NamedTuple(p),
    g,
)
hphc(p::BBH, g::PhenomTGenerator; kwargs...) = hphc(NamedTuple(p), g; kwargs...)
end
