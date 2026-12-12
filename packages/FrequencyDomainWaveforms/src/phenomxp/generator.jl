"""
    IMRPhenomXP(; reference_frequency=50.0, minimum_frequency=20.0, maximum_frequency=nothing)

Precessing black-hole binary with the co-precessing quadrupole. Frequencies are in Hz.
Use bilby spin angles and magnitudes at the reference frequency.
"""
Base.@kwdef struct IMRPhenomXP <: AbstractWaveformGenerator
    reference_frequency::Float64 = 50.0
    minimum_frequency::Float64 = 20.0
    maximum_frequency::Union{Nothing, Float64} = nothing
end

"""
    IMRPhenomXPHM(; reference_frequency=50.0, minimum_frequency=20.0, maximum_frequency=nothing)

Precessing black-hole binary with the (2,1), (2,2), (3,2), (3,3) and (4,4)
co-precessing modes. Uses the same parameters and Hz grid as IMRPhenomXP.
"""
Base.@kwdef struct IMRPhenomXPHM <: AbstractWaveformGenerator
    reference_frequency::Float64 = 50.0
    minimum_frequency::Float64 = 20.0
    maximum_frequency::Union{Nothing, Float64} = nothing
end

const XPGenerator = Union{IMRPhenomXP, IMRPhenomXPHM}
const XPParameters =
    Union{NamedTuple, CBCParameters{<:Number, <:Union{AlignedSpins, PrecessingSpins}, NoTides, QuasiCircular}}
approximant(g::XPGenerator) = string(nameof(typeof(g)))
reference_frequency(g::XPGenerator) = g.reference_frequency
minimum_frequency(g::XPGenerator) = g.minimum_frequency
maximum_frequency(g::XPGenerator) = g.maximum_frequency
spin_support(::XPGenerator) = :precessing
supports_frequency_domain(::XPGenerator) = true
is_differentiable(::XPGenerator) = true

function prepare_parameters(params::NamedTuple, g::XPGenerator)
    p = convert_parameters(params, (:mass_1, :mass_2); check_consistency = false)
    spins = spins_to_lal_frame(p, phenom_reference_frequency(g, g.minimum_frequency))
    return promote_parameters((; p.mass_1, p.mass_2, p.luminosity_distance, p.phase, spins...))
end

function prepare_parameters(p::CBCParameters, g::XPGenerator)
    return prepare_parameters(NamedTuple(CBCParameters(p; spins = PrecessingSpins(p.spins))), g)
end

"""
    validate_parameters(f, params, generator::Union{IMRPhenomXP, IMRPhenomXPHM})

Check the grid and binary parameters before waveform generation. Both models accept
precessing or aligned spins, ordered component masses, circular orbits and no tides.
"""
function validate_parameters(f::AbstractRange{Float64}, p::Union{NamedTuple, CBCParameters}, g::XPGenerator)
    Base.require_one_based_indexing(f)
    length(f) >= 2 && first(f) >= 0 && isfinite(last(f)) && step(f) > 0 ||
        throw(ArgumentError("invalid frequency grid"))
    if p isa NamedTuple
        check_parameters(p, false, true)
    else
        p isa XPParameters || throw(ArgumentError("expected quasi-circular parameters without tides"))
    end
    fmin, fmax = frequency_bounds(g, f)
    0 < fmin < fmax && g.reference_frequency >= 0 || throw(ArgumentError("invalid frequency bounds"))
    _, s = prepare_parameters(p, g)
    s.mass_1 >= s.mass_2 > 0 && s.mass_1 / s.mass_2 <= 1000 ||
        throw(ArgumentError("expected mass_1 ≥ mass_2 > 0 and mass ratio ≤ 1000"))
    s.luminosity_distance > 0 || throw(ArgumentError("distance must be positive"))
    max(s.s1x^2 + s.s1y^2 + s.s1z^2, s.s2x^2 + s.s2y^2 + s.s2z^2) <= 1 + 1.0e-12 ||
        throw(ArgumentError("spin magnitudes must be ≤ 1"))
    return nothing
end

hphc_fd(f::AbstractRange{Float64}, p::XPParameters, g::XPGenerator) = _hphc_fd(f, p, g)
hphc_fd!(h::AbstractMatrix, f::AbstractRange{Float64}, p::XPParameters, g::XPGenerator) =
    _hphc_fd!(h, f, p, g)

function write_polarizations!(h, f, p, g::XPGenerator)
    fmin, fmax = frequency_bounds(g, f)
    lo, hi = frequency_slice(f, fmin, fmin, fmax)
    lo > hi && return h
    k = xp_kernel(p, phenom_reference_frequency(g, fmin), g)
    for i in lo:hi
        f[i] > k.cutoff && break
        h[i, 1], h[i, 2] = xp_sample(k, f[i] * k.model.M_sec)
    end
    return h
end
