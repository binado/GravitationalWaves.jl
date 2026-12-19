const XP_PARAMETERS_DOC = """
Frequencies are in Hz. `reference_frequency = 0` selects `minimum_frequency`, and
`maximum_frequency = nothing` uses the last grid point. The constructor requires finite
frequencies with `0 < minimum_frequency < maximum_frequency` and `reference_frequency ≥ 0`.

Parameters are a `NamedTuple` or a quasi-circular, tide-free `CBCParameters`, with
detector-frame masses in solar masses and angles in radians. Required: `mass_1` and `mass_2`
(or another mass parameterization) with `mass_1 ≥ mass_2` and a mass ratio of at most 1000,
`luminosity_distance` in Mpc, `theta_jn` and `phase`. Optional, defaulting to zero: the
dimensionless spin magnitudes `a_1` and `a_2` (at most 1), the tilts `tilt_1` and `tilt_2`, and
the azimuths `phi_jl` and `phi_12`, all defined at the reference frequency. Aligned spins
(tilts of 0 or π) are accepted.

`hphc(FrequencyDomain, f, params, generator)` returns the `+` and `×` polarizations as the two columns of a
complex matrix. The strain is zero outside `[minimum_frequency, min(maximum_frequency, cutoff)]`,
where `cutoff = 0.3 / M_sec`, or `0.33 / M_sec` when the mass-weighted aligned spin component
`(mass_1 s1z + mass_2 s2z) / M` exceeds 0.99, as in LALSimulation. A grid that does not overlap
this band gives zeros without an error.

Like the other generators, `hphc` and `hphc!` trust their input: call
[`validate_parameters`](@ref) on the host first. Without it, a negative distance flips the
sign of the strain, spin magnitudes above 1 are clipped in the final spin, and mass ratios beyond
the calibration range run through the fits unchecked. Only ForwardDiff differentiation is
supported. Gradients at aligned spins, zero spins and equal masses are finite: where a
derivative is singular (the spin tilt at 0 or π, the odd-`m` modes at equal mass and equal spin) the
branch taken has zero derivative.
"""

"""
    IMRPhenomXP(; reference_frequency=50.0, minimum_frequency=20.0, maximum_frequency=nothing)

Precessing black-hole binary with the co-precessing quadrupole only, ported from
LALSimulation's `IMRPhenomXP` (multiple-scale-analysis angles, `PrecVersion` 223).

$(XP_PARAMETERS_DOC)
"""
struct IMRPhenomXP <: AbstractWaveformGenerator
    reference_frequency::Float64
    minimum_frequency::Float64
    maximum_frequency::Union{Nothing, Float64}
end

"""
    IMRPhenomXPHM(; reference_frequency=50.0, minimum_frequency=20.0, maximum_frequency=nothing)

Precessing black-hole binary with the (2,1), (2,2), (3,2), (3,3) and (4,4)
co-precessing modes, ported from LALSimulation's `IMRPhenomXPHM` without multibanding.
It takes the same parameters and grids as [`IMRPhenomXP`](@ref).

$(XP_PARAMETERS_DOC)
"""
struct IMRPhenomXPHM <: AbstractWaveformGenerator
    reference_frequency::Float64
    minimum_frequency::Float64
    maximum_frequency::Union{Nothing, Float64}
end

function check_xp_frequencies(reference_frequency, minimum_frequency, maximum_frequency)
    isfinite(reference_frequency) && reference_frequency >= 0 ||
        throw(ArgumentError(
            "reference_frequency must be finite and nonnegative, got $reference_frequency",
        ))
    isfinite(minimum_frequency) && minimum_frequency > 0 ||
        throw(ArgumentError(
            "minimum_frequency must be finite and positive, got $minimum_frequency",
        ))
    isnothing(maximum_frequency) ||
        isfinite(maximum_frequency) && maximum_frequency > minimum_frequency ||
        throw(ArgumentError(
            "maximum_frequency must be finite and above minimum_frequency, got $maximum_frequency",
        ))
    return nothing
end

for G in (:IMRPhenomXP, :IMRPhenomXPHM)
    @eval function $G(;
        reference_frequency::Real = 50.0,
        minimum_frequency::Real = 20.0,
        maximum_frequency::Union{Nothing, Real} = nothing,
    )
        check_xp_frequencies(reference_frequency, minimum_frequency, maximum_frequency)
        return $G(
            Float64(reference_frequency),
            Float64(minimum_frequency),
            maximum_or_nothing(maximum_frequency),
        )
    end
end

const XPGenerator = Union{IMRPhenomXP, IMRPhenomXPHM}
const XPParameters = Union{
    NamedTuple,
    CBCParameters{<:Number, <:Union{AlignedSpins, PrecessingSpins}, NoTides, QuasiCircular},
}
approximant(g::XPGenerator) = string(nameof(typeof(g)))
reference_frequency(g::XPGenerator) = g.reference_frequency
minimum_frequency(g::XPGenerator) = g.minimum_frequency
maximum_frequency(g::XPGenerator) = g.maximum_frequency
spin_support(::XPGenerator) = :precessing
domain(::XPGenerator) = FrequencyDomain
# ForwardDiff only. Mooncake, Enzyme and Reactant are not verified for the precessing models.
is_differentiable(::XPGenerator) = true

function xp_input_eltype(p::NamedTuple)
    base = float(promote_type(
        typeof(p.mass_1),
        typeof(p.mass_2),
        typeof(p.luminosity_distance),
        typeof(p.theta_jn),
        typeof(p.phase),
    ))
    z = zero(base)
    return promote_type(
        base,
        typeof(get(p, :a_1, z)),
        typeof(get(p, :a_2, z)),
        typeof(get(p, :tilt_1, z)),
        typeof(get(p, :tilt_2, z)),
        typeof(get(p, :phi_12, z)),
        typeof(get(p, :phi_jl, z)),
    )
end
xp_spin_eltype(s::AlignedSpins) = typeof(s.chi_1)
xp_spin_eltype(s::PrecessingSpins) = typeof(s.a_1)
xp_input_eltype(p::CBCParameters) = float(promote_type(
    typeof(p.mass_1),
    xp_spin_eltype(p.spins),
))

function prepare_parameters(params::NamedTuple, g::XPGenerator)
    p = convert_parameters(params, (:mass_1, :mass_2); check_consistency = false)
    T = xp_input_eltype(p)
    spins = spins_to_lal_frame(p, phenom_reference_frequency(g, g.minimum_frequency))
    _, kernel_p = promote_parameters((;
        p.mass_1,
        p.mass_2,
        p.luminosity_distance,
        p.phase,
        spins...,
    ))
    return T, promote_kernel_parameters(kernel_p)
end

function prepare_parameters(p::CBCParameters, g::XPGenerator)
    T = xp_input_eltype(p)
    _, kernel_p = prepare_parameters(
        NamedTuple(CBCParameters(p; spins = PrecessingSpins(p.spins))),
        g,
    )
    return T, kernel_p
end

"""
    validate_parameters(f, params, generator::Union{IMRPhenomXP, IMRPhenomXPHM})

Check the grid and binary parameters before waveform generation, throwing `ArgumentError`
and returning `nothing` otherwise. The grid must be one-based, finite, nonnegative and
increasing with at least two points. The generator's band must satisfy
`0 < minimum_frequency < maximum_frequency` and `reference_frequency ≥ 0`. All parameters
must be finite, with ordered component masses (`mass_1 ≥ mass_2 > 0`), a mass ratio of at
most 1000, a positive distance and spin magnitudes of at most 1. Both models accept
precessing or aligned spins, circular orbits and no tides, and a `NamedTuple` needs the
required keys listed in [`IMRPhenomXP`](@ref).
"""
function validate_parameters(
    f::AbstractRange{<:Real},
    p::Union{NamedTuple, CBCParameters},
    g::XPGenerator,
)
    Base.require_one_based_indexing(f)
    length(f) >= 2 || throw(ArgumentError("frequency grid needs at least two points"))
    isfinite(first(f)) && isfinite(last(f)) && first(f) >= 0 && step(f) > 0 ||
        throw(ArgumentError("frequency grid must be finite, nonnegative and increasing"))
    if p isa NamedTuple
        all(isfinite, values(p)) || throw(ArgumentError("parameters must be finite"))
        check_parameters(p, false; precessing = true)
    else
        p isa XPParameters ||
            throw(ArgumentError("expected quasi-circular parameters without tides"))
    end
    fmin, fmax = frequency_bounds(g, f)
    check_xp_frequencies(g.reference_frequency, fmin, fmax)
    _, s = prepare_parameters(p, g)
    all(isfinite, values(s)) || throw(ArgumentError("parameters must be finite"))
    s.mass_2 > 0 || throw(ArgumentError("mass_2 must be positive, got $(s.mass_2)"))
    s.mass_1 >= s.mass_2 ||
        throw(ArgumentError("expected mass_1 ≥ mass_2, got $(s.mass_1) and $(s.mass_2)"))
    s.mass_1 / s.mass_2 <= 1000 ||
        throw(ArgumentError("mass ratio must be at most 1000, got $(s.mass_1 / s.mass_2)"))
    s.luminosity_distance > 0 ||
        throw(ArgumentError(
            "luminosity_distance must be positive, got $(s.luminosity_distance)",
        ))
    max(s.s1x^2 + s.s1y^2 + s.s1z^2, s.s2x^2 + s.s2y^2 + s.s2z^2) <= 1 + 1.0e-12 ||
        throw(ArgumentError("spin magnitudes must be at most 1"))
    return nothing
end

hphc(
    ::Type{FrequencyDomain},
    f::AbstractRange{<:Real},
    p::XPParameters,
    g::XPGenerator,
) = _hphc_kernel(f, p, g)
hphc!(
    h::AbstractMatrix,
    ::Type{FrequencyDomain},
    f::AbstractRange{<:Real},
    p::XPParameters,
    g::XPGenerator,
) = _hphc_kernel!(h, f, p, g)

# `h` is zero on entry. Samples above the LAL cutoff `k.cutoff` stay zero.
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
