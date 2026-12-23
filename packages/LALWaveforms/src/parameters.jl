# Everything a LAL call takes from the source, in the order and units of the `ccall` signatures:
# masses in kilograms, distance in metres, spins as Cartesian components in the LAL frame at the
# generator's reference frequency.
struct PreparedParameters{G <: LALWaveformGenerator}
    generator::G
    mass_1::Float64
    mass_2::Float64
    s1x::Float64
    s1y::Float64
    s1z::Float64
    s2x::Float64
    s2y::Float64
    s2z::Float64
    luminosity_distance::Float64
    iota::Float64
    phase::Float64
    eccentricity::Float64
    lambda_1::Float64
    lambda_2::Float64
end

"""
    waveform_parameters(generator::LALWaveformGenerator, params)

Check `params` and convert them to the `Float64` arguments of the LAL calls, including the spin
frame at the generator's reference frequency. `params` is a `NamedTuple` with bilby's names and
units, from which `GWSourceParameters.source_parameters` selects the source keys, or a
`CBCParameters`. `AlignedSpins` are widened to bilby's magnitudes and tilts (`a = |chi|`,
`tilt = π` for negative `chi`).

Throws `ArgumentError` before any waveform or spin-frame call for masses or a distance that are
not finite and positive as `Float64`, for in-plane spins when [`spin_support`](@ref) is
`:aligned`, and for any spin when it is `:none`. LAL itself decides on tides and eccentricity when
the waveform is evaluated, and on the precessing spin frame here, with a [`LALError`](@ref).

A prepared value is returned unchanged by the generator that made it and is an `ArgumentError`
for any other.
"""
function waveform_parameters(g::LALWaveformGenerator, params::NamedTuple)
    return waveform_parameters(g, source_parameters(params))
end

function waveform_parameters(g::LALWaveformGenerator, source::CBCParameters)
    widened = CBCParameters(source; spins = PrecessingSpins(source.spins))
    p = map(Float64, NamedTuple(widened))
    mass_1 = p.mass_1 * MSUN_SI
    mass_2 = p.mass_2 * MSUN_SI
    luminosity_distance = p.luminosity_distance * 1.0e6 * PC_SI
    require_representable(:mass_1, mass_1)
    require_representable(:mass_2, mass_2)
    require_representable(:luminosity_distance, luminosity_distance)
    check_spin_support(g, p)
    spins = bilby_to_lalsimulation_spins(p, g.reference_frequency)
    return PreparedParameters(
        g,
        mass_1,
        mass_2,
        spins.s1x,
        spins.s1y,
        spins.s1z,
        spins.s2x,
        spins.s2y,
        spins.s2z,
        luminosity_distance,
        spins.iota,
        p.phase,
        get(p, :eccentricity, 0.0),
        get(p, :lambda_1, 0.0),
        get(p, :lambda_2, 0.0),
    )
end

function waveform_parameters(g::LALWaveformGenerator, p::PreparedParameters)
    require(
        p.generator === g,
        "parameters were prepared for another generator; prepare them again from the source",
    )
    return p
end

# A checked source can still overflow in `Float64` SI units. LAL can crash on invalid masses.
function require_representable(name, value)
    return require(
        isfinite(value) & (value > 0),
        "`$name` must be finite and positive as Float64 in SI units, got $value",
    )
end

function check_spin_support(g::LALWaveformGenerator, p::NamedTuple)
    support = spin_support(g)
    if support === :none
        require(
            iszero(p.a_1) & iszero(p.a_2),
            "$(approximant(g)) is a non-spinning approximant: both spins must be zero",
        )
    elseif support === :aligned
        require(
            is_aligned(p.a_1, p.tilt_1) & is_aligned(p.a_2, p.tilt_2),
            "$(approximant(g)) supports aligned spins only: tilt_1 and tilt_2 must be 0 or π, " *
                "or the magnitude zero",
        )
    end
    return nothing
end
