# Preparation of CBC parameters for `PrecessingGenerator`: the only place where the surrogate's own
# conventions (heavier over lighter mass ratio, Cartesian spins in the LAL source frame) appear.

# Keys of the Cartesian interface this one replaces. They are not source keys, so the default
# convention would drop them silently and evaluate another binary.
const LEGACY_KEYS = (:spin_1, :spin_2, :inclination, :phi_ref, :init_quat, :init_orbphase)

# Kernel inputs of one binary, valid only for the generator they were computed for.
struct PreparedParameters{G <: PrecessingGenerator, P <: NamedTuple}
    generator::G
    values::P
end

function waveform_parameters(g::PrecessingGenerator, p::PreparedParameters)
    p.generator === g ||
        throw(ArgumentError(
            "parameters were prepared for another generator; prepare them again from the source",
        ))
    return p
end

function waveform_parameters(g::PrecessingGenerator, params::NamedTuple)
    for name in LEGACY_KEYS
        haskey(params, name) &&
            throw(ArgumentError(
                "`$name` is not a surrogate parameter; use the CBC names (`theta_jn`, `phase`, and `chi_1`, `chi_2` or `a_1`, `a_2`, `tilt_1`, `tilt_2`, `phi_12`, `phi_jl`)",
            ))
    end
    return waveform_parameters(g, source_parameters(params))
end

# Upstream's limits with its tolerances: trained up to a mass ratio of 4 and spin magnitudes of 0.8,
# usable up to a mass ratio of 6 and any physical spin.
const TRAINED_MASS_RATIO = 4.01
const TRAINED_SPIN = 0.801
const EXTRAPOLATED_MASS_RATIO = 6.01

untrained(name, value, limit) = ArgumentError(
    "$name must be at most $limit, the trained range of the surrogate, got $value; build the generator with `extrapolate = true` to go beyond it",
)
unsupported(name, value, limit) = ArgumentError(
    "$name must be at most $limit, the extrapolation limit of the surrogate, got $value",
)

spin_magnitudes(spins::AlignedSpins) = (abs(spins.chi_1), abs(spins.chi_2))
spin_magnitudes(spins::PrecessingSpins) = (spins.a_1, spins.a_2)

# `CBCParameters` already bounds the spin magnitudes by one.
function check_range(g::PrecessingGenerator, mass_ratio, spins)
    name = "`mass_1 / mass_2`"
    require(mass_ratio <= EXTRAPOLATED_MASS_RATIO, unsupported, name, mass_ratio, 6)
    g.extrapolate && return nothing
    require(mass_ratio <= TRAINED_MASS_RATIO, untrained, name, mass_ratio, 4)
    spin_1, spin_2 = spin_magnitudes(spins)
    require(spin_1 <= TRAINED_SPIN, untrained, "the magnitude of spin 1", spin_1, 0.8)
    require(spin_2 <= TRAINED_SPIN, untrained, "the magnitude of spin 2", spin_2, 0.8)
    return nothing
end

function waveform_parameters(g::PrecessingGenerator, source::CBCParameters)
    # The surrogates model circular binary black holes: narrowing rejects anything else.
    NoTides(source.tides)
    QuasiCircular(source.orbit)
    mass_ratio = source.mass_1 / source.mass_2
    check_range(g, mass_ratio, source.spins)
    values = (;
        total_mass = source.mass_1 + source.mass_2,
        mass_ratio,
        source.luminosity_distance,
        phi_ref = source.phase,
        reference_frame(source.spins, source, g.f_ref)...,
    )
    return PreparedParameters(g, values)
end

# Inclination and Cartesian spins in the LAL source frame at the reference epoch.
function reference_frame(spins::AlignedSpins, source, f_ref)
    z = zero(spins.chi_1)
    return (;
        inclination = source.theta_jn,
        spin_1 = (z, z, spins.chi_1),
        spin_2 = (z, z, spins.chi_2),
    )
end

function reference_frame(spins::PrecessingSpins, source, f_ref)
    aligned = is_aligned(spins.a_1, spins.tilt_1) & is_aligned(spins.a_2, spins.tilt_2)
    require(
        aligned | (f_ref > 0),
        "precessing spins need a positive reference frequency `f_ref`",
    )
    # Selects the exact aligned components itself, whatever the reference frequency.
    frame = spins_to_lal_frame(NamedTuple(source), f_ref)
    return (;
        inclination = frame.iota,
        spin_1 = (frame.s1x, frame.s1y, frame.s1z),
        spin_2 = (frame.s2x, frame.s2y, frame.s2z),
    )
end

function AbstractWaveforms.mode_angles(params, g::PrecessingGenerator)
    (; inclination, phi_ref) = waveform_parameters(g, params).values
    return (inclination, oftype(float(phi_ref), π) / 2 - phi_ref)
end
