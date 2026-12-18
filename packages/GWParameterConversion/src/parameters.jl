# Typed compact-binary parameters composed from independent physics components.
#
# Each variant axis (spins, tides, orbit) is a field whose type selects the physics, so the
# combinations are type parameters of one wrapper rather than one struct per combination.
# Singleton components (`NoTides`, `QuasiCircular`) carry no data and let consumers drop the
# corresponding code at compile time.

"""
    AbstractSpins

Spin configuration of a compact binary: [`AlignedSpins`](@ref) or [`PrecessingSpins`](@ref).
"""
abstract type AbstractSpins end

"""
    AbstractTides

Tidal configuration of a compact binary: [`NoTides`](@ref) or [`Tides`](@ref).
"""
abstract type AbstractTides end

"""
    AbstractOrbit

Orbital configuration of a compact binary: [`QuasiCircular`](@ref) or [`Eccentric`](@ref).
"""
abstract type AbstractOrbit end

"""
    AlignedSpins(chi_1, chi_2)

Dimensionless spin components along the orbital angular momentum, in `[-1, 1]` (bilby's
aligned-spin `chi_1`, `chi_2`). Construct from [`PrecessingSpins`](@ref) with
`AlignedSpins(spins)`, which throws `ArgumentError` unless both spins are aligned or anti-aligned.
"""
struct AlignedSpins{T <: Number} <: AbstractSpins
    chi_1::T
    chi_2::T
end
AlignedSpins(chi_1::Number, chi_2::Number) = AlignedSpins(promote(chi_1, chi_2)...)

"""
    PrecessingSpins(a_1, a_2, tilt_1, tilt_2, phi_12, phi_jl)

Generic spins in bilby's parameterization: dimensionless magnitudes `a_1`, `a_2` in `[0, 1]`,
tilts to the orbital angular momentum and the azimuths `phi_12`, `phi_jl`, all in radians.
`PrecessingSpins(spins::AlignedSpins)` widens aligned spins (`tilt = π` for negative
components, as bilby's `arccos(sign(chi))`).
"""
struct PrecessingSpins{T <: Number} <: AbstractSpins
    a_1::T
    a_2::T
    tilt_1::T
    tilt_2::T
    phi_12::T
    phi_jl::T
end
function PrecessingSpins(
    a_1::Number,
    a_2::Number,
    tilt_1::Number,
    tilt_2::Number,
    phi_12::Number,
    phi_jl::Number,
)
    return PrecessingSpins(promote(a_1, a_2, tilt_1, tilt_2, phi_12, phi_jl)...)
end

"""
    NoTides()

Point-particle bodies (binary black holes): no tidal deformability.
"""
struct NoTides <: AbstractTides end

"""
    Tides(lambda_1, lambda_2)

Dimensionless tidal deformabilities of the two bodies. A black hole has zero deformability, so a
neutron star–black hole binary is `Tides(0, lambda_2)` (or the reverse): the source class is a
value, not a type.
"""
struct Tides{T <: Number} <: AbstractTides
    lambda_1::T
    lambda_2::T
end
Tides(lambda_1::Number, lambda_2::Number) = Tides(promote(lambda_1, lambda_2)...)

"""
    QuasiCircular()

Circular orbit up to radiation reaction.
"""
struct QuasiCircular <: AbstractOrbit end

"""
    Eccentric(eccentricity)

Orbital eccentricity at the reference frequency, as passed to LALSimulation.
"""
struct Eccentric{T <: Number} <: AbstractOrbit
    eccentricity::T
end

"""
    CBCParameters(mass_1, mass_2, luminosity_distance, theta_jn, phase,
                  spins::AbstractSpins, tides::AbstractTides = NoTides(),
                  orbit::AbstractOrbit = QuasiCircular())
    CBCParameters(; kwargs...)
    CBCParameters(nt::NamedTuple; check_consistency = true, rtol = 1e-12)

Compact-binary parameters in bilby's names and units: detector-frame `mass_1 ≥ mass_2` in solar
masses, `luminosity_distance` in Mpc, `theta_jn` and `phase` in radians. The `spins`, `tides` and
`orbit` fields select the physics; consumers dispatch on their types, for example
`CBCParameters{T, <:AlignedSpins, NoTides, QuasiCircular}` for an aligned-spin binary black hole.
The scalar fields are promoted to one type `T`; each component keeps its own element type.

The keyword and `NamedTuple` forms take any bilby keys that [`convert_parameters`](@ref) turns into
`mass_1` and `mass_2` (`chirp_mass` and `mass_ratio`, source-frame masses with `redshift`, ...),
plus required `luminosity_distance`, `theta_jn`, `phase`. The components follow from the keys
present, so the result type is known at compile time:

- `chi_1`, `chi_2` give [`AlignedSpins`](@ref); any of `a_1`, `a_2`, `tilt_1`, `tilt_2`,
  `phi_12`, `phi_jl` give [`PrecessingSpins`](@ref); neither gives zero `AlignedSpins`;
- `lambda_1` or `lambda_2` give [`Tides`](@ref), otherwise [`NoTides`](@ref);
- `eccentricity` gives [`Eccentric`](@ref), otherwise [`QuasiCircular`](@ref).

Missing component values default to zero. Unknown, missing required, or mixed aligned and
precessing spin keys throw `ArgumentError`; disagreeing redundant mass parameters throw
[`InconsistentParametersError`](@ref) unless `check_consistency = false`. Physical ranges are not
checked here; consumers validate them on the host.

`CBCParameters(p::CBCParameters; spins, tides, orbit)` replaces components, and
`NamedTuple(p)` returns the flat bilby-keyed form, which converts back to `p`.
"""
struct CBCParameters{
    T <: Number,
    S <: AbstractSpins,
    L <: AbstractTides,
    O <: AbstractOrbit,
}
    mass_1::T
    mass_2::T
    luminosity_distance::T
    theta_jn::T
    phase::T
    spins::S
    tides::L
    orbit::O
end

function CBCParameters(
    mass_1::Number,
    mass_2::Number,
    luminosity_distance::Number,
    theta_jn::Number,
    phase::Number,
    spins::AbstractSpins,
    tides::AbstractTides = NoTides(),
    orbit::AbstractOrbit = QuasiCircular(),
)
    return CBCParameters(
        promote(mass_1, mass_2, luminosity_distance, theta_jn, phase)...,
        spins,
        tides,
        orbit,
    )
end

CBCParameters(; kwargs...) = CBCParameters(values(kwargs))

const EXTRINSIC_KEYS = (:luminosity_distance, :theta_jn, :phase)
const ALIGNED_SPIN_KEYS = (:chi_1, :chi_2)
const PRECESSING_SPIN_KEYS = (:a_1, :a_2, :tilt_1, :tilt_2, :phi_12, :phi_jl)
const TIDAL_KEYS = (:lambda_1, :lambda_2)
const ORBIT_KEYS = (:eccentricity,)
const CBC_KEYS = Tuple(unique((
    MASS_KEYS...,
    EXTRINSIC_KEYS...,
    ALIGNED_SPIN_KEYS...,
    PRECESSING_SPIN_KEYS...,
    TIDAL_KEYS...,
    ORBIT_KEYS...,
)))

function _check_keys(nt::NamedTuple)
    for k in keys(nt)
        k in CBC_KEYS ||
            throw(ArgumentError(
                "unknown parameter `$k`; allowed keys are $(join(CBC_KEYS, ", "))",
            ))
    end
    (any(in(keys(nt)), ALIGNED_SPIN_KEYS) && any(in(keys(nt)), PRECESSING_SPIN_KEYS)) &&
        throw(ArgumentError(
            "give either aligned spins ($(join(ALIGNED_SPIN_KEYS, ", "))) or precessing spins " *
                "($(join(PRECESSING_SPIN_KEYS, ", "))), not both",
        ))
    return nothing
end

# The component types depend only on the key names, which are type parameters of the
# NamedTuple, so the generated bodies pick one constructor and the result is type stable.
_value(nt::NamedTuple, key::Symbol, default) = haskey(nt, key) ? getfield(nt, key) : default

@generated function _spins(nt::NamedTuple{K}, z) where {K}
    if any(in(K), PRECESSING_SPIN_KEYS)
        args = [:(_value(nt, $(QuoteNode(k)), z)) for k in PRECESSING_SPIN_KEYS]
        return :(PrecessingSpins($(args...)))
    end
    args = [:(_value(nt, $(QuoteNode(k)), z)) for k in ALIGNED_SPIN_KEYS]
    return :(AlignedSpins($(args...)))
end

@generated function _tides(nt::NamedTuple{K}, z) where {K}
    any(in(K), TIDAL_KEYS) || return :(NoTides())
    args = [:(_value(nt, $(QuoteNode(k)), z)) for k in TIDAL_KEYS]
    return :(Tides($(args...)))
end

@generated function _orbit(nt::NamedTuple{K}) where {K}
    :eccentricity in K || return :(QuasiCircular())
    return :(Eccentric(nt.eccentricity))
end

@inline function CBCParameters(
    nt::NamedTuple;
    check_consistency::Bool = true,
    rtol::Number = 1.0e-12,
)
    _check_keys(nt)
    p = convert_parameters(nt, (:mass_1, :mass_2); check_consistency, rtol)
    for k in EXTRINSIC_KEYS
        haskey(p, k) || throw(ArgumentError("missing required parameter `$k`"))
    end
    z = zero(p.mass_1 + p.mass_2)
    return CBCParameters(
        p.mass_1,
        p.mass_2,
        p.luminosity_distance,
        p.theta_jn,
        p.phase,
        _spins(p, z),
        _tides(p, z),
        _orbit(p),
    )
end

function CBCParameters(
    p::CBCParameters;
    spins::AbstractSpins = p.spins,
    tides::AbstractTides = p.tides,
    orbit::AbstractOrbit = p.orbit,
)
    return CBCParameters(
        p.mass_1,
        p.mass_2,
        p.luminosity_distance,
        p.theta_jn,
        p.phase,
        spins,
        tides,
        orbit,
    )
end

# Conversions between components. Narrowing checks the dropped degrees of freedom vanish.

AlignedSpins(spins::AlignedSpins) = spins
function AlignedSpins(spins::PrecessingSpins)
    (is_aligned(spins.a_1, spins.tilt_1) && is_aligned(spins.a_2, spins.tilt_2)) ||
        throw(ArgumentError(
            "spins are not aligned: tilt_1 and tilt_2 must be 0 or π, or the magnitude zero",
        ))
    return AlignedSpins(
        _aligned_component(spins.a_1, spins.tilt_1),
        _aligned_component(spins.a_2, spins.tilt_2),
    )
end
# `a cos(tilt)`, with the anti-aligned tilt as an exact sign flip: `cos(Float64(π)) == -1` only
# in `Float64`, and wider types such as `BigFloat` would otherwise lose the round trip.
_aligned_component(a, tilt) = tilt == Float64(π) ? -a : a * cos(tilt)

PrecessingSpins(spins::PrecessingSpins) = spins
function PrecessingSpins(spins::AlignedSpins)
    z = zero(spins.chi_1)
    return PrecessingSpins(
        abs(spins.chi_1),
        abs(spins.chi_2),
        _aligned_tilt(spins.chi_1),
        _aligned_tilt(spins.chi_2),
        z,
        z,
    )
end
# bilby's `arccos(sign(chi))`, except that zero spins get tilt 0 (the magnitude is zero anyway).
# The angle stays the exact double `Float64(π)` that `is_aligned` compares with; the
# `PrecessingSpins` constructor promotes the magnitudes to it, so narrower spin types
# (`Float32`, integers) still round-trip as aligned.
_aligned_tilt(chi) = chi < 0 ? Float64(π) : 0.0

NoTides(::NoTides) = NoTides()
function NoTides(tides::Tides)
    (iszero(tides.lambda_1) && iszero(tides.lambda_2)) ||
        throw(ArgumentError("tidal deformabilities must be zero to drop them"))
    return NoTides()
end

QuasiCircular(::QuasiCircular) = QuasiCircular()
function QuasiCircular(orbit::Eccentric)
    iszero(orbit.eccentricity) ||
        throw(ArgumentError("eccentricity must be zero for a quasi-circular orbit"))
    return QuasiCircular()
end

# Flat bilby-keyed form.

_namedtuple(spins::AlignedSpins) = (; spins.chi_1, spins.chi_2)
function _namedtuple(spins::PrecessingSpins)
    return (; spins.a_1, spins.a_2, spins.tilt_1, spins.tilt_2, spins.phi_12, spins.phi_jl)
end
_namedtuple(::NoTides) = (;)
_namedtuple(tides::Tides) = (; tides.lambda_1, tides.lambda_2)
_namedtuple(::QuasiCircular) = (;)
_namedtuple(orbit::Eccentric) = (; orbit.eccentricity)

function Base.NamedTuple(p::CBCParameters)
    return merge(
        (; p.mass_1, p.mass_2, p.luminosity_distance, p.theta_jn, p.phase),
        _namedtuple(p.spins),
        _namedtuple(p.tides),
        _namedtuple(p.orbit),
    )
end
