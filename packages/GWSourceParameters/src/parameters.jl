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
Nonfinite or out-of-range components throw `ArgumentError`.
"""
struct AlignedSpins{T <: Number} <: AbstractSpins
    chi_1::T
    chi_2::T

    function AlignedSpins{T}(chi_1, chi_2) where {T <: Number}
        spins = new{T}(chi_1, chi_2)
        _require_signed_spin(:chi_1, spins.chi_1)
        _require_signed_spin(:chi_2, spins.chi_2)
        return spins
    end
end
function _require_signed_spin(name, chi)
    _require_finite(name, chi)
    return require(_at_most_one(abs(chi)), _invalid, name, "in [-1, 1]", chi)
end
AlignedSpins(chi_1::T, chi_2::T) where {T <: Number} = AlignedSpins{T}(chi_1, chi_2)
AlignedSpins(chi_1::Number, chi_2::Number) = AlignedSpins(promote(chi_1, chi_2)...)

"""
    PrecessingSpins(a_1, a_2, tilt_1, tilt_2, phi_12, phi_jl)

Generic spins in bilby's parameterization: dimensionless magnitudes `a_1`, `a_2` in `[0, 1]`,
tilts to the orbital angular momentum and the azimuths `phi_12`, `phi_jl`, all in radians.
`PrecessingSpins(spins::AlignedSpins)` widens aligned spins (`tilt = π` for negative
components, as bilby's `arccos(sign(chi))`). Nonfinite values and magnitudes outside `[0, 1]` throw
`ArgumentError`; angles are not wrapped.
"""
struct PrecessingSpins{T <: Number} <: AbstractSpins
    a_1::T
    a_2::T
    tilt_1::T
    tilt_2::T
    phi_12::T
    phi_jl::T

    function PrecessingSpins{T}(a_1, a_2, tilt_1, tilt_2, phi_12, phi_jl) where {T <:
        Number}
        spins = new{T}(a_1, a_2, tilt_1, tilt_2, phi_12, phi_jl)
        _require_magnitude(:a_1, spins.a_1)
        _require_magnitude(:a_2, spins.a_2)
        _require_finite(:tilt_1, spins.tilt_1)
        _require_finite(:tilt_2, spins.tilt_2)
        _require_finite(:phi_12, spins.phi_12)
        _require_finite(:phi_jl, spins.phi_jl)
        return spins
    end
end
function _require_magnitude(name, a)
    _require_finite(name, a)
    return require(_nonnegative(a) & _at_most_one(a), _invalid, name, "in [0, 1]", a)
end
function PrecessingSpins(
    a_1::T,
    a_2::T,
    tilt_1::T,
    tilt_2::T,
    phi_12::T,
    phi_jl::T,
) where {T <: Number}
    return PrecessingSpins{T}(a_1, a_2, tilt_1, tilt_2, phi_12, phi_jl)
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
value, not a type. Negative or nonfinite values throw `ArgumentError`.
"""
struct Tides{T <: Number} <: AbstractTides
    lambda_1::T
    lambda_2::T

    function Tides{T}(lambda_1, lambda_2) where {T <: Number}
        tides = new{T}(lambda_1, lambda_2)
        _require_nonnegative(:lambda_1, tides.lambda_1)
        _require_nonnegative(:lambda_2, tides.lambda_2)
        return tides
    end
end
Tides(lambda_1::T, lambda_2::T) where {T <: Number} = Tides{T}(lambda_1, lambda_2)
Tides(lambda_1::Number, lambda_2::Number) = Tides(promote(lambda_1, lambda_2)...)

"""
    QuasiCircular()

Circular orbit up to radiation reaction.
"""
struct QuasiCircular <: AbstractOrbit end

"""
    Eccentric(eccentricity)

Orbital eccentricity at the reference frequency, as passed to LALSimulation. Values outside
`[0, 1)` throw `ArgumentError`: the binary must be bound.
"""
struct Eccentric{T <: Number} <: AbstractOrbit
    eccentricity::T

    function Eccentric{T}(eccentricity) where {T <: Number}
        orbit = new{T}(eccentricity)
        e = orbit.eccentricity
        _require_finite(:eccentricity, e)
        require(_nonnegative(e) & _below_one(e), _invalid, :eccentricity, "in [0, 1)", e)
        return orbit
    end
end
Eccentric(eccentricity::T) where {T <: Number} = Eccentric{T}(eccentricity)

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
[`InconsistentParametersError`](@ref) unless `check_consistency = false`.

Every form throws `ArgumentError` for nonfinite values, nonpositive masses or distance, and
`mass_2 > mass_1`. Equal masses can come out of a mass conversion slightly unordered, so an excess of
up to `16 eps(T)` relative to `mass_1` is accepted and both masses are kept as given. Supplied mass
coordinates are checked before they are converted, even with `check_consistency = false`.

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

    function CBCParameters{T, S, L, O}(
        mass_1,
        mass_2,
        luminosity_distance,
        theta_jn,
        phase,
        spins,
        tides,
        orbit,
    ) where {T <: Number, S <: AbstractSpins, L <: AbstractTides, O <: AbstractOrbit}
        p = new{T, S, L, O}(
            mass_1,
            mass_2,
            luminosity_distance,
            theta_jn,
            phase,
            spins,
            tides,
            orbit,
        )
        _require_positive(:mass_1, p.mass_1)
        _require_positive(:mass_2, p.mass_2)
        require(
            p.mass_2 <= p.mass_1 * (1 + 16 * eps(float(T))),
            _unordered_masses,
            p.mass_1,
            p.mass_2,
        )
        _require_positive(:luminosity_distance, p.luminosity_distance)
        _require_finite(:theta_jn, p.theta_jn)
        _require_finite(:phase, p.phase)
        return p
    end
end

function _unordered_masses(mass_1, mass_2)
    return ArgumentError("`mass_2` must not exceed `mass_1`, got $mass_2 > $mass_1")
end

function CBCParameters(
    mass_1::T,
    mass_2::T,
    luminosity_distance::T,
    theta_jn::T,
    phase::T,
    spins::S,
    tides::L,
    orbit::O,
) where {T <: Number, S <: AbstractSpins, L <: AbstractTides, O <: AbstractOrbit}
    return CBCParameters{T, S, L, O}(
        mass_1,
        mass_2,
        luminosity_distance,
        theta_jn,
        phase,
        spins,
        tides,
        orbit,
    )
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

# Check the supplied mass coordinates before the conversions, whose fractional powers would
# otherwise throw a `DomainError` that does not name the field.
@generated function _check_masses(nt::NamedTuple{K}) where {K}
    checks = [
        :(_check_mass($(Val(k)), $(QuoteNode(k)), getfield(nt, $(QuoteNode(k)))))
        for k in K
        if k in MASS_KEYS
    ]
    # `mass_1` and `chirp_mass` alone: a chirp mass this large implies `mass_2 > mass_1`.
    for (m, mc) in ((:mass_1, :chirp_mass), (:mass_1_source, :chirp_mass_source))
        others = setdiff(intersect(K, MASS_KEYS), (m, mc, :redshift))
        (m in K && mc in K && isempty(others)) || continue
        push!(
            checks,
            :(
                require(
                    getfield(nt, $(QuoteNode(mc))) < getfield(nt, $(QuoteNode(m))),
                    $("`$mc` is too large for `$m`: it implies `mass_2` > `mass_1`"),
                )
            ),
        )
    end
    return Expr(:block, checks..., :(return nothing))
end

_check_mass(::Val, name, x) = _require_positive(name, x)
function _check_mass(::Val{:redshift}, name, z)
    _require_finite(name, z)
    return require(_positive(1 + z), _invalid, name, "greater than -1", z)
end
function _check_mass(::Val{:symmetric_mass_ratio}, name, eta)
    _require_positive(name, eta)
    return require(_at_most_one(4 * eta), _invalid, name, "at most 1/4", eta)
end

# The conversion plan can stop at the detector masses without visiting redundant
# source-frame coordinates. Check those against the resolved binary.
function _check_source_masses(nt, m1, m2, rtol)
    from = (:mass_1, :mass_2, :redshift)
    s1 = detector_to_source_mass(m1, nt.redshift)
    s2 = detector_to_source_mass(m2, nt.redshift)
    haskey(nt, :mass_1_source) && _check(nt.mass_1_source, s1, :mass_1_source, from, rtol)
    haskey(nt, :mass_2_source) && _check(nt.mass_2_source, s2, :mass_2_source, from, rtol)
    haskey(nt, :total_mass_source) &&
        _check(nt.total_mass_source, total_mass(s1, s2), :total_mass_source, from, rtol)
    haskey(nt, :chirp_mass_source) &&
        _check(nt.chirp_mass_source, chirp_mass(s1, s2), :chirp_mass_source, from, rtol)
    return nothing
end

@inline function CBCParameters(
    nt::NamedTuple;
    check_consistency::Bool = true,
    rtol::Number = 1.0e-12,
)
    _check_keys(nt)
    _check_masses(nt)
    p = convert_parameters(nt, (:mass_1, :mass_2); check_consistency, rtol)
    if check_consistency && haskey(nt, :redshift)
        _check_source_masses(nt, p.mass_1, p.mass_2, rtol)
    end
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
    require(
        is_aligned(spins.a_1, spins.tilt_1) & is_aligned(spins.a_2, spins.tilt_2),
        "spins are not aligned: tilt_1 and tilt_2 must be 0 or π, or the magnitude zero",
    )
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
_aligned_tilt(chi) = _nonnegative(chi) ? 0.0 : Float64(π)

NoTides(::NoTides) = NoTides()
function NoTides(tides::Tides)
    require(
        iszero(tides.lambda_1) & iszero(tides.lambda_2),
        "tidal deformabilities `lambda_1` and `lambda_2` must be zero to drop them",
    )
    return NoTides()
end

QuasiCircular(::QuasiCircular) = QuasiCircular()
function QuasiCircular(orbit::Eccentric)
    require(
        iszero(orbit.eccentricity),
        "`eccentricity` must be zero for a quasi-circular orbit",
    )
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
