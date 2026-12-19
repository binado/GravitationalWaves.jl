const REQUIRED_KEYS = (:mass_1, :mass_2, :luminosity_distance, :theta_jn, :phase)
const OPTIONAL_KEYS = (:a_1, :a_2, :tilt_1, :tilt_2, :phi_12, :phi_jl, :eccentricity)
const TIDAL_KEYS = (:lambda_1, :lambda_2)
# Any mass parameterisation is accepted; it is converted to mass_1 and mass_2.
const ALLOWED_KEYS = Tuple(unique((REQUIRED_KEYS..., OPTIONAL_KEYS..., MASS_KEYS...)))

# Typed parameters each model accepts: the dispatch makes unsupported physics a `MethodError`.
const AlignedBBHParameters = CBCParameters{<:Number, <:AlignedSpins, NoTides, QuasiCircular}
const AlignedTidalParameters = CBCParameters{
    <:Number,
    <:AlignedSpins,
    <:AbstractTides,
    QuasiCircular,
}

function parameter_keys(tidal::Bool)
    return tidal ? (ALLOWED_KEYS..., TIDAL_KEYS...) : ALLOWED_KEYS
end

"""
    aligned_parameters(params::NamedTuple) -> NamedTuple

Convert `params` (bilby's names and units, as for `LALWaveforms.hphc`) to
`(; mass_1, mass_2, luminosity_distance, inclination, phase, chi_1, chi_2)`: detector-frame
masses in solar masses, distance in Mpc, and the dimensionless spin components along the
orbital angular momentum. Element types are promoted from the inputs, so dual numbers pass through.

The values are not checked; see
[`validate_parameters`](@ref) for that. The spin components are `a cos(tilt)`, which is exact
for the (anti-)aligned spins the models support.
"""
function aligned_parameters(params::NamedTuple)
    nt = convert_parameters(params, (:mass_1, :mass_2); check_consistency = false)
    z = zero(nt.theta_jn)
    spins = aligned_spins_to_lal_frame(
        nt.theta_jn,
        get(nt, :a_1, z),
        get(nt, :tilt_1, z),
        get(nt, :a_2, z),
        get(nt, :tilt_2, z),
    )
    return (;
        mass_1 = nt.mass_1,
        mass_2 = nt.mass_2,
        luminosity_distance = nt.luminosity_distance,
        inclination = spins.iota,
        phase = nt.phase,
        chi_1 = spins.s1z,
        chi_2 = spins.s2z,
    )
end

"""
    aligned_parameters(params::CBCParameters) -> NamedTuple

The same normalized form from typed parameters with `AlignedSpins`; the spin components
are taken as given and the inclination is `theta_jn`.
"""
function aligned_parameters(p::CBCParameters{<:Number, <:AlignedSpins})
    return (;
        p.mass_1,
        p.mass_2,
        p.luminosity_distance,
        inclination = p.theta_jn,
        p.phase,
        p.spins.chi_1,
        p.spins.chi_2,
    )
end

# The checks on `params` alone: names, redundant mass parameters, and the model assumptions.
# `precessing = true` accepts spins that are not aligned, as the precessing models do.
function check_parameters(params::NamedTuple, tidal::Bool; precessing::Bool = false)
    allowed = parameter_keys(tidal)
    for k in keys(params)
        k in allowed ||
            throw(ArgumentError(
                "unknown parameter `$k`; allowed keys are $(join(allowed, ", "))",
            ))
    end
    nt = convert_parameters(params, (:mass_1, :mass_2))
    for k in REQUIRED_KEYS
        haskey(nt, k) || throw(ArgumentError("missing required parameter `$k`"))
    end
    if tidal
        for key in TIDAL_KEYS
            lambda = get(nt, key, 0.0)
            (isfinite(lambda) && lambda >= 0) ||
                throw(ArgumentError(
                    "tidal deformability `$key` must be finite and nonnegative, got $lambda",
                ))
        end
    end
    a_1, a_2 = get(nt, :a_1, 0.0), get(nt, :a_2, 0.0)
    tilt_1, tilt_2 = get(nt, :tilt_1, 0.0), get(nt, :tilt_2, 0.0)
    precessing ||
        (is_aligned(a_1, tilt_1) && is_aligned(a_2, tilt_2)) ||
        throw(ArgumentError(
            "only aligned or anti-aligned spins are supported (tilt_1 and tilt_2 must be 0 or π, " *
                "or the spin magnitude zero)",
        ))
    iszero(get(nt, :eccentricity, 0.0)) ||
        throw(ArgumentError("eccentric orbits are not supported (eccentricity must be 0)"))
    return nothing
end

# Typed parameters: the component types replace the key and model-assumption checks.
function check_parameters(p::CBCParameters, tidal::Bool)
    p.spins isa AlignedSpins ||
        throw(ArgumentError(
            "only AlignedSpins are supported; narrow with " *
                "`CBCParameters(p; spins = AlignedSpins(p.spins))`, which checks the tilts",
        ))
    p.orbit isa QuasiCircular ||
        throw(ArgumentError(
            "eccentric orbits are not supported; narrow with " *
                "`CBCParameters(p; orbit = QuasiCircular(p.orbit))`, which checks the eccentricity",
        ))
    check_tides(p.tides, tidal)
    return nothing
end

check_tides(::NoTides, tidal::Bool) = nothing
function check_tides(tides::Tides, tidal::Bool)
    tidal || throw(ArgumentError("this generator does not accept Tides; use NoTides()"))
    for (key, lambda) in pairs((; tides.lambda_1, tides.lambda_2))
        (isfinite(lambda) && lambda >= 0) ||
            throw(ArgumentError(
                "tidal deformability `$key` must be finite and nonnegative, got $lambda",
            ))
    end
    return nothing
end

"""
    tidal_lambdas(params, aligned) -> NamedTuple

`lambda_1` and `lambda_2` from `params`, defaulting to zero of the promoted mass type.
"""
function tidal_lambdas(params::NamedTuple, aligned::NamedTuple)
    zero_lambda = zero(aligned.mass_1)
    return (;
        lambda_1 = get(params, :lambda_1, zero_lambda),
        lambda_2 = get(params, :lambda_2, zero_lambda),
    )
end

tidal_lambdas(p::CBCParameters, aligned::NamedTuple) = tidal_lambdas(p.tides, aligned)
function tidal_lambdas(::NoTides, aligned::NamedTuple)
    zero_lambda = zero(aligned.mass_1)
    return (; lambda_1 = zero_lambda, lambda_2 = zero_lambda)
end
tidal_lambdas(tides::Tides, ::NamedTuple) = (; tides.lambda_1, tides.lambda_2)

"""
    validate_parameters(f::AbstractRange{<:Real}, params::Union{NamedTuple, CBCParameters}, generator::AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}) -> nothing

For the aligned generators, everything [`hphc`](@ref) assumes but does not check: the grid, the parameter names, redundant mass parameters, spins that are not aligned
or anti-aligned with the orbital angular momentum, a nonzero `eccentricity`, and the ranges of the
masses, distance and frequencies. Throws `ArgumentError` (`InconsistentParametersError` for
redundant mass parameters that disagree) and returns `nothing` otherwise. The aligned models require
quasi-circular orbits and aligned spins. `IMRPhenomXAS_NRTidalv3` also accepts nonnegative `lambda_1` and
`lambda_2`; the other generators reject those keys.

For aligned generators with `CBCParameters`, the components must be `AlignedSpins` and `QuasiCircular`, and
`Tides` are accepted only by `IMRPhenomXAS_NRTidalv3`; otherwise `ArgumentError` names the
narrowing conversion to apply. These are the combinations [`hphc`](@ref) dispatches on.

Call it on the host with the parameters of one draw, before differentiating or sampling `hphc`.
"""
function validate_parameters(
    f::AbstractRange{<:Real},
    params::Union{NamedTuple, CBCParameters},
    g::Union{TaylorF2, IMRPhenomD, IMRPhenomXAS, IMRPhenomXAS_NRTidalv3},
)
    Base.require_one_based_indexing(f)
    length(f) >= 2 || throw(ArgumentError("frequency grid needs at least two points"))
    isfinite(first(f)) && isfinite(last(f)) && first(f) >= 0 && step(f) > 0 ||
        throw(ArgumentError("frequency grid must be finite, nonnegative and increasing"))
    tidal = supports_tides(g)
    check_parameters(params, tidal)
    aligned_params = aligned_parameters(params)
    if tidal
        aligned_params = merge(aligned_params, tidal_lambdas(params, aligned_params))
    end
    f_min, f_max = frequency_bounds(g, f)
    f_start = start_frequency(g, f_min)
    check_waveform_inputs(g, step(f), aligned_params, f_start, f_max)
    return nothing
end
