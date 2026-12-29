const XP_PARAMETERS_DOC = """
Frequencies are in Hz. `fref = 0` selects `fmin`, and
`fmax = nothing` uses the last grid point. The constructor requires finite
frequencies with `0 < fmin < fmax` and `fref ≥ 0`.

Parameters are a `NamedTuple` or a quasi-circular, tide-free `CBCParameters`, with
detector-frame masses in solar masses and angles in radians. Required: `mass_1` and `mass_2`
(or another mass parameterization) with `mass_1 ≥ mass_2` and a mass ratio of at most 1000,
`luminosity_distance` in Mpc, `theta_jn` and `phase`. Optional, defaulting to zero: the
dimensionless spin magnitudes `a_1` and `a_2` (at most 1), the tilts `tilt_1` and `tilt_2`, and
the azimuths `phi_jl` and `phi_12`, all defined at the reference frequency. Aligned spins
(tilts of 0 or π) are accepted.

Every call checks its input and throws `ArgumentError` for an invalid source.

`AbstractWaveforms.raw_polarizations(f, params, generator)` returns the `+` and `×` polarizations as the two columns of a
complex matrix. The strain is zero outside `[fmin, min(fmax, cutoff)]`,
where `cutoff = 0.3 / M_sec`, or `0.33 / M_sec` when the mass-weighted aligned spin component
`(mass_1 s1z + mass_2 s2z) / M` exceeds 0.99, as in LALSimulation. A binary so heavy that the
cutoff does not exceed `fmin` throws `ArgumentError` before any sample is written, as
does a grid that ends at or below `fmin`. A valid grid that lies above the cutoff or
`fmax` gives zeros.

Only ForwardDiff differentiation is supported. Gradients at aligned spins, zero spins and equal
masses are finite: where a derivative is singular (the spin tilt at 0 or π, the odd-`m` modes at
equal mass and equal spin) the branch taken has zero derivative.
"""

"""
    IMRPhenomXP(; fref=50.0, fmin=20.0, fmax=nothing)

Precessing black-hole binary with the co-precessing quadrupole only, ported from
LALSimulation's `IMRPhenomXP` (multiple-scale-analysis angles, `PrecVersion` 223).

$(XP_PARAMETERS_DOC)
"""
struct IMRPhenomXP <: AbstractWaveformGenerator{FrequencyDomain}
    fref::Float64
    fmin::Float64
    fmax::Union{Nothing, Float64}
end

"""
    IMRPhenomXPHM(; fref=50.0, fmin=20.0, fmax=nothing)

Precessing black-hole binary with the (2,1), (2,2), (3,2), (3,3) and (4,4)
co-precessing modes, ported from LALSimulation's `IMRPhenomXPHM` without multibanding.
It takes the same parameters and grids as [`IMRPhenomXP`](@ref).

$(XP_PARAMETERS_DOC)
"""
struct IMRPhenomXPHM <: AbstractWaveformGenerator{FrequencyDomain}
    fref::Float64
    fmin::Float64
    fmax::Union{Nothing, Float64}
end

function xp_frequencies(fref, fmin, fmax)
    isfinite(fref) && fref >= 0 ||
        throw(ArgumentError("fref must be finite and nonnegative, got $fref"))
    isfinite(fmin) && fmin > 0 ||
        throw(ArgumentError("fmin must be finite and positive, got $fmin"))
    isnothing(fmax) ||
        isfinite(fmax) && fmax > fmin ||
        throw(ArgumentError("fmax must be finite and above fmin, got $fmax"))
    return Float64(fref), Float64(fmin), maximum_or_nothing(fmax)
end

function IMRPhenomXP(;
    fref::Real = 50.0,
    fmin::Real = 20.0,
    fmax::Union{Nothing, Real} = nothing,
)
    return IMRPhenomXP(xp_frequencies(fref, fmin, fmax)...)
end

function IMRPhenomXPHM(;
    fref::Real = 50.0,
    fmin::Real = 20.0,
    fmax::Union{Nothing, Real} = nothing,
)
    return IMRPhenomXPHM(xp_frequencies(fref, fmin, fmax)...)
end

const XPGenerator = Union{IMRPhenomXP, IMRPhenomXPHM}
approximant(g::XPGenerator) = string(nameof(typeof(g)))
fref(g::XPGenerator) = g.fref
fmin(g::XPGenerator) = g.fmin
fmax(g::XPGenerator) = g.fmax
spin_support(::XPGenerator) = :precessing
# ForwardDiff only. Mooncake, Enzyme and Reactant are not verified for the precessing models.
isdifferentiable(::XPGenerator) = true

# The waveform starts at `fmin`: these models have no amplitude-order option.
start_frequency(::XPGenerator, f_min) = f_min

# Aligned and precessing spins are both kept. The reference frequency, or `fmin` when it
# is zero, fixes the spin frame and the precession angles, so the whole model is prepared here.
function waveform_parameters(g::XPGenerator, source::CBCParameters)
    check_generator(g)
    narrowed = CBCParameters(
        source;
        tides = NoTides(source.tides),
        orbit = QuasiCircular(source.orbit),
    )
    # Compares with the next float, so that dual numbers at the bound pass.
    require(
        source.mass_1 / source.mass_2 < nextfloat(1000.0),
        "$(approximant(g)) requires mass_1 / mass_2 <= 1000",
    )
    f_ref = phenom_reference_frequency(g, g.fmin)
    # The element type follows the source, not the constants of the frame conversion.
    T, _ = promote_parameters(NamedTuple(narrowed))
    _, p = promote_parameters((;
        source.mass_1,
        source.mass_2,
        source.luminosity_distance,
        source.phase,
        lal_frame(source.spins, narrowed, f_ref)...,
    ))
    values = promote_kernel_parameters(p)
    return PreparedParameters{T}(values, xp_model(values, f_ref, g))
end

# Inclination and Cartesian spins in the LAL source frame. Signed aligned spins need no conversion.
function lal_frame(spins::AlignedSpins, source, f_ref)
    z = zero(spins.chi_1)
    return (;
        iota = source.theta_jn,
        s1x = z,
        s1y = z,
        s1z = spins.chi_1,
        s2x = z,
        s2y = z,
        s2z = spins.chi_2,
    )
end
function lal_frame(::PrecessingSpins, source, f_ref)
    return spins_to_lal_frame(NamedTuple(source), f_ref)
end

function raw_polarizations(f::AbstractRange{<:Real}, params, g::XPGenerator)
    return _hphc_kernel(f, params, g)
end

function raw_polarizations!(
    h::AbstractMatrix,
    f::AbstractRange{<:Real},
    params,
    g::XPGenerator,
)
    return _hphc_kernel!(h, f, params, g)
end

# `h` is zero on entry. Samples above the LAL cutoff stay zero.
function write_polarizations!(h, f, p, g::XPGenerator)
    fmin, fmax = frequency_bounds(g, f)
    lo, hi = frequency_slice(f, fmin, fmin, fmax)
    k = p.model
    for i in lo:hi
        f[i] > k.f_cut && break
        h[i, 1], h[i, 2] = xp_sample(k, f[i] * k.model.M_sec)
    end
    return h
end
