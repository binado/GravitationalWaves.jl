"""
    IMRPhenomXAS(; fref=50.0, fmin=20.0,
                  fmax=nothing, pn_amplitude_order=0)

Default aligned-spin, quadrupole IMRPhenomXAS model (Pratten et al. 2020).
Frequencies are in Hz; `fmax=nothing` uses the grid endpoint.
The intrinsic cutoff is `0.3 / M_sec`. No tides, precession, higher modes, or
alternative LAL calibration-version flags are supported.
"""
struct IMRPhenomXAS <: AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}
    fref::Float64
    fmin::Float64
    fmax::Union{Nothing, Float64}
    pn_amplitude_order::Int
end

function IMRPhenomXAS(;
    fref::Real = 50.0,
    fmin::Real = 20.0,
    fmax::Union{Nothing, Real} = nothing,
    pn_amplitude_order::Integer = 0,
)
    check_pn_orders(; pn_amplitude_order)
    return IMRPhenomXAS(
        Float64(fref),
        Float64(fmin),
        maximum_or_nothing(fmax),
        Int(pn_amplitude_order),
    )
end

approximant(::IMRPhenomXAS) = "IMRPhenomXAS"
fref(g::IMRPhenomXAS) = g.fref
fmin(g::IMRPhenomXAS) = g.fmin
fmax(g::IMRPhenomXAS) = g.fmax
spin_support(::IMRPhenomXAS) = :aligned
isdifferentiable(::IMRPhenomXAS) = true

"""
    IMRPhenomXAS_NRTidalv3(; fref=50.0, fmin=20.0,
                            fmax=nothing, pn_amplitude_order=0)

Aligned-spin IMRPhenomXAS with NRTidalv3 tidal corrections (Abac et al. 2023).
Frequencies are in Hz; `fmax=nothing` uses the grid endpoint.

The binary is still quasi-circular and aligned-spin. Dimensionless tidal
deformabilities are the optional parameters `lambda_1` and `lambda_2` (default 0).
`lambda_1` belongs to `mass_1`. The Planck taper follows the NRTidalv3 merger
frequency, and the PhenomXAS cutoff `0.3 / M_sec` still applies. Zero
deformabilities still apply that taper, so the strain is not `IMRPhenomXAS`.
There is no separate NRTidalv2 generator: the amplitude correction is the
NRTidalv2 term that NRTidalv3 reuses.
"""
struct IMRPhenomXAS_NRTidalv3 <: AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}
    fref::Float64
    fmin::Float64
    fmax::Union{Nothing, Float64}
    pn_amplitude_order::Int
end

function IMRPhenomXAS_NRTidalv3(;
    fref::Real = 50.0,
    fmin::Real = 20.0,
    fmax::Union{Nothing, Real} = nothing,
    pn_amplitude_order::Integer = 0,
)
    check_pn_orders(; pn_amplitude_order)
    return IMRPhenomXAS_NRTidalv3(
        Float64(fref),
        Float64(fmin),
        maximum_or_nothing(fmax),
        Int(pn_amplitude_order),
    )
end

approximant(::IMRPhenomXAS_NRTidalv3) = "IMRPhenomXAS_NRTidalv3"
fref(g::IMRPhenomXAS_NRTidalv3) = g.fref
fmin(g::IMRPhenomXAS_NRTidalv3) = g.fmin
fmax(g::IMRPhenomXAS_NRTidalv3) = g.fmax
spin_support(::IMRPhenomXAS_NRTidalv3) = :aligned
isdifferentiable(::IMRPhenomXAS_NRTidalv3) = true
supports_tides(::IMRPhenomXAS_NRTidalv3) = true
