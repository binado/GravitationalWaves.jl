"""
    IMRPhenomXAS(; reference_frequency=50.0, minimum_frequency=20.0,
                  maximum_frequency=nothing, pn_amplitude_order=0)

Default aligned-spin, quadrupole IMRPhenomXAS model (Pratten et al. 2020).
Frequencies are in Hz; `maximum_frequency=nothing` uses the grid endpoint.
The intrinsic cutoff is `0.3 / M_sec`. No tides, precession, higher modes, or
alternative LAL calibration-version flags are supported.
"""
struct IMRPhenomXAS <: AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}
    reference_frequency::Float64
    minimum_frequency::Float64
    maximum_frequency::Union{Nothing, Float64}
    pn_amplitude_order::Int
end

function IMRPhenomXAS(;
    reference_frequency::Real = 50.0,
    minimum_frequency::Real = 20.0,
    maximum_frequency::Union{Nothing, Real} = nothing,
    pn_amplitude_order::Integer = 0,
)
    check_pn_orders(; pn_amplitude_order)
    return IMRPhenomXAS(
        Float64(reference_frequency),
        Float64(minimum_frequency),
        maximum_or_nothing(maximum_frequency),
        Int(pn_amplitude_order),
    )
end

approximant(::IMRPhenomXAS) = "IMRPhenomXAS"
reference_frequency(g::IMRPhenomXAS) = g.reference_frequency
minimum_frequency(g::IMRPhenomXAS) = g.minimum_frequency
maximum_frequency(g::IMRPhenomXAS) = g.maximum_frequency
spin_support(::IMRPhenomXAS) = :aligned
is_differentiable(::IMRPhenomXAS) = true

"""
    IMRPhenomXAS_NRTidalv3(; reference_frequency=50.0, minimum_frequency=20.0,
                            maximum_frequency=nothing, pn_amplitude_order=0)

Aligned-spin IMRPhenomXAS with NRTidalv3 tidal corrections (Abac et al. 2023).
Frequencies are in Hz; `maximum_frequency=nothing` uses the grid endpoint.

The binary is still quasi-circular and aligned-spin. Dimensionless tidal
deformabilities are the optional parameters `lambda_1` and `lambda_2` (default 0).
`lambda_1` belongs to `mass_1`. The Planck taper follows the NRTidalv3 merger
frequency, and the PhenomXAS cutoff `0.3 / M_sec` still applies. Zero
deformabilities still apply that taper, so the strain is not `IMRPhenomXAS`.
There is no separate NRTidalv2 generator: the amplitude correction is the
NRTidalv2 term that NRTidalv3 reuses.
"""
struct IMRPhenomXAS_NRTidalv3 <: AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}
    reference_frequency::Float64
    minimum_frequency::Float64
    maximum_frequency::Union{Nothing, Float64}
    pn_amplitude_order::Int
end

function IMRPhenomXAS_NRTidalv3(;
    reference_frequency::Real = 50.0,
    minimum_frequency::Real = 20.0,
    maximum_frequency::Union{Nothing, Real} = nothing,
    pn_amplitude_order::Integer = 0,
)
    check_pn_orders(; pn_amplitude_order)
    return IMRPhenomXAS_NRTidalv3(
        Float64(reference_frequency),
        Float64(minimum_frequency),
        maximum_or_nothing(maximum_frequency),
        Int(pn_amplitude_order),
    )
end

approximant(::IMRPhenomXAS_NRTidalv3) = "IMRPhenomXAS_NRTidalv3"
reference_frequency(g::IMRPhenomXAS_NRTidalv3) = g.reference_frequency
minimum_frequency(g::IMRPhenomXAS_NRTidalv3) = g.minimum_frequency
maximum_frequency(g::IMRPhenomXAS_NRTidalv3) = g.maximum_frequency
spin_support(::IMRPhenomXAS_NRTidalv3) = :aligned
is_differentiable(::IMRPhenomXAS_NRTidalv3) = true
supports_tides(::IMRPhenomXAS_NRTidalv3) = true
