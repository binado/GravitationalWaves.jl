"""
    IMRPhenomD(; kwargs...)

Aligned-spin inspiral-merger-ringdown model of Husa et al. and Khan et al.
(`XLALSimIMRPhenomDGenerateFD`).

# Keywords
- `fref = 50.0`, `fmin = 20.0` (Hz)
- `fmax = nothing`: the last frequency of the grid
- `pn_amplitude_order = 0`: only shifts the start frequency, as in LAL.
"""
struct IMRPhenomD <: AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}
    fref::Float64
    fmin::Float64
    fmax::Union{Nothing, Float64}
    pn_amplitude_order::Int
end

function IMRPhenomD(;
    fref::Real = 50.0,
    fmin::Real = 20.0,
    fmax::Union{Nothing, Real} = nothing,
    pn_amplitude_order::Integer = 0,
)
    check_pn_orders(; pn_amplitude_order)
    return IMRPhenomD(
        Float64(fref),
        Float64(fmin),
        maximum_or_nothing(fmax),
        Int(pn_amplitude_order),
    )
end

approximant(::IMRPhenomD) = "IMRPhenomD"
fref(g::IMRPhenomD) = g.fref
fmin(g::IMRPhenomD) = g.fmin
fmax(g::IMRPhenomD) = g.fmax
spin_support(::IMRPhenomD) = :aligned
isdifferentiable(::IMRPhenomD) = true
