"""
    TaylorF2(; kwargs...)

Post-Newtonian stationary-phase inspiral (`XLALSimInspiralTaylorF2`), aligned spins only.

# Keywords
- `fref = 50.0`, `fmin = 20.0` (Hz)
- `fmax = nothing`: the last frequency of the grid
- `pn_spin_order = -1`, `pn_phase_order = -1`, `pn_amplitude_order = 0`; `-1` selects the highest
  implemented order. The amplitude order is the SPA amplitude correction and shifts the start
  frequency.

Tidal parameters are not supported.
"""
struct TaylorF2 <: AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}
    fref::Float64
    fmin::Float64
    fmax::Union{Nothing, Float64}
    pn_spin_order::Int
    pn_phase_order::Int
    pn_amplitude_order::Int
end

function TaylorF2(;
    fref::Real = 50.0,
    fmin::Real = 20.0,
    fmax::Union{Nothing, Real} = nothing,
    pn_spin_order::Integer = -1,
    pn_phase_order::Integer = -1,
    pn_amplitude_order::Integer = 0,
)
    check_pn_orders(; pn_spin_order, pn_phase_order, pn_amplitude_order)
    return TaylorF2(
        Float64(fref),
        Float64(fmin),
        maximum_or_nothing(fmax),
        Int(pn_spin_order),
        Int(pn_phase_order),
        Int(pn_amplitude_order),
    )
end

approximant(::TaylorF2) = "TaylorF2"
fref(g::TaylorF2) = g.fref
fmin(g::TaylorF2) = g.fmin
fmax(g::TaylorF2) = g.fmax
spin_support(::TaylorF2) = :aligned
isdifferentiable(::TaylorF2) = true
