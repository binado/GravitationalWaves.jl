"""
    TaylorF2(; kwargs...)

Post-Newtonian stationary-phase inspiral, aligned spins only. Follows LAL's
`XLALSimInspiralTaylorF2` to 3.5PN order, and adds the nonspinning 4PN and 4.5PN terms of the phase
([Blanchet et al. 2023](https://arxiv.org/abs/2304.11185)). Spin terms stop at 3.5PN order.

# Keywords
- `fref = 50.0`, `fmin = 20.0` (Hz)
- `fmax = nothing`: the last frequency of the grid
- `pn_spin_order = -1`, `pn_phase_order = -1`, `pn_amplitude_order = 0`; `-1` selects the highest
  implemented order: `9` (4.5PN) for the phase and `7` for the spins. `pn_phase_order = 7` gives
  LAL's default phase. The amplitude order is the SPA amplitude correction and shifts the start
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
