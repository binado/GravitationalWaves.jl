"""
    TaylorF2(; kwargs...)

Post-Newtonian stationary-phase inspiral, aligned spins only. The phase contains

- the terms without spins to 4.5PN order
  ([Blanchet et al. 2023](https://arxiv.org/abs/2304.11185)),
- the linear and quadratic spin terms to 4PN order
  ([Cho, Porto & Yang 2022](https://arxiv.org/abs/2201.05138)), and the cubic and quartic ones to the
  same order ([Siemonsen et al. 2018](https://arxiv.org/abs/1712.08603)), for black holes.

It does not contain the energy absorbed by the black holes. The spin terms at 4.5PN are not known.

LAL's `TaylorF2` stops at 3.5PN and lacks the quadratic and cubic spin terms of that order, so the two
phases differ by default. `pn_phase_order = 7` and `pn_spin_order = 6` select terms that both have.

# Keywords
- `fref = 50.0`, `fmin = 20.0` (Hz)
- `fmax = nothing`: the last frequency of the grid
- `cutoff = :isco`: `:isco` stops each source at the Schwarzschild ISCO frequency
  `1 / (6^(3/2) π M)` (capped by `fmax` when also set), matching LAL's `fEnd = 0` default;
  `nothing` disables the intrinsic cutoff so the waveform continues up to `fmax` (or the end
  of the grid).
- `pn_phase_order = -1`, `pn_spin_order = -1`: twice the post-Newtonian order of the phase, up to `9`,
  and of its spin terms, up to `8`; `-1` selects the highest one and `pn_spin_order = 0` leaves the
  spins out
- `pn_amplitude_order = 0`: LAL's SPA amplitude corrections, up to `7`. They have no spins, and shift the
  start frequency.

Tidal parameters are not supported.
"""
struct TaylorF2 <: AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}
    fref::Float64
    fmin::Float64
    fmax::Union{Nothing, Float64}
    cutoff::Union{Nothing, Symbol}
    pn_spin_order::Int
    pn_phase_order::Int
    pn_amplitude_order::Int
end

function TaylorF2(;
    fref::Real = 50.0,
    fmin::Real = 20.0,
    fmax::Union{Nothing, Real} = nothing,
    cutoff::Union{Nothing, Symbol} = :isco,
    pn_spin_order::Integer = -1,
    pn_phase_order::Integer = -1,
    pn_amplitude_order::Integer = 0,
)
    (cutoff === nothing || cutoff === :isco) ||
        throw(ArgumentError("invalid cutoff $(repr(cutoff)): expected :isco or nothing"))
    check_pn_orders(; pn_spin_order, pn_phase_order, pn_amplitude_order)
    return TaylorF2(
        Float64(fref),
        Float64(fmin),
        maximum_or_nothing(fmax),
        cutoff,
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
