"""
    TaylorT3(; fmin = 20.0, fref = fmin, fmax = nothing, pn_phase_order = -1,
             pn_spin_order = -1, pn_amplitude_order = -1)

Quasi-circular post-Newtonian inspiral with aligned spins in the time domain, with phase and frequency
given explicitly as functions of time. The phase has the orders and sources of [`TaylorF2`](@ref). Only
the (2, ±2) modes are included. Their amplitude has the terms without spins to 4PN order
([Blanchet et al. 2023](https://arxiv.org/abs/2304.11185)) and those with spins to 3.5PN order
([Henry, Marsat & Khalil 2022](https://arxiv.org/abs/2209.00374)), for black holes.

# Keywords
- `fmin` (Hz): frequency of the first sample of the model's own span
- `fref` (Hz): frequency at which the orbital phase is `phase`. It may lie outside
  `[fmin, fmax]`, but not above the validity limit of the model.
- `fmax` (Hz): stop at this frequency, or at the validity limit if that is lower
- `pn_phase_order`: twice the post-Newtonian order of the phase, `0` or `2` to `9`; `-1` selects
  the highest one. Without spins, order `7` is LALSimulation's `TaylorT3`.
- `pn_spin_order`: the same for the spin terms of the phase and the amplitude, up to `8`; `0` leaves
  them out
- `pn_amplitude_order`: twice the post-Newtonian order of the amplitude relative to the leading one,
  `0` or `2` to `8`; `-1` selects the highest one and `0` is LALSimulation's default

The amplitude is complex from 2.5PN order on, so the phase of the (2,2) mode differs slightly from twice
the orbital phase, which `phase` sets at `fref`.

Times are in seconds from the formal coalescence, where the expansion diverges. Neither
this origin nor the reference phase depends on `fmin` or `fmax`, so waveforms of one binary in
different bands agree wherever they overlap if they share `fref`.

The model is valid up to the Schwarzschild ISCO frequency or the maximum of its frequency,
whichever comes first. At 4.5PN order the maximum comes first, at 0.40 times the ISCO frequency for
equal masses and less for unequal ones: about `1700 / M` Hz for a total mass of `M` solar masses.
Strain is zero outside the span of the model.
"""
struct TaylorT3 <: HigherModesWaveformGenerator{TimeDomain}
    fmin::Float64
    fref::Float64
    fmax::Union{Nothing, Float64}
    pn_phase_order::Int
    pn_spin_order::Int
    pn_amplitude_order::Int
end

function TaylorT3(;
    fmin::Real = 20.0,
    fref::Real = fmin,
    fmax::Union{Nothing, Real} = nothing,
    pn_phase_order::Integer = -1,
    pn_spin_order::Integer = -1,
    pn_amplitude_order::Integer = -1,
)
    isfinite(fmin) && fmin > 0 ||
        throw(ArgumentError("fmin must be finite and positive, got $fmin"))
    isfinite(fref) && fref > 0 ||
        throw(ArgumentError("fref must be finite and positive, got $fref"))
    isnothing(fmax) ||
        fmax > fmin ||
        throw(ArgumentError("fmax must exceed fmin = $fmin, got $fmax"))
    # There is no 0.5PN term.
    pn_phase_order in (-1, 0, 2, 3, 4, 5, 6, 7, 8, 9) ||
        throw(ArgumentError("invalid pn_phase_order $pn_phase_order"))
    check_pn_orders(; pn_spin_order)
    pn_amplitude_order in (-1, 0, 2, 3, 4, 5, 6, 7, 8) ||
        throw(ArgumentError("invalid pn_amplitude_order $pn_amplitude_order"))
    return TaylorT3(
        Float64(fmin),
        Float64(fref),
        maximum_or_nothing(fmax),
        Int(pn_phase_order),
        Int(pn_spin_order),
        Int(pn_amplitude_order),
    )
end

approximant(::TaylorT3) = "TaylorT3"
fmin(g::TaylorT3) = g.fmin
fmax(g::TaylorT3) = g.fmax
fref(g::TaylorT3) = g.fref
spin_support(::TaylorT3) = :aligned
isdifferentiable(::TaylorT3) = true
mode_angles(p, ::TaylorT3) = (p.theta_jn, pi / 2 - p.phase)
