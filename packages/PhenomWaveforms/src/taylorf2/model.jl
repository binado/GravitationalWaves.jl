# TaylorF2: stationary-phase post-Newtonian inspiral for aligned spins.
#
# The phase comes from the energy and flux through gen/generate.jl. The rest is a port of
# `XLALSimInspiralTaylorF2Core` / `XLALSimInspiralTaylorF2` (LALSimInspiralTaylorF2.c) from
# LALSimulation (lalsuite 7.26), GPL-2.0-or-later, without tides.

# Coefficients of the SPA phase Ψ = v⁻⁵ Σₖ (aₖ + bₖ log v + cₖ log²v) vᵏ in v = (π M f)^(1/3), without
# time and phase shifts. A term v⁵ is a phase and a term v⁸ a time shift, so neither appears.
function taylorf2_phase_series(source, phase_order, spin_order)
    (; ν, δ, S, Σ) = source
    s = pn_series(
        (taylorf2_phase_terms(ν), taylorf2_phase_spin_terms(ν, δ, S, Σ)),
        (taylorf2_phase_log_terms(ν), taylorf2_phase_spin_log_terms(ν, δ, S, Σ)),
        taylorf2_phase_log2_term(ν),
        phase_order,
        spin_order,
    )
    scale = 3 / (128 * ν)
    return (; a = s.a .* scale, b = s.b .* scale, c = s.c * scale)
end

taylorf2_phase(v, s) = pn_sum(v, s) / v^5

# --- amplitude, SPA corrections to the Newtonian amplitude ------------------------------

taylorf2_energy_0pn(eta) = -eta / 2.0
taylorf2_energy_2pn(eta) = -(0.75 + eta / 12.0)
taylorf2_energy_4pn(eta) = -(27.0 / 8.0 - 19.0 / 8.0 * eta + 1.0 / 24.0 * eta * eta)
function taylorf2_energy_6pn(eta)
    return -(
        67.5 / 6.4 -
            (344.45 / 5.76 - 20.5 / 9.6 * Float64(π) * Float64(π)) * eta +
            15.5 / 9.6 * eta * eta +
            3.5 / 518.4 * eta * eta * eta
    )
end

taylorf2_flux_0pn(eta) = 32.0 * eta * eta / 5.0
taylorf2_flux_2pn(eta) = -(12.47 / 3.36 + 3.5 / 1.2 * eta)
taylorf2_flux_3pn(eta) = 4.0 * Float64(π)
taylorf2_flux_4pn(eta) = -(44.711 / 9.072 - 92.71 / 5.04 * eta - 6.5 / 1.8 * eta * eta)
taylorf2_flux_5pn(eta) = -(81.91 / 6.72 + 58.3 / 2.4 * eta) * Float64(π)
function taylorf2_flux_6pn(eta)
    return (
        664.3739519 / 6.98544 +
            16.0 / 3.0 * Float64(π) * Float64(π) -
            17.12 / 1.05 * GAMMA -
            17.12 / 1.05 * log(4.0) +
            (4.1 / 4.8 * Float64(π) * Float64(π) - 134.543 / 7.776) * eta -
            94.403 / 3.024 * eta * eta -
            7.75 / 3.24 * eta * eta * eta
    )
end
taylorf2_flux_6pn_log(eta) = -17.12 / 1.05
taylorf2_flux_7pn(eta) = -(
    162.85 / 5.04 - 214.745 / 1.728 * eta - 193.385 / 3.024 * eta * eta
) *
    Float64(π)

"""
    TaylorF2Amplitude(eta, amplitude_order)

Energy and flux coefficients of the SPA amplitude corrections, `amplitude_order` in
`{-1, 0, 2, …, 7}` (`-1` is the same as `0`: no corrections by default).
"""
struct TaylorF2Amplitude{T}
    order::Int
    f_ta_n::T
    FTa2::T
    FTa3::T
    FTa4::T
    FTa5::T
    FTl6::T
    FTa6::T
    FTa7::T
    d_e_ta_n::T
    d_e_ta1::T
    d_e_ta2::T
    d_e_ta3::T
end

function TaylorF2Amplitude(eta, amplitude_order::Integer)
    # Some coefficients are pure numbers; promote so all share the type of `eta`.
    c = promote(
        taylorf2_flux_0pn(eta),
        taylorf2_flux_2pn(eta),
        taylorf2_flux_3pn(eta),
        taylorf2_flux_4pn(eta),
        taylorf2_flux_5pn(eta),
        taylorf2_flux_6pn_log(eta),
        taylorf2_flux_6pn(eta),
        taylorf2_flux_7pn(eta),
        2.0 * taylorf2_energy_0pn(eta),
        2.0 * taylorf2_energy_2pn(eta),
        3.0 * taylorf2_energy_4pn(eta),
        4.0 * taylorf2_energy_6pn(eta),
    )
    return TaylorF2Amplitude(Int(amplitude_order), c...)
end

# sqrt(-d_e/F) with the corrections up to `order`; multiplies the Newtonian amplitude.
function taylorf2_amplitude_factor(a::TaylorF2Amplitude, v)
    logv = log(v)
    v2 = v * v
    v3 = v * v2
    v4 = v * v3
    v5 = v * v4
    v6 = v * v5
    v7 = v * v6
    v8 = v * v7
    v9 = v * v8
    v10 = v * v9
    flux = zero(v)
    d_energy = zero(v)
    o = a.order
    if o >= 7
        flux += a.FTa7 * v7
    end
    if o >= 6
        flux += (a.FTa6 + a.FTl6 * logv) * v6
        d_energy += a.d_e_ta3 * v6
    end
    if o >= 5
        flux += a.FTa5 * v5
    end
    if o >= 4
        flux += a.FTa4 * v4
        d_energy += a.d_e_ta2 * v4
    end
    if o >= 3
        flux += a.FTa3 * v3
    end
    if o >= 2
        flux += a.FTa2 * v2
        d_energy += a.d_e_ta1 * v2
    end
    flux += 1.0
    d_energy += 1.0
    flux *= a.f_ta_n * v10
    d_energy *= a.d_e_ta_n * v
    return sqrt(-d_energy / flux)
end

# --- driver ------------------------------------------------------------------------------

# LAL stores the coalescence time shift -1/delta_f in a `LIGOTimeGPS`, whole seconds plus
# nanoseconds rounded to the nearest integer, and builds the phase shift from that.
function gps_time_shift(delta_f)
    t = -1 / Float64(delta_f)
    ns = round(Int64, rem(t, 1.0) * 1.0e9)
    total = Int64(trunc(t)) * 1_000_000_000 + ns
    seconds = fld(total, 1_000_000_000)
    nanoseconds = mod(total, 1_000_000_000)
    return 2 * Float64(π) * (seconds + 1.0e-9 * nanoseconds)
end

struct TaylorF2Kernel{P, A, T}
    pi_m::T
    pn::P
    correction::A
    amp0::T
    shft::Float64
    phase::T
    ref_phasing::T
    cutoff::T
end

(k::TaylorF2Kernel)(f, i) = k(f[i])
(k::TaylorF2Kernel)(frequency) = taylorf2_amplitude_phase(frequency, k)

# Scalar evaluation at a positive frequency in Hz, using coefficients prepared once per
# waveform; the caller handles the lower bounds and explicit `fmax`.
function taylorf2_amplitude_phase(frequency, k::TaylorF2Kernel)
    frequency <= k.cutoff || return (zero(k.amp0), zero(k.amp0))
    return taylorf2_sample(frequency, k)
end

function taylorf2_sample(frequency, k::TaylorF2Kernel)
    v = cbrt(k.pi_m * frequency)
    phasing = taylorf2_phase(v, k.pn)
    amp = k.amp0 * taylorf2_amplitude_factor(k.correction, v) * v
    x = (phasing + ((k.shft * frequency - 2.0 * k.phase) - k.ref_phasing)) - PI_4
    return canonical_amplitude_phase(amp, -x)
end

# Schwarzschild ISCO frequency `1 / (6^(3/2) π M)`, matching LAL's `XLALSimInspiralTaylorF2`
# default (`fEnd = 0`).
taylorf2_isco(pi_m) = inv(6.0 * sqrt(6.0) * pi_m)

# Grid-independent coefficients of TaylorF2 (`XLALSimInspiralTaylorF2`), with its inclusive
# Schwarzschild ISCO cutoff when `g.cutoff === :isco` (`Inf` when `g.cutoff === nothing`).
function prepare_model(p, g::TaylorF2)
    m1 = p.mass_1
    m2 = p.mass_2
    r = p.luminosity_distance * 1.0e6 * PC_SI
    f_ref = g.fref

    m = m1 + m2
    m_sec = m * MTSUN_SI
    eta = m1 * m2 / (m * m)
    pi_m = Float64(π) * m_sec

    source = pn_variables(m1, m2, p.chi_1, p.chi_2)
    pn = taylorf2_phase_series(source, pn_orders(g)...)
    correction = TaylorF2Amplitude(eta, g.pn_amplitude_order)
    amp0 = -4.0 * m1 * m2 / r * MRSUN_SI * MTSUN_SI * sqrt(Float64(π) / 12.0)
    ref_phasing = if f_ref != 0
        v_ref = cbrt(pi_m * f_ref)
        taylorf2_phase(v_ref, pn)
    else
        zero(amp0)
    end
    f_cut = g.cutoff === :isco ? taylorf2_isco(pi_m) : oftype(pi_m, Inf)
    return (; pi_m, pn, correction, amp0, ref_phasing, f_cut)
end

# Grids may start above zero; the kernel never evaluates the model at `f = 0`. The coalescence
# time shift is the only part that depends on the grid.
function build_kernel(f::AbstractRange{<:Real}, p, ::TaylorF2, f_max)
    (; pi_m, pn, correction, amp0, ref_phasing, f_cut) = p.model
    shft = gps_time_shift(step(f))
    return TaylorF2Kernel(
        pi_m,
        pn,
        correction,
        amp0,
        shft,
        p.values.phase,
        ref_phasing,
        f_cut,
    )
end
