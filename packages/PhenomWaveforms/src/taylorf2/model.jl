# TaylorF2: stationary-phase post-Newtonian inspiral for aligned spins.
#
# Port of `XLALSimInspiralPNPhasing_F2` (LALSimInspiralPNCoefficients.c) and
# `XLALSimInspiralTaylorF2Core` / `XLALSimInspiralTaylorF2` (LALSimInspiralTaylorF2.c) from
# LALSimulation (lalsuite 7.26), GPL-2.0-or-later. Tidal terms are dropped (the tidal
# deformabilities are zero) and so are the testing-GR deviations of the phasing coefficients.
#
# LAL stops at 3.5PN order. `TaylorF2HigherPhasing` adds the 4PN and 4.5PN terms of arXiv:2304.11185.

"""
    TaylorF2Phasing(v, vlogv5, vlogv6)

Coefficients of the SPA phase `Σ_k v[k+1] v^k + vlogv_k v^k log v`, `k = 0…7`, in powers of
`v = (π M f)^{1/3}`, including the overall `3 / (128 η)`. The phase is `phasing / v^5`.
"""
struct TaylorF2Phasing{T}
    v::NTuple{8, T}
    vlogv5::T
    vlogv6::T
end

# --- coefficients, as in LALSimInspiralPNCoefficients.c ---------------------------------

taylorf2_phasing_2pn(eta) = 5 * (74.3 / 8.4 + 11 * eta) / 9
taylorf2_phasing_3pn(eta) = -16 * Float64(π)
taylorf2_phasing_4pn(eta) = 5 * (3058.673 / 7.056 + 5429 / 7 * eta + 617 * eta * eta) / 72
taylorf2_phasing_5pn(eta) = 5 / 9 * (772.9 / 8.4 - 13 * eta) * Float64(π)
taylorf2_phasing_5pn_log(eta) = 5 / 3 * (772.9 / 8.4 - 13 * eta) * Float64(π)
taylorf2_phasing_6pn_log(eta) = -684.8 / 2.1
function taylorf2_phasing_6pn(eta)
    return 11583.231236531 / 4.69421568 -
        640 / 3 * Float64(π) * Float64(π) -
        684.8 / 2.1 * GAMMA +
        eta * (-15737.765635 / 3.048192 + 225.5 / 1.2 * Float64(π) * Float64(π)) +
        eta * eta * 76.055 / 1.728 -
        eta * eta * eta * 127.825 / 1.296 +
        taylorf2_phasing_6pn_log(eta) * log(4.0)
end
function taylorf2_phasing_7pn(eta)
    return Float64(π) *
        (770.96675 / 2.54016 + 378.515 / 1.512 * eta - 740.45 / 7.56 * eta * eta)
end

# Spin-orbit terms, with `m` the mass of the body over the total mass.
taylorf2_phasing_3pn_so(m) = m * (25 + 38 / 3 * m)
function taylorf2_phasing_5pn_so(m)
    return -m *
        (1391.5 / 8.4 - m * (1 - m) * 10 / 3 + m * (1276 / 8.1 + m * (1 - m) * 170 / 9))
end
taylorf2_phasing_6pn_so(m) = Float64(π) * m * (1490 / 3 + m * 260)
function taylorf2_phasing_7pn_so(m)
    eta = m * (1 - m)
    return m *
        (
            -17097.8035 / 4.8384 +
                eta * 28764.25 / 6.72 +
                eta * eta * 47.35 / 1.44 +
                m *
                    (
                        -7189.233785 / 1.524096 +
                            eta * 458.555 / 3.024 -
                            eta * eta * 534.5 / 7.2
                    )
        )
end

# Spin-spin, quadrupole-monopole and self-spin terms.
taylorf2_phasing_4pn_s1s2(eta) = 247 / 4.8 * eta
taylorf2_phasing_4pn_s1s2o(eta) = -721 / 4.8 * eta
taylorf2_phasing_4pn_qm2so(m) = -720 / 9.6 * m * m
taylorf2_phasing_4pn_self2so(m) = 1 / 9.6 * m * m
taylorf2_phasing_4pn_qm2s(m) = 240 / 9.6 * m * m
taylorf2_phasing_4pn_self2s(m) = -7 / 9.6 * m * m
taylorf2_phasing_6pn_s1s2o(eta) = (326.75 / 1.12 + 557.5 / 1.8 * eta) * eta
taylorf2_phasing_6pn_self2s(m) = (-4108.25 / 6.72 - 108.5 / 1.2 * m + 125.5 / 3.6 * m * m) *
    m *
    m
taylorf2_phasing_6pn_qm2s(m) = (4703.5 / 8.4 + 2935 / 6 * m - 120 * m * m) * m * m

"""
    taylorf2_pn_phasing(m1, m2, χ1, χ2; spin_order = -1) -> TaylorF2Phasing

Port of `XLALSimInspiralPNPhasing_F2` for black holes (no tides, quadrupole-monopole
parameter 1) with aligned dimensionless spins `χ1`, `χ2` and masses in solar masses.
`spin_order` is LAL's `LAL_SIM_INSPIRAL_SPIN_ORDER` in half post-Newtonian orders:
`-1` or `7` for everything up to 3.5PN, down to `0` for no spin terms.
"""
function taylorf2_pn_phasing(m1, m2, χ1, χ2; spin_order::Integer = -1)
    χ1sq = χ1 * χ1
    χ2sq = χ2 * χ2
    χ1dotχ2 = χ1 * χ2
    mtot = m1 + m2
    eta = m1 * m2 / mtot / mtot
    m1_m = m1 / mtot
    m2_m = m2 / mtot
    pfa_n = 3 / (128 * eta)

    v0 = one(eta)
    v1 = zero(eta)
    v2 = taylorf2_phasing_2pn(eta)
    v3 = taylorf2_phasing_3pn(eta)
    v4 = taylorf2_phasing_4pn(eta)
    v5 = taylorf2_phasing_5pn(eta)
    l5 = taylorf2_phasing_5pn_log(eta)
    v6 = taylorf2_phasing_6pn(eta)
    l6 = taylorf2_phasing_6pn_log(eta)
    v7 = taylorf2_phasing_7pn(eta)

    # The spin orders cascade: each includes all the lower ones.
    so = spin_order == -1 ? 7 : spin_order
    qm1 = 1.0 # 1 + d_quad_mon, zero for black holes
    qm2 = 1.0
    if so >= 7
        v7 += taylorf2_phasing_7pn_so(m1_m) * χ1 + taylorf2_phasing_7pn_so(m2_m) * χ2
    end
    if so >= 6
        v6 += taylorf2_phasing_6pn_so(m1_m) * χ1 +
            taylorf2_phasing_6pn_so(m2_m) * χ2 +
            taylorf2_phasing_6pn_s1s2o(eta) * χ1 * χ2 +
            (taylorf2_phasing_6pn_qm2s(m1_m) * qm1 + taylorf2_phasing_6pn_self2s(m1_m)) *
                χ1sq +
            (taylorf2_phasing_6pn_qm2s(m2_m) * qm2 + taylorf2_phasing_6pn_self2s(m2_m)) *
                χ2sq
    end
    if so >= 5
        so5 = taylorf2_phasing_5pn_so(m1_m) * χ1 + taylorf2_phasing_5pn_so(m2_m) * χ2
        v5 += so5
        l5 += 3 * so5
    end
    if so >= 4
        v4 += taylorf2_phasing_4pn_s1s2(eta) * χ1dotχ2 +
            taylorf2_phasing_4pn_s1s2o(eta) * χ1 * χ2 +
            (taylorf2_phasing_4pn_qm2so(m1_m) * qm1 + taylorf2_phasing_4pn_self2so(m1_m)) *
                χ1 *
                χ1 +
            (taylorf2_phasing_4pn_qm2so(m2_m) * qm2 + taylorf2_phasing_4pn_self2so(m2_m)) *
                χ2 *
                χ2 +
            (taylorf2_phasing_4pn_qm2s(m1_m) * qm1 + taylorf2_phasing_4pn_self2s(m1_m)) *
                χ1sq +
            (taylorf2_phasing_4pn_qm2s(m2_m) * qm2 + taylorf2_phasing_4pn_self2s(m2_m)) *
                χ2sq
    end
    if so >= 3
        v3 += taylorf2_phasing_3pn_so(m1_m) * χ1 + taylorf2_phasing_3pn_so(m2_m) * χ2
    end

    return TaylorF2Phasing(
        (
            v0 * pfa_n,
            v1 * pfa_n,
            v2 * pfa_n,
            v3 * pfa_n,
            v4 * pfa_n,
            v5 * pfa_n,
            v6 * pfa_n,
            v7 * pfa_n,
        ),
        l5 * pfa_n,
        l6 * pfa_n,
    )
end

"""
    truncate_phasing(pn::TaylorF2Phasing, phase_order) -> TaylorF2Phasing

Drop the terms above `phase_order` (twice the post-Newtonian order; `-1` and `7` or more keep all), as
`XLALSimInspiralTaylorF2Core` does.
"""
function truncate_phasing(pn::TaylorF2Phasing{T}, phase_order::Integer) where {T}
    po = phase_order == -1 ? 7 : phase_order
    z = zero(T)
    v = ntuple(k -> k - 1 <= po ? pn.v[k] : z, Val(8))
    return TaylorF2Phasing(v, po >= 5 ? pn.vlogv5 : z, po >= 6 ? pn.vlogv6 : z)
end

"""
    taylorf2_phasing(pn::TaylorF2Phasing, v)

The SPA phase `Ψ(f)` without time and phase shifts, at `v = (π M f)^{1/3}`.
"""
function taylorf2_phasing(pn::TaylorF2Phasing, v)
    logv = log(v)
    v2 = v * v
    v3 = v * v2
    v4 = v * v3
    v5 = v * v4
    v6 = v * v5
    v7 = v * v6
    phasing = zero(v)
    phasing += pn.v[8] * v7
    phasing += (pn.v[7] + pn.vlogv6 * logv) * v6
    phasing += (pn.v[6] + pn.vlogv5 * logv) * v5
    phasing += pn.v[5] * v4
    phasing += pn.v[4] * v3
    phasing += pn.v[3] * v2
    phasing += pn.v[2] * v
    phasing += pn.v[1]
    return phasing / v5
end

# --- 4PN and 4.5PN terms ----------------------------------------------------------------

"""
    TaylorF2HigherPhasing(m1, m2, phase_order)

Nonspinning terms of the SPA phase beyond the 3.5PN order of [`TaylorF2Phasing`](@ref), from Eq. (9)
of Blanchet, Faye, Henry, Larrouturou & Trestini, PRL 131, 121402 (2023), arXiv:2304.11185. They are
`vlogv8 v^8 log v + vlog2v8 v^8 log² v + v9 v^9 + vlogv9 v^9 log v`, including the overall
`3 / (128 η)` and zero above `phase_order`. A term `v^8` alone is a time shift, absorbed in the
coalescence time.

They are kept apart because the models calibrated on `TaylorF2Phasing` must not include them.
"""
struct TaylorF2HigherPhasing{T}
    vlogv8::T
    vlog2v8::T
    v9::T
    vlogv9::T
end

function TaylorF2HigherPhasing(m1, m2, phase_order::Integer)
    mtot = m1 + m2
    eta = m1 * m2 / mtot / mtot
    po = phase_order == -1 ? 9 : phase_order
    pfa_8 = (po >= 8) * 3 / (128 * eta)
    pfa_9 = (po >= 9) * 3 / (128 * eta)
    return TaylorF2HigherPhasing(
        taylorf2_phasing_8pn_log(eta) * pfa_8,
        taylorf2_phasing_8pn_log2(eta) * pfa_8,
        taylorf2_phasing_9pn(eta) * pfa_9,
        taylorf2_phasing_9pn_log(eta) * pfa_9,
    )
end

function taylorf2_phasing_8pn_log(eta)
    pi2 = Float64(π) * Float64(π)
    return evalpoly(
        eta,
        (
            -2550713843998885153 / 276808510218240 +
                90490 / 189 * pi2 +
                36812 / 63 * GAMMA +
                1011020 / 1323 * log(2.0) +
                78975 / 196 * log(3.0),
            680712846248317 / 42247941120 -
                109295 / 224 * pi2 +
                3911888 / 1323 * GAMMA +
                9964112 / 1323 * log(2.0) -
                78975 / 49 * log(3.0),
            -7510073635 / 3048192 + 11275 / 144 * pi2,
            -1292395 / 12096,
            5975 / 96,
        ),
    )
end
taylorf2_phasing_8pn_log2(eta) = 18406 / 63 + 1955944 / 1323 * eta
function taylorf2_phasing_9pn(eta)
    pi2 = Float64(π) * Float64(π)
    return Float64(π) *
        evalpoly(
            eta,
            (
                105344279473163 / 18776862720 -
                    640 / 3 * pi2 -
                    13696 / 21 * (GAMMA + log(4.0)),
                -1492917260735 / 134120448 + 2255 / 6 * pi2,
                45293335 / 127008,
                10323755 / 199584,
            ),
        )
end
taylorf2_phasing_9pn_log(eta) = -13696 / 21 * Float64(π)

# Their contribution to the SPA phase, which is relative to v⁻⁵.
function taylorf2_phasing(pn::TaylorF2HigherPhasing, v)
    logv = log(v)
    v3 = v * v * v
    return v3 * ((pn.vlogv8 + pn.vlog2v8 * logv) * logv + (pn.v9 + pn.vlogv9 * logv) * v)
end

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

struct TaylorF2Kernel{P, H, A, T}
    pi_m::T
    pn::P
    higher::H
    correction::A
    amp0::T
    shft::Float64
    phase::T
    ref_phasing::T
end

(k::TaylorF2Kernel)(f, i) = k(f[i])

function (k::TaylorF2Kernel)(frequency)
    v = cbrt(k.pi_m * frequency)
    phasing = taylorf2_phasing(k.pn, v) + taylorf2_phasing(k.higher, v)
    amp = k.amp0 * taylorf2_amplitude_factor(k.correction, v) * v
    x = (phasing + ((k.shft * frequency - 2.0 * k.phase) - k.ref_phasing)) - PI_4
    return canonical_amplitude_phase(amp, -x)
end

# Grid-independent coefficients of TaylorF2 (`XLALSimInspiralTaylorF2`).
function prepare_model(p, g::TaylorF2)
    m1 = p.mass_1
    m2 = p.mass_2
    r = p.luminosity_distance * 1.0e6 * PC_SI
    f_ref = g.fref

    m = m1 + m2
    m_sec = m * MTSUN_SI
    eta = m1 * m2 / (m * m)
    pi_m = Float64(π) * m_sec

    pn = truncate_phasing(
        taylorf2_pn_phasing(m1, m2, p.chi_1, p.chi_2; spin_order = g.pn_spin_order),
        g.pn_phase_order,
    )
    higher = TaylorF2HigherPhasing(m1, m2, g.pn_phase_order)
    correction = TaylorF2Amplitude(eta, g.pn_amplitude_order)
    amp0 = -4.0 * m1 * m2 / r * MRSUN_SI * MTSUN_SI * sqrt(Float64(π) / 12.0)
    ref_phasing = if f_ref != 0
        v_ref = cbrt(pi_m * f_ref)
        taylorf2_phasing(pn, v_ref) + taylorf2_phasing(higher, v_ref)
    else
        zero(amp0)
    end
    return (; pi_m, pn, higher, correction, amp0, ref_phasing)
end

# Grids may start above zero; the kernel never evaluates the model at `f = 0`. The coalescence
# time shift is the only part that depends on the grid.
function build_kernel(f::AbstractRange{<:Real}, p, ::TaylorF2, f_max)
    (; pi_m, pn, higher, correction, amp0, ref_phasing) = p.model
    shft = gps_time_shift(step(f))
    return TaylorF2Kernel(
        pi_m,
        pn,
        higher,
        correction,
        amp0,
        shft,
        p.values.phase,
        ref_phasing,
    )
end
