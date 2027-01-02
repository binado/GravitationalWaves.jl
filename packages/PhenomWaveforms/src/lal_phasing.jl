# The 3.5PN inspiral phase of LALSimulation, which `IMRPhenomD` and NRTidalv3 were calibrated with. It
# must stay as it is in LAL: newer post-Newtonian results belong in the Taylor models, whose phase is
# generated in pn_coefficients.jl.
#
# Port of `XLALSimInspiralPNPhasing_F2` (LALSimInspiralPNCoefficients.c) from LALSimulation (lalsuite
# 7.26), GPL-2.0-or-later. Tidal terms are dropped (the tidal deformabilities are zero) and so are the
# testing-GR deviations.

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
