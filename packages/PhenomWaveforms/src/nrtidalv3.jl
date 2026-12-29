# NRTidalv3 tidal phase, amplitude and spin-tidal corrections.
#
# Physics follows ripple (GW-JAX-Team/ripple, commit 3a61e76), which follows
# LALSimulation's `LALSimNRTunedTides` and Abac et al., arXiv:2311.07456.
# GPL-2.0-or-later. The amplitude correction is the NRTidalv2 term that NRTidalv3 reuses.

struct NRTidalv3Model{T}
    c_NewtA::T
    c_1A::T
    c_3over2A::T
    c_2A::T
    c_5over2A::T
    c_NewtB::T
    c_1B::T
    c_3over2B::T
    c_2B::T
    c_5over2B::T
    s1::T
    s2::T
    exps2s3::T
    kappaA::T
    kappaB::T
    n_5over2A::T
    n_3A::T
    d_1A::T
    n_5over2B::T
    n_3B::T
    d_1B::T
    n_1A::T
    n_3over2A::T
    n_2A::T
    d_3over2A::T
    n_1B::T
    n_3over2B::T
    n_2B::T
    d_3over2B::T
    c2pn::T
    c3pn::T
    c3p5pn::T
    pfaN::T
    kappa::T
end

# Quartic universal relation, constant term first.
function tidal_universal(c0, c1, c2, c3, c4, x)
    return c0 + x * (c1 + x * (c2 + x * (c3 + c4 * x)))
end

# Cubic quadrupole extension for `lambda < 1` (LAL), recovering the black-hole limit.
function tidal_low_quad(lambda)
    return 1 +
        lambda *
            (
                0.427688866723244 +
                    lambda * (-0.324336526985068 + lambda * 0.1107439432180572)
            )
end

# Universal relation for log(quadrupole) as a function of log(lambda).
tidal_log_quad(lambda) = tidal_universal(
    0.194,
    0.09163,
    0.04812,
    -4.283e-3,
    1.245e-4,
    log(lambda),
)
# Universal relation for the octupole as a function of log(quadrupole).
tidal_octupole(log_quad) = exp(tidal_universal(
    0.003131,
    2.071,
    -0.7152,
    0.2458,
    -0.03309,
    log_quad,
))

# Quadrupole and octupole parameters from the dimensionless tidal deformability.
# `lambda < 1` uses LAL's extension that recovers the black-hole limit.
function tidal_quadrupole_octupole(lambda)
    if lambda < 1
        quad = tidal_low_quad(lambda)
        return quad, tidal_octupole(log(quad))
    end
    log_quad = tidal_log_quad(lambda)
    return exp(log_quad), tidal_octupole(log_quad)
end

# κ_eff^T with LAL's 3/13 prefactor (NRTidalv2 Eq. 8).
function nrtidal_kappa(m1, m2, lambda1, lambda2)
    total = m1 + m2
    x1 = m1 / total
    x2 = m2 / total
    term1 = (1 + 12 * x2 / x1) * x1^5 * lambda1
    term2 = (1 + 12 * x1 / x2) * x2^5 * lambda2
    return (3 / 13) * (term1 + term2)
end

# Quadrupole-monopole and octupole corrections removed from the black-hole baseline.
function nrtidalv3_spin_pn(m1, m2, chi1, chi2, lambda1, lambda2)
    total = m1 + m2
    xa = m1 / total
    xb = m2 / total
    quad1, oct1 = tidal_quadrupole_octupole(lambda1)
    quad2, oct2 = tidal_quadrupole_octupole(lambda2)
    dquad1 = quad1 - 1
    dquad2 = quad2 - 1
    doct1 = oct1 - 1
    doct2 = oct2 - 1
    chi1sq = chi1 * chi1
    chi2sq = chi2 * chi2
    xasq = xa * xa
    xbsq = xb * xb
    c2pn = (taylorf2_phasing_4pn_qm2so(xa) + taylorf2_phasing_4pn_qm2s(xa)) *
        dquad1 *
        chi1sq +
        (taylorf2_phasing_4pn_qm2so(xb) + taylorf2_phasing_4pn_qm2s(xb)) * dquad2 * chi2sq
    c3pn = taylorf2_phasing_6pn_qm2s(xa) * dquad1 * chi1sq +
        taylorf2_phasing_6pn_qm2s(xb) * dquad2 * chi2sq
    ss = -400 * Float64(π) * dquad1 * chi1sq * xasq -
        400 * Float64(π) * dquad2 * chi2sq * xbsq
    sss = 10 *
        ((xasq + (308 / 3) * xa) * chi1 + (xbsq - (89 / 3) * xb) * chi2) *
        dquad1 *
        xasq *
        chi1sq +
        10 *
            ((xbsq + (308 / 3) * xb) * chi2 + (xasq - (89 / 3) * xa) * chi1) *
            dquad2 *
            xbsq *
            chi2sq -
        440 * doct1 * xa * xasq * chi1sq * chi1 -
        440 * doct2 * xb * xbsq * chi2sq * chi2
    return c2pn, c3pn, ss + sss
end

function nrtidalv3_pn_coefficients(xa, xb)
    xa2 = xa * xa
    xa3 = xa2 * xa
    xa4 = xa3 * xa
    xa5 = xa4 * xa
    xb2 = xb * xb
    xb3 = xb2 * xb
    xb4 = xb3 * xb
    xb5 = xb4 * xb
    den_a = 11 * xa - 12
    den_b = 11 * xb - 12
    pi = Float64(π)
    c_NewtA = -3 * den_a / (16 * xa * xb2)
    c_1A = (-1300 * xa3 + 11430 * xa2 + 4595 * xa - 15895) / (672 * den_a)
    # `one(xa)` keeps this constant in the mass type, including dual numbers.
    c_3over2A = -pi * one(xa)
    c_2A = (
        22861440 * xa5 -
            102135600 * xa4 +
            791891100 * xa3 +
            874828080 * xa2 +
            216234195 * xa -
            1939869350
    ) /
        (27433728 * den_a)
    c_5over2A = -pi * (10520 * xa3 - 7598 * xa2 + 22415 * xa - 27719) / (672 * den_a)
    c_NewtB = -3 * den_b / (16 * xb * xa2)
    c_1B = (-1300 * xb3 + 11430 * xb2 + 4595 * xb - 15895) / (672 * den_b)
    c_3over2B = -pi * one(xb)
    c_2B = (
        22861440 * xb5 -
            102135600 * xb4 +
            791891100 * xb3 +
            874828080 * xb2 +
            216234195 * xb -
            1939869350
    ) /
        (27433728 * den_b)
    c_5over2B = -pi * (10520 * xb3 - 7598 * xb2 + 22415 * xb - 27719) / (672 * den_b)
    return (;
        c_NewtA,
        c_1A,
        c_3over2A,
        c_2A,
        c_5over2A,
        c_NewtB,
        c_1B,
        c_3over2B,
        c_2B,
        c_5over2B,
    )
end

function nrtidalv3_model(m1, m2, chi1, chi2, lambda1, lambda2)
    total = m1 + m2
    xa = m1 / total
    xb = m2 / total
    Q = inverse_mass_ratio(xa, xb)
    pn = nrtidalv3_pn_coefficients(xa, xb)
    kappa = nrtidal_kappa(m1, m2, lambda1, lambda2)
    s1 = 1.273000423 + (3.64169971e-3 + 1.7614438e-3 * Q) * kappa
    s2 = 2.78793291e1 + (1.18175396e-2 - 5.3999679e-3 * Q) * kappa
    s3 = 1.42449682e-1 + (-1.70505852e-5 + 3.38040594e-5 * Q) * kappa
    exps2s3 = exp(s2 * s3)
    xa2 = xa * xa
    xa4 = xa2 * xa2
    xb2 = xb * xb
    xb4 = xb2 * xb2
    kappaA = 3 * xb * xa4 * lambda1
    kappaB = 3 * xa * xb4 * lambda2
    alpha = -8.08155404e-3
    beta = -1.13695919e0
    kappaA_alpha = (kappaA + 1)^alpha
    kappaB_alpha = (kappaB + 1)^alpha
    xa_beta = xa^beta
    xb_beta = xb^beta
    n_5over2A = -9.40654388e2 +
        6.26517157e2 * xa +
        5.53629706e2 * kappaA_alpha +
        8.84823087e1 * xa_beta
    n_3A = 4.05483848e2 -
        4.25525054e2 * xa -
        1.92004957e2 * kappaA_alpha -
        5.10967553e1 * xa_beta
    d_1A = 3.80343306e0 - 2.52026996e1 * xa - 3.08054443e0 * xa_beta
    n_5over2B = -9.40654388e2 +
        6.26517157e2 * xb +
        5.53629706e2 * kappaB_alpha +
        8.84823087e1 * xb_beta
    n_3B = 4.05483848e2 -
        4.25525054e2 * xb -
        1.92004957e2 * kappaB_alpha -
        5.10967553e1 * xb_beta
    d_1B = 3.80343306e0 - 2.52026996e1 * xb - 3.08054443e0 * xb_beta
    inv_c1A = inv(pn.c_1A)
    inv_c1B = inv(pn.c_1B)
    n_1A = pn.c_1A + d_1A
    n_3over2A = (pn.c_1A * pn.c_3over2A - pn.c_5over2A - pn.c_3over2A * d_1A + n_5over2A) *
        inv_c1A
    n_2A = pn.c_2A + pn.c_1A * d_1A
    d_3over2A = -(pn.c_5over2A + pn.c_3over2A * d_1A - n_5over2A) * inv_c1A
    n_1B = pn.c_1B + d_1B
    n_3over2B = (pn.c_1B * pn.c_3over2B - pn.c_5over2B - pn.c_3over2B * d_1B + n_5over2B) *
        inv_c1B
    n_2B = pn.c_2B + pn.c_1B * d_1B
    d_3over2B = -(pn.c_5over2B + pn.c_3over2B * d_1B - n_5over2B) * inv_c1B
    c2pn, c3pn, c3p5pn = nrtidalv3_spin_pn(m1, m2, chi1, chi2, lambda1, lambda2)
    pfaN = 3 / (128 * xa * xb)
    return NRTidalv3Model(
        pn.c_NewtA,
        pn.c_1A,
        pn.c_3over2A,
        pn.c_2A,
        pn.c_5over2A,
        pn.c_NewtB,
        pn.c_1B,
        pn.c_3over2B,
        pn.c_2B,
        pn.c_5over2B,
        s1,
        s2,
        exps2s3,
        kappaA,
        kappaB,
        n_5over2A,
        n_3A,
        d_1A,
        n_5over2B,
        n_3B,
        d_1B,
        n_1A,
        n_3over2A,
        n_2A,
        d_3over2A,
        n_1B,
        n_3over2B,
        n_2B,
        d_3over2B,
        c2pn,
        c3pn,
        c3p5pn,
        pfaN,
        kappa,
    )
end

# Merger frequency in Hz. `XLALSimNRTunedTidesMergerFrequency_v3` / Abac et al. Eq. (41).
function nrtidalv3_merger_frequency(m1, m2, chi1, chi2, lambda1, lambda2)
    total = m1 + m2
    Q = inverse_mass_ratio(m1, m2)
    xa = Q / (1 + Q)
    xb = 1 - xa
    nu = xa * xb
    kappa2eff = 3 * nu * (xa^3 * lambda1 + xb^3 * lambda2)
    xval = 1 - 4 * nu
    p_1S = 0.25 * (1 - 1.99 * xval)
    p_1T = 0.0485 * (1 + 1.8 * xval)
    p_2T = 0.00000586 * (1 + 599.99 * xval)
    p_3T = 0.1 * (1 + 7.8 * xval)
    p_4T = 0.000186 * (1 + 84.76 * xval)
    kappa2 = kappa2eff * kappa2eff
    sval = xa * xa * chi1 + xb * xb * chi2
    qm = 1 + 0.8 * xval
    qs = 1 + p_1S * sval
    qt = (1 + p_1T * kappa2eff + p_2T * kappa2) / (1 + p_3T * kappa2eff + p_4T * kappa2)
    # The 2π in the dimensionless angular frequency cancels the conversion to Hz.
    return nu * (0.22 * qm * qs * qt) / (total * MTSUN_SI)
end

# `1 / (exp(z) + 1)` with `exp` applied only to a nonpositive argument.
# Just above the lower edge `z` is thousands, so `exp(z)` overflows and a dual
# number turns the finite primal zero into a NaN tangent.
function stable_logistic_neg(z)
    if z >= 0
        e = exp(-z)
        return e / (1 + e)
    end
    e = exp(z)
    return 1 / (1 + e)
end

# d/dz of `stable_logistic_neg`.
function stable_logistic_neg_derivative(z)
    if z >= 0
        e = exp(-z)
        return -e / (1 + e)^2
    end
    e = exp(z)
    return -e / (1 + e)^2
end

# Planck taper: 0 at and below `y1`, 1 at and above `y2`.
function planck_taper(x, y1, y2)
    if x <= y1
        return zero(x)
    elseif x >= y2
        return one(x)
    end
    width = y2 - y1
    z = width / (x - y1) + width / (x - y2)
    return stable_logistic_neg(z)
end

function planck_taper_derivative(x, y1, y2)
    if x <= y1 || x >= y2
        return zero(x)
    end
    width = y2 - y1
    z = width / (x - y1) + width / (x - y2)
    dz = -width / (x - y1)^2 - width / (x - y2)^2
    return stable_logistic_neg_derivative(z) * dz
end

# Effective Love-number enhancement, Abac et al. Eq. (27). `Mf` is dimensionless.
function nrtidalv3_dynamical_love(model::NRTidalv3Model, Mf)
    s2mf = -2 * model.s2 * Float64(π) * Mf
    combined = exp(s2mf) * model.exps2s3
    love = model.exps2s3
    return 1 +
        (model.s1 - 1) / (1 + combined) -
        (model.s1 - 1) / (1 + love) -
        2 * Float64(π) * Mf * (model.s1 - 1) * model.s2 * love / (1 + love)^2
end

function nrtidalv3_dynamical_love_derivative(model::NRTidalv3Model, Mf)
    s2mf = -2 * model.s2 * Float64(π) * Mf
    negative = exp(-s2mf) / model.exps2s3
    love = model.exps2s3
    return (model.s1 - 1) * (2 * Float64(π)) * model.s2 * negative / (1 + negative)^2 -
        2 * Float64(π) * (model.s1 - 1) * model.s2 * love / (1 + love)^2
end

const NRTIDAL_PI_CBRT = cbrt(Float64(π))
const NRTIDAL_AMP_PREFAC = -18 * sqrt(Float64(π) / 5)

function nrtidalv3_pn_powers_from_v(v)
    x = v * v
    x2 = x * x
    x32 = x * v
    return x, x2, x * x2, x32, x32 * x
end

function nrtidalv3_pn_powers(Mf)
    return nrtidalv3_pn_powers_from_v(cbrt(Float64(π) * Mf))
end

function nrtidalv3_pade_ratio(x, x2, x3, x32, x52, n1, n32, n2, n52, n3, d1, d32)
    numerator = 1 + n1 * x + n32 * x32 + n2 * x2 + n52 * x52 + n3 * x3
    denominator = 1 + d1 * x + d32 * x32
    return numerator / denominator
end

# NR-tuned tidal phase before the post-merger Planck blend. `Mf` is dimensionless.
function nrtidalv3_nr_phase(Mf, model::NRTidalv3Model)
    x, x2, x3, x32, x52 = nrtidalv3_pn_powers(Mf)
    dyn = nrtidalv3_dynamical_love(model, Mf)
    ratioA = nrtidalv3_pade_ratio(
        x,
        x2,
        x3,
        x32,
        x52,
        model.n_1A,
        model.n_3over2A,
        model.n_2A,
        model.n_5over2A,
        model.n_3A,
        model.d_1A,
        model.d_3over2A,
    )
    ratioB = nrtidalv3_pade_ratio(
        x,
        x2,
        x3,
        x32,
        x52,
        model.n_1B,
        model.n_3over2B,
        model.n_2B,
        model.n_5over2B,
        model.n_3B,
        model.d_1B,
        model.d_3over2B,
    )
    return -model.c_NewtA * x52 * model.kappaA * dyn * ratioA -
        model.c_NewtB * x52 * model.kappaB * dyn * ratioB
end

# 7.5PN tidal phase used above the merger taper.
function nrtidalv3_pn_phase_from_v(v, model::NRTidalv3Model)
    x, x2, _, x32, x52 = nrtidalv3_pn_powers_from_v(v)
    phaseA = -model.c_NewtA *
        x52 *
        model.kappaA *
        (
            1 +
                model.c_1A * x +
                model.c_3over2A * x32 +
                model.c_2A * x2 +
                model.c_5over2A * x52
        )
    phaseB = -model.c_NewtB *
        x52 *
        model.kappaB *
        (
            1 +
                model.c_1B * x +
                model.c_3over2B * x32 +
                model.c_2B * x2 +
                model.c_5over2B * x52
        )
    return phaseA + phaseB
end

nrtidalv3_pn_phase(Mf, model::NRTidalv3Model) = nrtidalv3_pn_phase_from_v(
    cbrt(Float64(π) * Mf),
    model,
)

function nrtidalv3_spin_phase_from_v(v, x, model::NRTidalv3Model)
    return model.pfaN * (model.c2pn / v + model.c3pn * v + model.c3p5pn * x)
end

function nrtidalv3_spin_phase(Mf, model::NRTidalv3Model)
    v = cbrt(Float64(π) * Mf)
    return nrtidalv3_spin_phase_from_v(v, v * v, model)
end

# Tidal plus spin-tidal phase, with the NR/PN blend and no post-merger floor.
function nrtidalv3_phase_correction(Mf, model::NRTidalv3Model, Mf_merger)
    taper = planck_taper(Mf, 1.15 * Mf_merger, 1.35 * Mf_merger)
    tidal = nrtidalv3_nr_phase(Mf, model) * (1 - taper) +
        nrtidalv3_pn_phase(Mf, model) * taper
    return tidal + nrtidalv3_spin_phase(Mf, model)
end

function nrtidalv3_nr_dphase_body(
    c_newt,
    kappa,
    dyn,
    ddyn,
    n1,
    n32,
    n2,
    n52,
    n3,
    d1,
    d32,
    Mf,
)
    pi = Float64(π)
    pi23 = pi^(2 / 3)
    pi43 = pi^(4 / 3)
    pi53 = pi^(5 / 3)
    pi2 = pi * pi
    pi73 = pi^(7 / 3)
    pi83 = pi^(8 / 3)
    pi3 = pi2 * pi
    mf23 = Mf^(2 / 3)
    mf43 = mf23 * mf23
    mf53 = mf23 * Mf
    mf73 = mf43 * Mf
    mf83 = mf43 * mf43
    mf2 = Mf * Mf
    mf3 = mf2 * Mf
    numerator = 1 +
        pi23 * mf23 * n1 +
        pi * Mf * n32 +
        pi43 * mf43 * n2 +
        pi53 * mf53 * n52 +
        pi2 * mf2 * n3
    denominator = 1 + pi23 * mf23 * d1 + pi * Mf * d32
    from_love = -(c_newt * kappa * ddyn * pi53 * mf53 * numerator / denominator)
    brace = -5 -
        pi23 * mf23 * (3 * d1 + 7 * n1) -
        2 * pi * Mf * (d32 + 4 * n32) -
        pi43 * mf43 * (5 * d1 * n1 + 9 * n2) -
        2 * pi53 * mf53 * (2 * d32 * n1 + 3 * d1 * n32 + 5 * n52) -
        pi2 * mf2 * (7 * d1 * n2 + 11 * n3 + 5 * d32 * n32) -
        2 * pi73 * mf73 * (3 * d32 * n2 + 4 * d1 * n52) -
        pi83 * mf83 * (9 * d1 * n3 + 7 * d32 * n52) -
        2 * pi3 * mf3 * (4 * d32 * n3)
    from_pade = c_newt * kappa * dyn * pi53 * mf23 * brace / (3 * denominator * denominator)
    return from_love + from_pade
end

function nrtidalv3_pn_dphase_body(c_newt, kappa, c1, c32, c2, c52, Mf)
    pi = Float64(π)
    pi23 = pi^(2 / 3)
    pi43 = pi^(4 / 3)
    pi53 = pi^(5 / 3)
    mf23 = Mf^(2 / 3)
    mf53 = mf23 * Mf
    polynomial = 1 +
        pi23 * mf23 * c1 +
        pi * Mf * c32 +
        pi43 * Mf^(4 / 3) * c2 +
        pi53 * mf53 * c52
    dpolynomial = (2 / 3) * Mf^(-1 / 3) * pi23 * c1 +
        pi * c32 +
        (4 / 3) * Mf^(1 / 3) * pi43 * c2 +
        (5 / 3) * mf23 * pi53 * c52
    return -c_newt *
        kappa *
        ((5 / 3) * mf23 * pi53 * polynomial + mf53 * pi53 * dpolynomial)
end

function nrtidalv3_spin_dphase(Mf, model::NRTidalv3Model)
    pi = Float64(π)
    return model.pfaN *
        (-model.c2pn + model.c3pn * (pi * Mf)^(2 / 3)) /
        (3 * pi^(1 / 3) * Mf^(4 / 3)) +
        (2 * model.c3p5pn * model.pfaN * pi^(2 / 3)) / (3 * Mf^(1 / 3))
end

# d/d(Mf) of `nrtidalv3_phase_correction`, including the taper.
function nrtidalv3_phase_derivative(Mf, model::NRTidalv3Model, Mf_merger)
    dyn = nrtidalv3_dynamical_love(model, Mf)
    ddyn = nrtidalv3_dynamical_love_derivative(model, Mf)
    dnr = nrtidalv3_nr_dphase_body(
        model.c_NewtA,
        model.kappaA,
        dyn,
        ddyn,
        model.n_1A,
        model.n_3over2A,
        model.n_2A,
        model.n_5over2A,
        model.n_3A,
        model.d_1A,
        model.d_3over2A,
        Mf,
    ) +
        nrtidalv3_nr_dphase_body(
            model.c_NewtB,
            model.kappaB,
            dyn,
            ddyn,
            model.n_1B,
            model.n_3over2B,
            model.n_2B,
            model.n_5over2B,
            model.n_3B,
            model.d_1B,
            model.d_3over2B,
            Mf,
        )
    dpn = nrtidalv3_pn_dphase_body(
        model.c_NewtA,
        model.kappaA,
        model.c_1A,
        model.c_3over2A,
        model.c_2A,
        model.c_5over2A,
        Mf,
    ) +
        nrtidalv3_pn_dphase_body(
            model.c_NewtB,
            model.kappaB,
            model.c_1B,
            model.c_3over2B,
            model.c_2B,
            model.c_5over2B,
            Mf,
        )
    y1 = 1.15 * Mf_merger
    y2 = 1.35 * Mf_merger
    taper = planck_taper(Mf, y1, y2)
    dtaper = planck_taper_derivative(Mf, y1, y2)
    nr = nrtidalv3_nr_phase(Mf, model)
    pn = nrtidalv3_pn_phase(Mf, model)
    return nrtidalv3_spin_dphase(Mf, model) +
        dnr * (1 - taper) +
        dpn * taper -
        (nr - pn) * dtaper
end

# NRTidalv2 amplitude added to the black-hole baseline. `x = (π M f)^(2/3)`, `v = sqrt(x)`.
function nrtidal_amplitude_correction_from_v(v, x, kappa, amp0)
    x2 = x * x
    x4 = x2 * x2
    x134 = x2 * x * sqrt(v)
    numerator = 1 + 4.157407407407407 * x + 2519.111111111111 * x^2.89
    denominator = 1 + 13477.8073677 * x4
    return NRTIDAL_AMP_PREFAC * kappa * amp0 * x134 * (numerator / denominator)
end

function nrtidal_amplitude_correction(x, kappa, amp0)
    x2 = x * x
    x4 = x2 * x2
    x134 = x2 * x * sqrt(sqrt(x))
    numerator = 1 + 4.157407407407407 * x + 2519.111111111111 * x^2.89
    denominator = 1 + 13477.8073677 * x4
    return NRTIDAL_AMP_PREFAC * kappa * amp0 * x134 * (numerator / denominator)
end

# Floor the NR phase once it starts rising again after `0.9 f_merger` (Abac et al. Sec. IV G).
function nrtidalv3_freeze_minimum!(phase, frequencies, f_check)
    anchor = 0
    for i in 2:length(frequencies)
        if frequencies[i] >= f_check && phase[i] >= phase[i - 1]
            anchor = i - 1
            break
        end
    end
    anchor == 0 && return phase
    frozen = phase[anchor]
    for i in anchor:length(phase)
        phase[i] = frozen
    end
    return phase
end
