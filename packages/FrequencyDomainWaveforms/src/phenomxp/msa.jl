# GPL-2.0-or-later. Adapted from Ripple 0.5.1 (3a61e76), which adapts LALSimulation. See
# NOTICE.lalsuite for the upstream copyright holders and LICENSE.ripple for Ripple's MIT notice.
# This is a transliteration of the upstream code, with guards for AD where noted. Follow LAL's
# formulas and conventions; algebraically equivalent reformulations for numerical stability
# (cubic deflation, factored degenerate-root initialization) or AD are documented inline.

# Guards for AD at the domain edge of sqrt, acos, asin and atan2 (aligned or zero spins,
# equal masses). They agree with the plain functions where those are differentiable and
# return a zero value with zero partials where the derivative is singular. Dual numbers
# break ties in `==`, `>` and `>=` using their partials, so every test below is a strict
# `<` against `floatmin`, which depends on the value alone.
xp_iszero(x) = abs(x) < floatmin(Float64)
safe_sqrt(x) = x < floatmin(Float64) ? zero(x) : sqrt(x)
safe_acos(x) = 1 - x < floatmin(Float64) ?
    zero(x) :
    1 + x < floatmin(Float64) ? oftype(x, π) : acos(x)
safe_asin(x) = 1 - abs(x) < floatmin(Float64) ? copysign(oftype(x, π / 2), x) : asin(x)
safe_atan2(y, x) = xp_iszero(y) & xp_iszero(x) ? zero(y + x) : atan(y, x)
# Zero with the promoted type of the arguments, so that branches stay type stable.
xp_zero_like(args...) = zero(*(args...))

# Incomplete elliptic integral F via Carlson's duplication for RF, with a fixed 12 iterations
# so that the cost and the derivative are the same for every input.
function ellint_F(phi, k)
    s = sin(phi)
    x, y, z = cos(phi)^2, 1 - (k * s)^2, one(s)
    for _ in 1:12
        λ = sqrt(x * y) + sqrt(y * z) + sqrt(z * x)
        x, y, z = (x + λ) / 4, (y + λ) / 4, (z + λ) / 4
    end
    return s / sqrt((x + y + z) / 3)
end

# Jacobi amplitude by the descending Landen transformation, started from `a = 1` and
# `b = sqrt(1 - m)`. Each of the `n` steps replaces them by their arithmetic and geometric
# means, and the recursion ends early once `a` and `b` agree to 1e-15.
function xp_amplitude(u, a, b, n)
    (n == 0 || abs(a - b) < 1.0e-15) && return a * u
    φ = xp_amplitude(2u, (a + b) / 2, sqrt(a * b), n - 1)
    return (φ + asin(clamp((a - b) / (a + b) * sin(φ), -1, 1))) / 2
end

# Reproduces LAL's conversion of the masses to SI and back, so that the floating-point rounding
# of `q` and `eta` matches. Near equal masses this decides whether `q == 1` exactly, which the
# nearly degenerate cubic and the `1 - q^2` divisions are sensitive to.
function lal_mass_conventions(mass_1, mass_2)
    m1_SI = (mass_1 * MSUN_SI)
    m2_SI = (mass_2 * MSUN_SI)
    m1 = (m1_SI / MSUN_SI)
    m2 = (m2_SI / MSUN_SI)
    delta = abs(((m1 - m2) / (m1 + m2)))
    eta = min(abs((0.25 * (1.0 - (delta * delta)))), 0.25)
    Mtot = (m1 + m2)
    x1 = (m1 / Mtot)
    x2 = (m2 / Mtot)
    Mtot_SI_wf = ((m1 * MSUN_SI) + (m2 * MSUN_SI))
    return (m1_SI, m2_SI, eta, x1, x2, Mtot_SI_wf, Mtot)
end

# Multiple-scale analysis of the two-spin precession equations.
function xp_initialize_msa_system(
    mass_1,
    mass_2,
    chi1x,
    chi1y,
    chi1z,
    chi2x,
    chi2y,
    chi2z,
    reference_frequency,
)
    (mass_1_SI, mass_2_SI, eta, x1, x2, Mtot_SI_wf, _) = lal_mass_conventions(
        mass_1,
        mass_2,
    )
    eta2 = (eta * eta)
    eta3 = (eta * eta2)
    eta4 = (eta * eta3)
    inveta = (1.0 / eta)
    # Orbital frequency evolution through the default fifth-order expansion.
    domegadt_constants_NS = (
        96 / 5,
        -1486 / 35,
        -264 / 5,
        384π / 5,
        34103 / 945,
        13661 / 105,
        944 / 15,
    )
    domegadt_constants_SO = (-904 / 5, -120.0)
    domegadt_constants_SS = (
        (-494.0 / 5.0),
        (-1442.0 / 5.0),
        (-233.0 / 5.0),
        (-719.0 / 5.0),
    )
    q = (x2 / x1)
    delta_qq = ((1.0 - q) / (1.0 + q))
    Lhat = (0.0, 0.0, 1.0)
    S1v = (((chi1x * eta) / q), ((chi1y * eta) / q), ((chi1z * eta) / q))
    S2v = (((chi2x * eta) * q), ((chi2y * eta) * q), ((chi2z * eta) * q))
    S1_0_norm = xp_vector_l2_norm(S1v)
    S2_0_norm = xp_vector_l2_norm(S2v)
    piGM = (
        ((Float64(π) * (mass_1_SI + mass_2_SI)) * (6.6743e-11 / 299792458.0)) /
            (299792458.0 * 299792458.0)
    )
    v_0 = cbrt((piGM * reference_frequency))
    v_0_2 = (v_0 * v_0)
    L_0 = xp_vector_scalar(Lhat, (eta / v_0))
    dotS1L = xp_vector_dot_product(S1v, Lhat)
    dotS2L = xp_vector_dot_product(S2v, Lhat)
    dotS1S2 = xp_vector_dot_product(S1v, S2v)
    dotS1Ln = xp_iszero(S1_0_norm) ? zero(dotS1L) : dotS1L / S1_0_norm
    dotS2Ln = xp_iszero(S2_0_norm) ? zero(dotS2L) : dotS2L / S2_0_norm
    (
        constants_L_0,
        constants_L_1,
        constants_L_2,
        constants_L_3,
        constants_L_4,
    ) = compute_constants_L(eta, dotS1L, dotS2L, q)
    Seff = (((1.0 + q) * dotS1L) + ((1 + (1.0 / q)) * dotS2L))
    S0 = xp_vector_sum(S1v, S2v)
    J_0 = xp_vector_sum(L_0, S0)
    S_0_norm = xp_vector_l2_norm(S0)
    L_0_norm = xp_vector_l2_norm(L_0)
    J_0_norm = xp_vector_l2_norm(J_0)
    L0norm = L_0_norm
    J0norm = J_0_norm
    (S1_norm_2, S2_norm_2) = compute_spin_norm_squared(
        chi1x,
        chi1y,
        chi1z,
        chi2x,
        chi2y,
        chi2z,
        (mass_1_SI / Mtot_SI_wf),
        (mass_2_SI / Mtot_SI_wf),
    )
    (S32, Smi2, Spl2, roots_degenerate) = xp_roots_msa(
        L_0_norm,
        J_0_norm,
        S1_norm_2,
        S2_norm_2,
        q,
        eta,
        delta_qq,
        Seff,
        dotS1Ln,
        dotS2Ln,
        S_0_norm,
    )
    Spl2pSmi2 = (Spl2 + Smi2)
    Spl2mSmi2 = (Spl2 - Smi2)
    Spl = sqrt(Spl2)
    SAv2 = (0.5 * Spl2pSmi2)
    SAv = sqrt(SAv2)
    invSAv2 = (1.0 / SAv2)
    invSAv = (1.0 / SAv)
    c_1 = (((0.5 * (((J0norm * J0norm) - (L0norm * L0norm)) - SAv2)) / L_0_norm) * eta)
    c1_2 = (c_1 * c_1)
    c1 = c_1
    c1_over_eta = (c_1 / eta)
    omq2 = (1.0 - (q * q))
    equal_mass = xp_iszero(omq2)
    omq2_safe = (equal_mass ? one(omq2) : omq2)
    S1L_pav = (
        equal_mass ?
            zero(omq2) :
            (((c_1 * (1.0 + q)) - ((q * eta) * Seff)) / (eta * omq2_safe))
    )
    S2L_pav = (
        equal_mass ?
            zero(omq2) :
            ((-q * ((c_1 * (1.0 + q)) - (eta * Seff))) / (eta * omq2_safe))
    )
    a0 = (eta * domegadt_constants_NS[1])
    a2 = (eta * (domegadt_constants_NS[2] + (eta * domegadt_constants_NS[3])))
    a3 = (
        eta *
            (
                domegadt_constants_NS[4] +
                    xp_get_pn_beta(
                        domegadt_constants_SO[1],
                        domegadt_constants_SO[2],
                        dotS1L,
                        dotS2L,
                        q,
                    )
            )
    )
    a4 = (
        eta *
            (
                (
                    (
                        domegadt_constants_NS[5] +
                            (
                                eta *
                                    (
                                        domegadt_constants_NS[6] +
                                            (eta * domegadt_constants_NS[7])
                                    )
                            )
                    ) +
                        xp_get_pn_sigma(
                            domegadt_constants_SS[1],
                            domegadt_constants_SS[2],
                            inveta,
                            dotS1S2,
                            dotS1L,
                            dotS2L,
                        )
                ) +
                    xp_get_pn_tau(
                        domegadt_constants_SS[3],
                        domegadt_constants_SS[4],
                        q,
                        S1_norm_2,
                        S2_norm_2,
                        dotS1L,
                        dotS2L,
                        eta,
                    )
            )
    )
    a0_2 = (a0 * a0)
    a0_3 = (a0_2 * a0)
    a2_2 = (a2 * a2)
    g0 = (1 / a0)
    g2 = -(a2 / a0_2)
    g3 = -(a3 / a0_2)
    g4 = (-((a4 * a0) - a2_2) / a0_3)
    delta = delta_qq
    delta2 = (delta * delta)
    equal_mass_delta = xp_iszero(delta2)
    _delta2_safe = (equal_mass_delta ? one(delta2) : delta2)
    psi1 = (
        equal_mass_delta ?
            zero(delta2 * c_1 * Seff) :
            ((3.0 * (((2.0 * eta2) * Seff) - c_1)) / (eta * _delta2_safe))
    )
    c_1_over_nu = c1_over_eta
    c_1_over_nu_2 = (c_1_over_nu * c_1_over_nu)
    one_p_q_sq = ((1.0 + q) * (1.0 + q))
    Seff_2 = (Seff * Seff)
    q_2 = (q * q)
    one_m_q_sq = ((1.0 - q) * (1.0 - q))
    one_m_q2_2 = ((1.0 - q_2) * (1.0 - q_2))
    one_m_q_4 = (one_m_q_sq * one_m_q_sq)
    Del1 = ((4.0 * c_1_over_nu_2) * one_p_q_sq)
    Del2 = ((((8.0 * c_1_over_nu) * q) * (1.0 + q)) * Seff)
    Del3 = (4.0 * ((one_m_q2_2 * S1_norm_2) - (q_2 * Seff_2)))
    Del4 = (((4.0 * c_1_over_nu_2) * q_2) * one_p_q_sq)
    Del5 = ((((8.0 * c_1_over_nu) * q_2) * (1.0 + q)) * Seff)
    Del6 = (4.0 * ((one_m_q2_2 * S2_norm_2) - (q_2 * Seff_2)))
    Delta = safe_sqrt(abs((((Del1 - Del2) - Del3) * ((Del4 - Del5) - Del6))))
    u1 = ((3.0 * g2) / g0)
    one_m_q_4_zero = xp_iszero(one_m_q_4)
    _one_m_q_4_safe = (one_m_q_4_zero ? one(one_m_q_4) : one_m_q_4)
    u2 = (
        one_m_q_4_zero ?
            zero(one_m_q_4 * one_p_q_sq) :
            ((0.75 * one_p_q_sq) / _one_m_q_4_safe)
    )
    u3 = (((-20.0 * c_1_over_nu_2) * q_2) * one_p_q_sq)
    u4 = (
        (2.0 * one_m_q2_2) *
            (
                (((q * (2.0 + q)) * S1_norm_2) + ((1.0 + (2.0 * q)) * S2_norm_2)) -
                    ((2.0 * q) * SAv2)
            )
    )
    u5 = (((((2.0 * q_2) * ((7.0 + (6.0 * q)) + (7.0 * q_2))) * 2.0) * c_1_over_nu) * Seff)
    u6 = (((2.0 * q_2) * ((3.0 + (4.0 * q)) + (3.0 * q_2))) * Seff_2)
    u7 = (q * Delta)
    psi2 = (u1 + (u2 * ((((u3 + u4) + u5) - u6) + u7)))
    # Degenerate roots: xp_roots_msa returned Smi2 = S_0² and Spl2 = S_0² + 1e-9.
    # There cp, cm and aw are ~eta²·1e-9 remainders of O(S²·eta²) terms, so the
    # direct differences lose ~8 digits in Float64 (issue #176). The factored
    # forms are the same algebra: with u = c1/eta = S_L0 + du and
    # du = (S_0² - SAv2) / (2 L0) = -1e-9 / (4 L0), the remainders are carried
    # by the transverse (x/y) spin components, which do not cancel.
    degenerate = roots_degenerate && !xp_iszero(S_0_norm)
    Rm = degenerate ? oftype(Spl2, 1.0e-9) : (Spl2 - Smi2)
    Rm_2 = (Rm * Rm)
    if degenerate
        du = (-2.5e-10) / L_0_norm
        w = ((S0[1] * S0[1]) + (S0[2] * S0[2])) - (2 * du * (dotS1L + dotS2L)) - (du * du)
        cm = (eta2 * w)
        cp = (eta2 * (1.0e-9 + w))
        aw = (
            ((-3.0 * (1.0 + q)) / q) *
                eta2 *
                (
                    (
                        (1.0 - q) *
                            (
                                ((S1v[1] * S1v[1]) + (S1v[2] * S1v[2])) -
                                    ((S2v[1] * S2v[1]) + (S2v[2] * S2v[2]))
                            )
                    ) +
                        (
                            (1.0 + q) *
                                (((-2 * du) * ((x1 * dotS1L) + (x2 * dotS2L))) - (du * du))
                        )
                )
        )
    else
        cp = ((Spl2 * eta2) - c1_2)
        cm = ((Smi2 * eta2) - c1_2)
        S0m = (S1_norm_2 - S2_norm_2)
        aw = (
            ((-3.0 * (1.0 + q)) / q) *
                (
                    (((((2.0 * (1.0 + q)) * eta2) * Seff) * c_1) - ((1.0 + q) * c1_2)) +
                        (((1.0 - q) * eta2) * S0m)
                )
        )
    end
    cpcm = abs((cp * cm))
    sqrt_cpcm = safe_sqrt(cpcm)
    a1dD = (0.5 + (0.75 / eta))
    a2dD = ((-0.75 * Seff) / eta)
    D2RmSq = ((cp - sqrt_cpcm) / eta2)
    D4RmSq = ((((-0.5 * Rm) * sqrt_cpcm) / eta2) - ((cp / eta4) * (sqrt_cpcm - cp)))
    cw = (((3.0 / 32.0) / eta) * Rm_2)
    dw = ((4.0 * cp) - ((4.0 * D2RmSq) * eta2))
    hw = ((-2.0 * ((2.0 * D2RmSq) - Rm)) * c_1)
    fw = (((Rm * D2RmSq) - D4RmSq) - (0.25 * Rm_2))
    adD = (aw / dw)
    hdD = (hw / dw)
    cdD = (cw / dw)
    fdD = (fw / dw)
    gw = (((((3.0 / 16.0) / eta2) / eta) * Rm_2) * (c_1 - (eta2 * Seff)))
    gdD = (gw / dw)
    hdD_2 = (hdD * hdD)
    adDfdD = (adD * fdD)
    adDfdDhdD = (adDfdD * hdD)
    adDhdD_2 = (adD * hdD_2)
    Omegaz0 = (a1dD + adD)
    Omegaz1 = ((a2dD - (adD * Seff)) - (adD * hdD))
    Omegaz2 = (((((adD * hdD) * Seff) + cdD) - (adD * fdD)) + (adD * hdD_2))
    Omegaz3 = ((((adDfdD - cdD) - adDhdD_2) * (Seff + hdD)) + adDfdDhdD)
    Omegaz4 = (
        (((cdD + adDhdD_2) - (2.0 * adDfdD)) * (((hdD * Seff) + hdD_2) - fdD)) -
            ((adD * fdD) * fdD)
    )
    Omegaz0_coeff = ((3.0 * g0) * Omegaz0)
    Omegaz1_coeff = ((3.0 * g0) * Omegaz1)
    Omegaz2_coeff = (3.0 * ((g0 * Omegaz2) + (g2 * Omegaz0)))
    Omegaz3_coeff = (3.0 * (((g0 * Omegaz3) + (g2 * Omegaz1)) + (g3 * Omegaz0)))
    Omegaz4_coeff = (
        3.0 * ((((g0 * Omegaz4) + (g2 * Omegaz2)) + (g3 * Omegaz1)) + (g4 * Omegaz0))
    )
    c1oveta2 = (c_1 / eta2)
    Omegazeta0 = Omegaz0
    Omegazeta1 = (Omegaz1 + (Omegaz0 * c1oveta2))
    Omegazeta2 = (Omegaz2 + (Omegaz1 * c1oveta2))
    Omegazeta3 = ((Omegaz3 + (Omegaz2 * c1oveta2)) + gdD)
    Omegazeta4 = (((Omegaz4 + (Omegaz3 * c1oveta2)) - (gdD * Seff)) - (gdD * hdD))
    Omegazeta0_coeff = (-g0 * Omegazeta0)
    Omegazeta1_coeff = ((-1.5 * g0) * Omegazeta1)
    Omegazeta2_coeff = (-3.0 * ((g0 * Omegazeta2) + (g2 * Omegazeta0)))
    Omegazeta3_coeff = (3.0 * (((g0 * Omegazeta3) + (g2 * Omegazeta1)) + (g3 * Omegazeta0)))
    Omegazeta4_coeff = (
        3.0 *
            (
                (((g0 * Omegazeta4) + (g2 * Omegazeta2)) + (g3 * Omegazeta1)) +
                    (g4 * Omegazeta0)
            )
    )
    Omegaz5_coeff = 0.0
    Omegazeta5_coeff = 0.0
    psi0 = compute_psi0(
        Smi2,
        Spl2,
        S32,
        S_0_norm,
        v_0,
        v_0_2,
        psi1,
        psi2,
        g0,
        delta_qq,
        L_0,
        S1v,
        S2v,
    )
    condition = (abs((Spl2 - Smi2)) > 1.0e-5)

    vMSA = condition ?
        xp_msa_corrections(
            v_0,
            L_0_norm,
            J_0_norm,
            Seff,
            eta,
            eta3,
            inveta,
            Spl,
            Spl2,
            Smi2,
            Spl2mSmi2,
            S1_norm_2,
            S2_norm_2,
            S32,
            delta_qq,
            g0,
            psi0,
            psi1,
            psi2,
        ) :
        (
            xp_zero_like(v_0, Seff, eta, Spl2, Smi2, g0, psi0, psi1, psi2),
            xp_zero_like(v_0, Seff, eta, Spl2, Smi2, g0, psi0, psi1, psi2),
        )
    phiz_0_init = 0.0
    phiz_0 = xp_phiz_msa(
        v_0,
        J_0_norm,
        eta,
        inveta,
        eta2,
        eta4,
        c1,
        SAv,
        SAv2,
        invSAv,
        invSAv2,
        Omegaz0_coeff,
        Omegaz1_coeff,
        Omegaz2_coeff,
        Omegaz3_coeff,
        Omegaz4_coeff,
        Omegaz5_coeff,
        phiz_0_init,
    )
    zeta_0_init = 0.0
    zeta_0 = xp_zeta_msa(
        v_0,
        eta,
        Omegazeta0_coeff,
        Omegazeta1_coeff,
        Omegazeta2_coeff,
        Omegazeta3_coeff,
        Omegazeta4_coeff,
        Omegazeta5_coeff,
        zeta_0_init,
    )
    (vMSA_phiz, vMSA_zeta) = vMSA
    phiz_0 = (-phiz_0 - vMSA_phiz)
    zeta_0 = (-zeta_0 - vMSA_zeta)
    qq = q
    return (;
        eta,
        eta2,
        eta3,
        eta4,
        inveta,
        c1,
        c1_over_eta,
        SAv,
        SAv2,
        invSAv,
        invSAv2,
        constants_L_0,
        constants_L_1,
        constants_L_2,
        constants_L_3,
        constants_L_4,
        S1_norm_2,
        S2_norm_2,
        qq,
        delta_qq,
        Seff,
        dotS1Ln,
        dotS2Ln,
        S_0_norm,
        psi0,
        psi1,
        psi2,
        g0,
        Omegaz0_coeff,
        Omegaz1_coeff,
        Omegaz2_coeff,
        Omegaz3_coeff,
        Omegaz4_coeff,
        Omegaz5_coeff,
        phiz_0,
        Omegazeta0_coeff,
        Omegazeta1_coeff,
        Omegazeta2_coeff,
        Omegazeta3_coeff,
        Omegazeta4_coeff,
        Omegazeta5_coeff,
        zeta_0,
        S1L_pav,
        S2L_pav,
    )
end

function xp_roots_msa(
    LNorm,
    JNorm,
    S1_norm_2,
    S2_norm_2,
    qq,
    eta,
    delta_qq,
    Seff,
    dotS1Ln,
    dotS2Ln,
    S_0_norm,
)
    vBCD = xp_spin_evolution_coefficients_msa(
        LNorm,
        JNorm,
        S1_norm_2,
        S2_norm_2,
        qq,
        eta,
        delta_qq,
        Seff,
    )
    (B, C, D) = vBCD
    B2 = (B * B)
    B3 = (B2 * B)
    BC = (B * C)
    p = (C - (B2 / 3.0))
    qc = ((((2.0 / 27.0) * B3) - (BC / 3.0)) + D)
    sqrtarg = safe_sqrt(-p / 3)
    acosarg = ((1.5 * qc) / (p * sqrtarg))
    theta = (safe_acos(acosarg) / 3.0)
    cos_theta = cos(theta)
    # Degenerate spin evolution. LAL perturbs the upper root to regularize the azimuth.
    if isnan(theta) ||
            xp_iszero(abs(dotS1Ln) - 1) ||
            xp_iszero(abs(dotS2Ln) - 1) ||
            xp_iszero(S1_norm_2) ||
            xp_iszero(S2_norm_2)
        z = xp_zero_like(LNorm, JNorm, S1_norm_2, S2_norm_2, qq, eta, delta_qq, Seff)
        return (z, S_0_norm^2 + z, S_0_norm^2 + 1.0e-9 + z, true)
    end
    # Deflate the isolated cubic root before resolving a nearly coincident pair.
    tmp1 = (((2.0 * sqrtarg) * cos((theta - ((4.0 * Float64(π)) / 3.0)))) - (B / 3.0))
    tmp2 = (((2.0 * sqrtarg) * cos((theta - ((2.0 * Float64(π)) / 3.0)))) - (B / 3.0))
    tmp3 = (((2.0 * sqrtarg) * cos_theta) - (B / 3.0))
    hi = max(max(tmp1, tmp2), tmp3)
    lo = min(min(tmp1, tmp2), tmp3)
    mid = ((((tmp1 + tmp2) + tmp3) - hi) - lo)
    gap_hi = (hi - mid)
    gap_lo = (mid - lo)
    upper_pair_collides = (gap_hi <= gap_lo)
    r_iso = (upper_pair_collides ? lo : hi)
    sum_direct = (-B - r_iso)
    prod_direct = (C - (r_iso * sum_direct))
    r_iso_dominates = (abs(r_iso) > abs(sum_direct))
    r_iso_safe = (r_iso_dominates ? r_iso : 1.0)
    prod_deflated = (-D / r_iso_safe)
    sum_deflated = ((C - prod_deflated) / r_iso_safe)
    pair_sum = (r_iso_dominates ? sum_deflated : sum_direct)
    pair_prod = (r_iso_dominates ? prod_deflated : prod_direct)
    pair_diff = safe_sqrt(((pair_sum * pair_sum) - (4.0 * pair_prod)))
    pair_hi = (0.5 * (pair_sum + pair_diff))
    pair_lo = (0.5 * (pair_sum - pair_diff))
    S32 = (upper_pair_collides ? r_iso : pair_lo)
    Smi2 = (upper_pair_collides ? pair_lo : pair_hi)
    Spl2 = (upper_pair_collides ? pair_hi : r_iso)
    return (S32, abs(Smi2), abs(Spl2), false)
end

function xp_spin_evolution_coefficients_msa(
    LNorm,
    JNorm,
    S1_norm_2,
    S2_norm_2,
    qq,
    eta,
    delta_qq,
    Seff,
)
    JNorm2 = (JNorm * JNorm)
    LNorm2 = (LNorm * LNorm)
    S1Norm2 = S1_norm_2
    S2Norm2 = S2_norm_2
    q = qq
    delta = delta_qq
    deltaSq = (delta * delta)
    J2mL2 = (JNorm2 - LNorm2)
    J2mL2Sq = (J2mL2 * J2mL2)
    B_coeff = (
        (
            (
                ((((LNorm2 + S1Norm2) * q) + ((2.0 * LNorm) * Seff)) - (2.0 * JNorm2)) -
                    S1Norm2
            ) -
                S2Norm2
        ) +
            ((LNorm2 + S2Norm2) / q)
    )
    C_coeff = (
        (
            (
                (
                    (J2mL2Sq - (((2.0 * LNorm) * Seff) * J2mL2)) -
                        (((2.0 * ((1.0 - q) / q)) * LNorm2) * (S1Norm2 - (q * S2Norm2)))
                ) +
                    ((((4.0 * eta) * LNorm2) * Seff) * Seff)
            ) -
                ((((2.0 * delta) * (S1Norm2 - S2Norm2)) * Seff) * LNorm)
        ) +
            (((2.0 * ((1.0 - q) / q)) * ((q * S1Norm2) - S2Norm2)) * JNorm2)
    )
    D_coeff = (
        (
            ((((1.0 - q) / q) * (S2Norm2 - (q * S1Norm2))) * J2mL2Sq) +
                (((deltaSq * ((S1Norm2 - S2Norm2)^2)) * LNorm2) / eta)
        ) +
            (((((2.0 * delta) * LNorm) * Seff) * (S1Norm2 - S2Norm2)) * J2mL2)
    )
    return (B_coeff, C_coeff, D_coeff)
end

function xp_get_pn_sigma(a, b, inveta, dotS1S2, dotS1L, dotS2L)
    return (inveta * ((a * dotS1S2) - ((b * dotS1L) * dotS2L)))
end

function xp_get_pn_tau(a, b, qq, S1_norm_2, S2_norm_2, dotS1L, dotS2L, eta)
    return (
        (
            (qq * ((S1_norm_2 * a) - ((b * dotS1L) * dotS1L))) +
                (((a * S2_norm_2) - ((b * dotS2L) * dotS2L)) / qq)
        ) /
            eta
    )
end

function xp_get_pn_beta(a, b, dotS1L, dotS2L, qq)
    return ((dotS1L * (a + (b * qq))) + (dotS2L * (a + (b / qq))))
end

function compute_constants_L(eta, dotS1L, dotS2L, q)
    L_csts_nonspin = (
        (3.0 / 2.0),
        (1.0 / 6.0),
        (27.0 / 8.0),
        (-19.0 / 8.0),
        (1.0 / 24.0),
        (135.0 / 16.0),
        ((-6889.0 / 144.0) + (((41.0 / 24.0) * Float64(π)) * Float64(π))),
        (31.0 / 24.0),
        (7.0 / 1296.0),
    )
    L_csts_spinorbit = (
        (-14.0 / 6.0),
        (-3.0 / 2.0),
        (-11.0 / 2.0),
        (133.0 / 72.0),
        (-33.0 / 8.0),
        (7.0 / 4.0),
    )
    constants_L_0 = (L_csts_nonspin[1] + (eta * L_csts_nonspin[2]))
    constants_L_1 = xp_get_pn_beta(
        L_csts_spinorbit[1],
        L_csts_spinorbit[2],
        dotS1L,
        dotS2L,
        q,
    )
    constants_L_2 = (
        (L_csts_nonspin[3] + (eta * L_csts_nonspin[4])) + ((eta * eta) * L_csts_nonspin[5])
    )
    constants_L_3 = xp_get_pn_beta(
        (L_csts_spinorbit[3] + (L_csts_spinorbit[4] * eta)),
        (L_csts_spinorbit[5] + (L_csts_spinorbit[6] * eta)),
        dotS1L,
        dotS2L,
        q,
    )
    constants_L_4 = (
        (
            (L_csts_nonspin[6] + (L_csts_nonspin[7] * eta)) +
                ((L_csts_nonspin[8] * eta) * eta)
        ) +
            (((L_csts_nonspin[9] * eta) * eta) * eta)
    )
    return (constants_L_0, constants_L_1, constants_L_2, constants_L_3, constants_L_4)
end

function compute_spin_norm_squared(
    chi1x,
    chi1y,
    chi1z,
    chi2x,
    chi2y,
    chi2z,
    mass_1_fraction,
    mass_2_fraction,
)
    chi1_norm = safe_sqrt((((chi1x * chi1x) + (chi1y * chi1y)) + (chi1z * chi1z)))
    chi2_norm = safe_sqrt((((chi2x * chi2x) + (chi2y * chi2y)) + (chi2z * chi2z)))
    m1_2 = (mass_1_fraction * mass_1_fraction)
    m2_2 = (mass_2_fraction * mass_2_fraction)
    S1_norm = (abs(chi1_norm) * m1_2)
    S2_norm = (abs(chi2_norm) * m2_2)
    S1_norm_2 = (S1_norm * S1_norm)
    S2_norm_2 = (S2_norm * S2_norm)
    return (S1_norm_2, S2_norm_2)
end
function compute_psi0(Smi2, Spl2, S32, S_0_norm, v, v2, psi1, psi2, g0, delta, L, S1, S2)
    abs(Smi2 - Spl2) < 1.0e-5 && return zero(v)
    k = sqrt((Smi2 - Spl2) / (S32 - Spl2))
    b = clamp((S_0_norm^2 - Spl2) / (Smi2 - Spl2), 0, 1)
    volume = L[3] * (S1[1] * S2[2] - S1[2] * S2[1])
    return ellint_F(safe_asin(sign(volume) * safe_sqrt(b)), k) -
        xp_psiofv(v, v2, 0.0, psi1, psi2, g0, delta)
end

function xp_psiofv(v, v2, psi0, psi1, psi2, g0, delta_qq)
    return (
        psi0 - ((((0.75 * g0) * delta_qq) * ((1.0 + (psi1 * v)) + (psi2 * v2))) / (v2 * v))
    )
end

function xp_constants_c_msa(
    v,
    JNorm,
    Seff,
    eta,
    eta3,
    inveta,
    Spl2,
    Smi2,
    S1_norm_2,
    S2_norm_2,
    delta_qq,
)
    v2 = (v * v)
    v3 = (v * v2)
    v4 = (v2 * v2)
    v6 = (v3 * v3)
    JNorm2 = (JNorm * JNorm)
    x = (
        JNorm *
            (
                ((0.75 * (1.0 - (Seff * v))) * v2) *
                    (
                        (
                            (
                                (eta3 + (((4.0 * eta3) * Seff) * v)) -
                                    (
                                        (
                                            (2.0 * eta) *
                                                (
                                                    (JNorm2 - Spl2) +
                                                        (
                                                            (
                                                                2.0 *
                                                                    (S1_norm_2 - S2_norm_2)
                                                            ) *
                                                                delta_qq
                                                        )
                                                )
                                        ) *
                                            v2
                                    )
                            ) -
                                ((((4.0 * eta) * Seff) * (JNorm2 - Spl2)) * v3)
                        ) +
                            ((((JNorm2 - Spl2)^2) * v4) * inveta)
                    )
            )
    )
    y = (
        JNorm *
            (
                (
                    (
                        ((-1.5 * eta) * (Spl2 - Smi2)) *
                            (
                                (1.0 + ((2.0 * Seff) * v)) -
                                    (((JNorm2 - Spl2) * v2) * (inveta^2))
                            )
                    ) *
                        (1.0 - (Seff * v))
                ) *
                    v4
            )
    )
    z = (JNorm * ((((0.75 * inveta) * ((Spl2 - Smi2)^2)) * (1.0 - (Seff * v))) * v6))
    return (x, y, z)
end

function xp_constants_d_msa(LNorm, JNorm, Spl, Spl2, Smi2)
    LNorm2 = (LNorm * LNorm)
    JNorm2 = (JNorm * JNorm)
    x = (
        -(JNorm2 - ((LNorm + Spl) * (LNorm + Spl))) *
            (JNorm2 - ((LNorm - Spl) * (LNorm - Spl)))
    )
    y = ((-2.0 * (Spl2 - Smi2)) * ((JNorm2 + LNorm2) - Spl2))
    z = -((Spl2 - Smi2)^2)
    return (x, y, z)
end

function xp_psi_msa(v, v2, g0, delta_qq, psi1, psi2)
    return ((((-0.75 * g0) * delta_qq) * ((1.0 + (psi1 * v)) + (psi2 * v2))) / (v2 * v))
end

function xp_psi_dot_msa(v, Seff, inveta, Spl2, S32)
    v2 = (v * v)
    A_coeff = (((((-1.5 * v2) * v2) * v2) * (1.0 - (v * Seff))) * sqrt(inveta))
    psi_dot = ((0.5 * A_coeff) * sqrt((Spl2 - S32)))
    return psi_dot
end

function xp_msa_corrections(
    v,
    LNorm,
    JNorm,
    Seff,
    eta,
    eta3,
    inveta,
    Spl,
    Spl2,
    Smi2,
    Spl2mSmi2,
    S1_norm_2,
    S2_norm_2,
    S32,
    delta_qq,
    g0,
    psi0,
    psi1,
    psi2,
)
    v2 = (v * v)
    c_vec = xp_constants_c_msa(
        v,
        JNorm,
        Seff,
        eta,
        eta3,
        inveta,
        Spl2,
        Smi2,
        S1_norm_2,
        S2_norm_2,
        delta_qq,
    )
    d_vec = xp_constants_d_msa(LNorm, JNorm, Spl, Spl2, Smi2)
    (c0, c2, c4) = c_vec
    (d0, d2, d4) = d_vec
    two_d0 = (2.0 * d0)
    sd = safe_sqrt(abs(((d2 * d2) - ((4.0 * d0) * d4))))
    A_theta_L = (0.5 * (((JNorm / LNorm) + (LNorm / JNorm)) - (Spl2 / (JNorm * LNorm))))
    B_theta_L = ((0.5 * Spl2mSmi2) / (JNorm * LNorm))
    nc_num = (2.0 * ((d0 + d2) + d4))
    nc_denom = ((two_d0 + d2) + sd)
    nc = (nc_num / nc_denom)
    nd = (nc_denom / two_d0)
    sqrt_nc = safe_sqrt(abs(nc))
    sqrt_nd = safe_sqrt(abs(nd))
    psi = (xp_psi_msa(v, v2, g0, delta_qq, psi1, psi2) + psi0)
    psi_dot = xp_psi_dot_msa(v, Seff, inveta, Spl2, S32)
    tan_psi = tan(psi)
    atan_psi = atan(tan_psi)
    C2den = (((2.0 * d0) * sd) * ((d0 + d2) + d4))

    phiz_0_MSA_Cphi_term = (
        xp_iszero(nc - 1) ?
            xp_zero_like(c0, c2, c4, d0, d2, d4, v) :
            (
                (
                    (
                        abs(
                            (
                                (
                                    (
                                        ((c4 * d0) * (((2 * d0) + d2) + sd)) -
                                            ((c2 * d0) * ((d2 + (2.0 * d4)) - sd))
                                    ) -
                                        (c0 * (((2 * d0) * d4) - ((d2 + d4) * (d2 - sd))))
                                ) /
                                    C2den
                            ),
                        ) *
                            (sqrt_nc / (nc - 1.0))
                    ) *
                        (atan_psi - atan((sqrt_nc * tan_psi)))
                ) /
                    psi_dot
            )
    )
    phiz_0_MSA_Dphi_term = (
        xp_iszero(nd - 1) ?
            xp_zero_like(c0, c2, c4, d0, d2, d4, v) :
            (
                (
                    (
                        (
                            abs(
                                (
                                    (
                                        ((-c4 * d0) * (((2 * d0) + d2) - sd)) +
                                            ((c2 * d0) * ((d2 + (2.0 * d4)) + sd))
                                    ) -
                                        (c0 * (-((2 * d0) * d4) + ((d2 + d4) * (d2 + sd))))
                                ),
                            ) /
                                C2den
                        ) *
                            (sqrt_nd / (nd - 1.0))
                    ) *
                        (atan_psi - atan((sqrt_nd * tan_psi)))
                ) /
                    psi_dot
            )
    )
    vMSA_x = (phiz_0_MSA_Cphi_term + phiz_0_MSA_Dphi_term)
    vMSA_y = (
        (A_theta_L * vMSA_x) +
            (
                ((2.0 * B_theta_L) * d0) *
                    (
                        (phiz_0_MSA_Cphi_term / (sd - d2)) -
                            (phiz_0_MSA_Dphi_term / (sd + d2))
                    )
            )
    )
    # A NaN correction is dropped instead of falling back to post-Newtonian angles. It also drops
    # the derivative. See the limitations in the package README.
    vMSA_x = (isnan(vMSA_x) ? zero(vMSA_x) : vMSA_x)
    vMSA_y = (isnan(vMSA_y) ? zero(vMSA_y) : vMSA_y)
    return (vMSA_x, vMSA_y)
end

function xp_phiz_msa(
    v,
    JNorm,
    eta,
    inveta,
    eta2,
    eta4,
    c1,
    SAv,
    SAv2,
    invSAv,
    invSAv2,
    Omegaz0_coeff,
    Omegaz1_coeff,
    Omegaz2_coeff,
    Omegaz3_coeff,
    Omegaz4_coeff,
    Omegaz5_coeff,
    phiz_0,
)
    invv = (1.0 / v)
    invv2 = (invv * invv)
    LNewt = (eta / v)
    c12 = (c1 * c1)
    inveta2 = (inveta * inveta)
    inveta3 = (inveta2 * inveta)
    inveta4 = (inveta2 * inveta2)
    invSAv3 = (invSAv2 * invSAv)
    invSAv4 = (invSAv2 * invSAv2)
    invSAv5 = (invSAv4 * invSAv)
    log1 = log(abs(((c1 + (JNorm * eta)) + (eta * LNewt))))
    log2 = log(abs(((c1 + ((JNorm * SAv) * v)) + (SAv2 * v))))
    phiz_0_coeff = (
        (
            (JNorm * inveta4) *
                (
                    (((0.5 * c12) - (((c1 * eta2) * invv) / 6.0)) - ((SAv2 * eta2) / 3.0)) -
                        ((eta4 * invv2) / 3.0)
                )
        ) -
            ((((0.5 * c1) * inveta) * ((c12 * inveta4) - (SAv2 * inveta2))) * log1)
    )
    phiz_1_coeff = (
        (((-0.5 * JNorm) * inveta2) * (c1 + (eta * LNewt))) +
            (((0.5 * inveta3) * (c12 - (eta2 * SAv2))) * log1)
    )
    phiz_2_coeff = ((-JNorm + (SAv * log2)) - ((c1 * log1) * inveta))
    phiz_3_coeff = (((JNorm * v) - (eta * log1)) + ((c1 * log2) * invSAv))
    phiz_4_coeff = (
        ((((0.5 * JNorm) * invSAv2) * v) * (c1 + (v * SAv2))) -
            (((0.5 * invSAv3) * (c12 - (eta2 * SAv2))) * log2)
    )
    phiz_5_coeff = (
        (
            (-JNorm * v) *
                (
                    (
                        (((0.5 * c12) * invSAv4) - (((c1 * v) * invSAv2) / 6.0)) -
                            ((v * v) / 3.0)
                    ) -
                        ((eta2 * invSAv2) / 3.0)
                )
        ) +
            ((((0.5 * c1) * invSAv5) * (c12 - (eta2 * SAv2))) * log2)
    )
    phiz_out = (
        (
            (
                (
                    (
                        ((phiz_0_coeff * Omegaz0_coeff) + (phiz_1_coeff * Omegaz1_coeff)) +
                            (phiz_2_coeff * Omegaz2_coeff)
                    ) +
                        (phiz_3_coeff * Omegaz3_coeff)
                ) +
                    (phiz_4_coeff * Omegaz4_coeff)
            ) +
                (phiz_5_coeff * Omegaz5_coeff)
        ) +
            phiz_0
    )
    phiz_out = isnan(phiz_out) ? zero(phiz_out) : phiz_out
    return phiz_out
end

function xp_zeta_msa(
    v,
    eta,
    Omegazeta0_coeff,
    Omegazeta1_coeff,
    Omegazeta2_coeff,
    Omegazeta3_coeff,
    Omegazeta4_coeff,
    Omegazeta5_coeff,
    zeta_0,
)
    invv = (1.0 / v)
    invv2 = (invv * invv)
    invv3 = (invv * invv2)
    v2 = (v * v)
    logv = log(v)
    zeta_out = (
        (
            eta *
                (
                    (
                        (
                            (
                                ((Omegazeta0_coeff * invv3) + (Omegazeta1_coeff * invv2)) +
                                    (Omegazeta2_coeff * invv)
                            ) +
                                (Omegazeta3_coeff * logv)
                        ) +
                            (Omegazeta4_coeff * v)
                    ) +
                        (Omegazeta5_coeff * v2)
                )
        ) +
            zeta_0
    )
    zeta_out = isnan(zeta_out) ? zero(zeta_out) : zeta_out
    return zeta_out
end

function xp_vector_sum(v1, v2)
    return v1 .+ v2
end

function xp_vector_l2_norm(v1)
    dot_product = (((v1[1] * v1[1]) + (v1[2] * v1[2])) + (v1[3] * v1[3]))
    return safe_sqrt(dot_product)
end

function xp_vector_scalar(v1, a)
    v2 = ((a * v1[1]), (a * v1[2]), (a * v1[3]))
    return v2
end

function xp_jnorm_msa(LNorm, c1_over_eta, SAv2)
    JNorm2 = (((LNorm * LNorm) + ((2.0 * LNorm) * c1_over_eta)) + SAv2)
    return sqrt(JNorm2)
end

function xp_l_norm_3pn_of_v(
    v,
    L_norm,
    constants_L_0,
    constants_L_1,
    constants_L_2,
    constants_L_3,
    constants_L_4,
)
    v2 = (v * v)
    L_norm3PN = (
        L_norm *
            (
                1.0 +
                    (
                        v2 *
                            (
                                (constants_L_0 + (v * constants_L_1)) +
                                    (
                                        v2 *
                                            (
                                                (constants_L_2 + (v * constants_L_3)) +
                                                    (v2 * constants_L_4)
                                            )
                                    )
                            )
                    )
            )
    )
    return L_norm3PN
end

# Evaluate the nutation and secular angles at v = (2πMf/m)^(1/3).
function xp_phi_zeta_costhetal_msa(v, msa)
    (;
        eta,
        eta2,
        eta3,
        eta4,
        inveta,
        c1,
        c1_over_eta,
        SAv,
        SAv2,
        invSAv,
        invSAv2,
        constants_L_0,
        constants_L_1,
        constants_L_2,
        constants_L_3,
        constants_L_4,
        S1_norm_2,
        S2_norm_2,
        qq,
        delta_qq,
        Seff,
        dotS1Ln,
        dotS2Ln,
        S_0_norm,
        psi0,
        psi1,
        psi2,
        g0,
        Omegaz0_coeff,
        Omegaz1_coeff,
        Omegaz2_coeff,
        Omegaz3_coeff,
        Omegaz4_coeff,
        Omegaz5_coeff,
        phiz_0,
        Omegazeta0_coeff,
        Omegazeta1_coeff,
        Omegazeta2_coeff,
        Omegazeta3_coeff,
        Omegazeta4_coeff,
        Omegazeta5_coeff,
        zeta_0,
    ) = msa
    L_norm = (eta / v)
    J_norm = xp_jnorm_msa(L_norm, c1_over_eta, SAv2)
    L_norm3PN = xp_l_norm_3pn_of_v(
        v,
        L_norm,
        constants_L_0,
        constants_L_1,
        constants_L_2,
        constants_L_3,
        constants_L_4,
    )
    J_norm3PN = xp_jnorm_msa(L_norm3PN, c1_over_eta, SAv2)
    (S32, Smi2, Spl2, _) = xp_roots_msa(
        L_norm,
        J_norm,
        S1_norm_2,
        S2_norm_2,
        qq,
        eta,
        delta_qq,
        Seff,
        dotS1Ln,
        dotS2Ln,
        S_0_norm,
    )
    Spl2mSmi2 = (Spl2 - Smi2)
    Spl = sqrt(Spl2)
    SNorm = xp_snorm_msa(v, Smi2, Spl2, S32, psi0, psi1, psi2, g0, delta_qq)
    phiz_MSA, zeta_MSA = if abs(Smi2 - Spl2) > 1.0e-5
        xp_msa_corrections(
            v,
            L_norm,
            J_norm,
            Seff,
            eta,
            eta3,
            inveta,
            Spl,
            Spl2,
            Smi2,
            Spl2mSmi2,
            S1_norm_2,
            S2_norm_2,
            S32,
            delta_qq,
            g0,
            psi0,
            psi1,
            psi2,
        )
    else
        z = xp_zero_like(v, Seff, eta, Spl2, Smi2, g0, psi0, psi1, psi2)
        (z, z)
    end
    phiz = xp_phiz_msa(
        v,
        J_norm,
        eta,
        inveta,
        eta2,
        eta4,
        c1,
        SAv,
        SAv2,
        invSAv,
        invSAv2,
        Omegaz0_coeff,
        Omegaz1_coeff,
        Omegaz2_coeff,
        Omegaz3_coeff,
        Omegaz4_coeff,
        Omegaz5_coeff,
        phiz_0,
    )
    zeta = xp_zeta_msa(
        v,
        eta,
        Omegazeta0_coeff,
        Omegazeta1_coeff,
        Omegazeta2_coeff,
        Omegazeta3_coeff,
        Omegazeta4_coeff,
        Omegazeta5_coeff,
        zeta_0,
    )
    cos_theta_L = xp_costhetalj(L_norm3PN, J_norm3PN, SNorm)
    return ((phiz + phiz_MSA), (zeta + zeta_MSA), cos_theta_L)
end

function xp_costhetalj(L_norm, J_norm, S_norm)
    costhetaLJ = ((0.5 * (((J_norm^2) + (L_norm^2)) - (S_norm^2))) / (L_norm * J_norm))
    costhetaLJ = clamp(costhetaLJ, -1.0, 1.0)
    return costhetaLJ
end

function xp_snorm_msa(v, Smi2, Spl2, S32, psi0, psi1, psi2, g0, delta_qq)
    v2 = (v * v)
    cancel_condition = (abs((Smi2 - Spl2)) < 1.0e-5)

    cancel_condition && return sqrt(Spl2)
    m = ((Smi2 - Spl2) / (S32 - Spl2))
    psi = xp_psiofv(v, v2, psi0, psi1, psi2, g0, delta_qq)
    sn = sin(xp_amplitude(psi, one(m), safe_sqrt(1 - m), 10))
    SNorm2 = (Spl2 + (((Smi2 - Spl2) * sn) * sn))
    return sqrt(SNorm2)
end

function xp_vector_dot_product(v1, v2)
    return (((v1[1] * v2[1]) + (v1[2] * v2[2])) + (v1[3] * v2[3]))
end

function compute_thetaJN_kappa_and_zeta(
    mass_1,
    mass_2,
    chi1x,
    chi1y,
    chi1z,
    chi2x,
    chi2y,
    chi2z,
    LRef,
    phiRef_In,
    inclination,
)
    mass1_2 = (mass_1 * mass_1)
    mass2_2 = (mass_2 * mass_2)
    J0x_Sf = ((mass1_2 * chi1x) + (mass2_2 * chi2x))
    J0y_Sf = ((mass1_2 * chi1y) + (mass2_2 * chi2y))
    J0z_Sf = (((mass1_2 * chi1z) + (mass2_2 * chi2z)) + LRef)
    J0_Sf = (J0x_Sf, J0y_Sf, J0z_Sf)
    J0 = sqrt((((J0x_Sf * J0x_Sf) + (J0y_Sf * J0y_Sf)) + (J0z_Sf * J0z_Sf)))
    thetaJ_Sf = ((J0 < 1.0e-10) ? zero(J0z_Sf) : safe_acos(J0z_Sf / J0))
    MAX_TOL_ATAN = 1.0e-15
    tol_condition = ((abs(J0x_Sf) < MAX_TOL_ATAN) & (abs(J0y_Sf) < MAX_TOL_ATAN))
    phiJ_Sf = get_phiJ_Sf(tol_condition, J0_Sf)
    Nx_Sf = (sin(inclination) * cos(((Float64(π) / 2.0) - phiRef_In)))
    Ny_Sf = (sin(inclination) * sin(((Float64(π) / 2.0) - phiRef_In)))
    Nz_Sf = cos(inclination)
    N_Sf = (Nx_Sf, Ny_Sf, Nz_Sf)
    vout = xp_rotate_z(-phiJ_Sf, N_Sf)
    vout = xp_rotate_y(-thetaJ_Sf, vout)
    kappa = XLALSimIMRPhenomXatan2tol(vout[2], vout[1], MAX_TOL_ATAN)
    (thetaJN, Nz_Jf, Nx_Jf) = thetaJN_Nz_Nx_1_6_7(N_Sf, J0_Sf, J0)
    Xx_Sf = (-cos(inclination) * sin(phiRef_In))
    Xy_Sf = (-cos(inclination) * cos(phiRef_In))
    Xz_Sf = +sin(inclination)
    v = (Xx_Sf, Xy_Sf, Xz_Sf)
    vout = xp_rotate_z(-phiJ_Sf, v)
    vout = xp_rotate_y(-thetaJ_Sf, vout)
    vout = xp_rotate_z(-kappa, vout)
    (PArun_Jf, QArun_Jf) = PQ_Arun_1_6_7(Nx_Jf, Nz_Jf)
    XdotPArun = (
        ((vout[1] * PArun_Jf[1]) + (vout[2] * PArun_Jf[2])) + (vout[3] * PArun_Jf[3])
    )
    XdotQArun = (
        ((vout[1] * QArun_Jf[1]) + (vout[2] * QArun_Jf[2])) + (vout[3] * QArun_Jf[3])
    )
    zeta_polarization = safe_atan2(XdotQArun, XdotPArun)
    return (; thetaJN, Nz_Jf, Nx_Jf, phiJ_Sf, kappa, zeta_polarization)
end

function PQ_Arun_1_6_7(Nx_Jf, Nz_Jf)
    PArunx_Jf = Nz_Jf
    PAruny_Jf = 0.0
    PArunz_Jf = -Nx_Jf
    QArunx_Jf = 0.0
    QAruny_Jf = 1.0
    QArunz_Jf = 0.0
    return ((PArunx_Jf, PAruny_Jf, PArunz_Jf), (QArunx_Jf, QAruny_Jf, QArunz_Jf))
end

function thetaJN_Nz_Nx_1_6_7(N_Sf, J0_Sf, J0)
    J0dotN = (((J0_Sf[1] * N_Sf[1]) + (J0_Sf[2] * N_Sf[2])) + (J0_Sf[3] * N_Sf[3]))
    cos_thetaJN = ((J0 < 1.0e-10) ? one(J0dotN) : (J0dotN / J0))
    thetaJN = safe_acos(cos_thetaJN)
    Nz_Jf = cos(thetaJN)
    Nx_Jf = sin(thetaJN)
    return (thetaJN, Nz_Jf, Nx_Jf)
end

function get_phiJ_Sf(tol_condition, J0_Sf)
    phiJ_Sf = (tol_condition ? zero(J0_Sf[1] + J0_Sf[2]) : atan(J0_Sf[2], J0_Sf[1]))
    return phiJ_Sf
end

function xp_l_coefficients(eta, eta2, chi1L, chi2L, delta, power_of_lalpi_2)
    L0 = 1.0
    L1 = 0.0
    L2 = ((3.0 / 2.0) + (eta / 6.0))
    L3 = (
        (
            (-7 * (((chi1L + chi2L) + (chi1L * delta)) - (chi2L * delta))) +
                ((5 * (chi1L + chi2L)) * eta)
        ) /
            6.0
    )
    L4 = ((81 + ((-57 + eta) * eta)) / 24.0)
    L5 = (
        (
            (
                (
                    (-1650 * (((chi1L + chi2L) + (chi1L * delta)) - (chi2L * delta))) +
                        ((1336 * (chi1L + chi2L)) * eta)
                ) +
                    (((511 * (chi1L - chi2L)) * delta) * eta)
            ) +
                ((28 * (chi1L + chi2L)) * eta2)
        ) /
            600.0
    )
    L6 = (
        (
            10935 +
                (eta * (((-62001 + (1674 * eta)) + (7 * eta2)) + (2214 * power_of_lalpi_2)))
        ) /
            1296.0
    )
    L7 = 0.0
    L8 = 0.0
    L8L = 0.0
    return (L0, L1, L2, L3, L4, L5, L6, L7, L8, L8L)
end

function xp_rotate_z(angle, v)
    cosa = cos(angle)
    sina = sin(angle)
    vx = v[1]
    vy = v[2]
    vz = v[3]
    vx_rot = ((vx * cosa) - (vy * sina))
    vy_rot = ((vx * sina) + (vy * cosa))
    vz_rot = vz
    return (vx_rot, vy_rot, vz_rot)
end

function xp_rotate_y(angle, v)
    cosa = cos(angle)
    sina = sin(angle)
    vx = v[1]
    vy = v[2]
    vz = v[3]
    vx_rot = ((vx * cosa) + (vz * sina))
    vy_rot = vy
    vz_rot = ((-vx * sina) + (vz * cosa))
    return (vx_rot, vy_rot, vz_rot)
end

function XLALSimIMRPhenomXLPNAnsatz(v, LNorm, L0, L1, L2, L3, L4, L5, L6, L7, L8, L8L)
    x = (v * v)
    x2 = (x * x)
    x3 = (x * x2)
    x4 = (x * x3)
    sqx = sqrt(x)
    return (
        LNorm *
            (
                (
                    (
                        (
                            (
                                (
                                    (((L0 + (L1 * sqx)) + (L2 * x)) + (L3 * (x * sqx))) +
                                        (L4 * x2)
                                ) +
                                    (L5 * (x2 * sqx))
                            ) +
                                (L6 * x3)
                        ) +
                            (L7 * (x3 * sqx))
                    ) +
                        (L8 * x4)
                ) +
                    ((L8L * x4) * log(x))
            )
    )
end

function XLALSimIMRPhenomXatan2tol(vy, vx, tol)
    cond = ((abs(vy) < tol) & (abs(vx) < tol))
    return (cond ? zero(vy + vx) : atan(vy, vx))
end
