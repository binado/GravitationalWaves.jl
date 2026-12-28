# GPL-2.0-or-later. Adapted from Ripple 0.5.1 (3a61e76), which adapts LALSimulation. See
# NOTICE.lalsuite for the upstream copyright holders and LICENSE.ripple for Ripple's MIT notice.
# This is a transliteration of the upstream code, with guards for AD where noted. Keep LAL's
# operation order when editing.

# Copy of tuple `t` with entry `i` replaced by `x`. Stands in for `Base.setindex`, which is not
# public API.
_tuple_set(t::Tuple, x, i::Integer) = ntuple(j -> j == i ? x : t[j], Val(length(t)))

const _QNM_FRING = (
    evaluate_QNMfit_fring21,
    evaluate_QNMfit_fring33,
    evaluate_QNMfit_fring32,
    evaluate_QNMfit_fring44,
)
const _QNM_FDAMP = (
    evaluate_QNMfit_fdamp21,
    evaluate_QNMfit_fdamp33,
    evaluate_QNMfit_fdamp32,
    evaluate_QNMfit_fdamp44,
)

# Position of the (ell, emm) mode in the QNM fit tables and the amplitude prefactors.
function xhm_mode_index(ell, emm)
    (ell, emm) == (2, 1) && return 0
    (ell, emm) == (3, 3) && return 1
    (ell, emm) == (3, 2) && return 2
    (ell, emm) == (4, 4) && return 3
    throw(ArgumentError(
        "unsupported higher mode (ell, emm) = ($ell, $emm); expected (2,1), (3,3), (3,2) or (4,4)",
    ))
end

function xhm_set_waveform_variables(ell, emm, pWF22)
    modeInt = xhm_mode_index(ell, emm)
    afinal = pWF22.afinal
    finmass = pWF22.finmass
    fRING = (_QNM_FRING[modeInt + 1](afinal) / finmass)
    fDAMP = (_QNM_FDAMP[modeInt + 1](afinal) / finmass)
    fMECOlm = ((pWF22.fMECO * emm) / 2.0)
    return (;
        ell,
        emm,
        modeTag = ell * 10 + emm,
        modeInt,
        fRING,
        fDAMP,
        fMECOlm,
        MixingOn = ell == 3 && emm == 2,
        etaEMR = 0.05,
    )
end

# Fit the intermediate strain as f^(-7/6) times a polynomial in the
# normalized frequency. The end rows may constrain the strain derivative.
function xhm_rows(freqs::NTuple{N, Any}, deriv) where {N}
    width = last(freqs) - first(freqs)
    return xhm_amp_row.(freqs, deriv, first(freqs), width, Val(N))
end

function xhm_amp_row(f, d, f0, width, ::Val{N}) where {N}
    t = (f - f0) / width
    return xhm_amp_entry.(ntuple(identity, Val(N)), f, d, t, width)
end

function xhm_amp_entry(i, f, d, t, width)
    j = i - 1
    v = t^j
    dv = j == 0 ? zero(t) : j * t^(j - 1) / width
    return f^(-7 / 6) * (d ? dv - 7v / (6f) : v)
end

function xhm_slope(fun, f, coeffs)
    h = 1.0e-6
    return (
        fun(f - 2h, coeffs) -
            8fun(f - h, coeffs) +
            8fun(f + h, coeffs) -
            fun(f + 2h, coeffs)
    ) /
        (12h)
end

function xhm_inspiral_strain(f, coeffs)
    (; PNgf, pn_coeffs, rho1, rho2, rho3, fIN, ampNorm) = coeffs
    v = _xhm_insp_rescaled(f, PNgf, pn_coeffs, rho1, rho2, rho3, fIN)
    return ampNorm * f^(-7.0 / 6.0) * v
end

xhm_mixed_amp(f, rd) = abs(xhm_mixed_ringdown(f, rd))

function xhm_inspiral_phase(f, ins, emm, eta, LambdaPN)
    return (emm * 0.5) / eta * xas_inspiral_phase(ins, 2 * f / emm) + LambdaPN * f
end

function xhm_spheroidal_row(f, fRING, fDAMP)
    ffm2 = 1.0 / (f * f)
    L = fDAMP / (fDAMP^2 + (f - fRING)^2)
    return (1.0, L, ffm2, ffm2 * ffm2)
end

function xhm_phase_row(f, fRING, fDAMP)
    ffm1 = 1.0 / f
    ffm2 = ffm1 * ffm1
    return (1.0, fDAMP / (fDAMP^2 + (f - fRING)^2), ffm1, ffm2, ffm2 * ffm2)
end

function xhm_phase_row_32(f, fRING, fDAMP)
    row = xhm_phase_row(f, fRING, fDAMP)
    return (row..., row[3] * row[4])
end

function xhm_dphase_row_32(f, fRING, fDAMP)
    ffm1 = 1.0 / f
    ffm2 = ffm1 * ffm1
    ffm3 = ffm2 * ffm1
    ffm4 = ffm2 * ffm2
    ffm5 = ffm3 * ffm2
    dL = -2.0 * fDAMP * (f - fRING) / (fDAMP^2 + (f - fRING)^2)^2
    return (0.0, dL, -ffm2, -2.0 * ffm3, -4.0 * ffm5, -3.0 * ffm4)
end

function _xhm_get_spheroidal_coeffs(pWFHM, pWF22, t0, phifRef)
    eta = pWF22.eta
    STotR = pWF22.STotR
    dchi = pWF22.dchi
    delta = pWF22.delta
    chi1L = pWF22.chi1L
    chi2L = pWF22.chi2L

    phase_coeffs = pWF22.phase_coeffs

    fRING32 = pWFHM.fRING
    fDAMP32 = pWFHM.fDAMP
    fRING22 = pWF22.fRING22
    fDAMP22 = pWF22.fDAMP22
    f_collocpts = (
        fRING22,
        (fRING32 - (1.5 * fDAMP32)),
        (fRING32 - (0.5 * fDAMP32)),
        (fRING32 + (0.5 * fDAMP32)),
    )
    vals = _xhm_rd_phase_32_collocpts(eta, STotR, dchi, delta, chi1L, chi2L)

    A = xhm_spheroidal_row.(f_collocpts, fRING32, fDAMP32)
    sol = xas_solve(A, vals)
    alpha0_S = sol[1]
    alphaL_S = sol[2]
    alpha2_S = sol[3]
    alpha4_S = sol[4]
    frefTS = (fRING22 + fDAMP22)
    tshift = _xhm_rd_phase_32_spheroidal_time_shift(eta, STotR, dchi, delta)
    dphi22_frefTS = (xas_dphase(phase_coeffs, frefTS) + t0)
    dphi32_frefTS = _xhm_rd_phase_spheroidal_deriv(
        frefTS,
        alpha0_S,
        alphaL_S,
        alpha2_S,
        alpha4_S,
        fRING32,
        fDAMP32,
    )
    alpha0_S = (((alpha0_S + dphi22_frefTS) + tshift) - dphi32_frefTS)
    frefPS = fRING22
    phi22_frefPS = ((phenomxas_phase(phase_coeffs, frefPS) + (t0 * frefPS)) + phifRef)
    phishift = _xhm_rd_phase_32_spheroidal_phase_shift(
        eta,
        STotR,
        dchi,
        delta,
        chi1L,
        chi2L,
    )
    phi32_frefPS = _xhm_rd_phase_spheroidal_int(
        frefPS,
        alpha0_S,
        alphaL_S,
        alpha2_S,
        alpha4_S,
        0.0,
        fRING32,
        fDAMP32,
    )
    phi0_S = ((phi22_frefPS - phi32_frefPS) + phishift)
    return (alpha0_S, alphaL_S, alpha2_S, alpha4_S, phi0_S)
end

# Rotate the spheroidal ringdown back into the spherical (3,2) mode.
function xhm_mixed_ringdown(Mf, rd)
    (;
        alambda32,
        lambda32,
        sigma32,
        fRING32,
        fDAMP32,
        alpha0_S,
        alphaL_S,
        alpha2_S,
        alpha4_S,
        phi0_S,
        mu322,
        mu323,
        phase_coeffs,
        t0,
        phifRef,
        amp_coeffs_22,
        ampNorm,
        fRDAux32,
        fAmpRDfalloff32,
        rdaux_poly_c,
        rdaux_falloff_amp,
        rdaux_falloff_slope,
    ) = rd
    amp22 = xas_rd_amp(amp_coeffs_22.rd, Mf)
    phi22 = ((phenomxas_phase(phase_coeffs, Mf) + (t0 * Mf)) + phifRef)
    wf22R = (((amp22 * ampNorm) * (Mf^(-7.0 / 6.0))) * exp((1im * phi22)))
    amplm = if Mf < fRDAux32
        evalpoly(Mf, rdaux_poly_c)
    elseif Mf < fAmpRDfalloff32
        _xhm_rd_rescaled_v1(Mf, alambda32, lambda32, sigma32, fRING32, fDAMP32)
    else
        rdaux_falloff_amp * exp(-rdaux_falloff_slope * (Mf - fAmpRDfalloff32))
    end
    philm = _xhm_rd_phase_spheroidal_int(
        Mf,
        alpha0_S,
        alphaL_S,
        alpha2_S,
        alpha4_S,
        phi0_S,
        fRING32,
        fDAMP32,
    )
    return ((conj(mu322) * wf22R) + ((conj(mu323) * amplm) * exp((1im * philm))))
end

function xhm_32_coefficients(pWFHM, pWF22, t0, phifRef)
    eta = pWF22.eta
    STotR = pWF22.STotR
    dchi = pWF22.dchi
    delta = pWF22.delta
    chi1L = pWF22.chi1L
    chi2L = pWF22.chi2L
    fMECO = pWF22.fMECO

    phase_coeffs = pWF22.phase_coeffs

    afinal = pWF22.afinal
    fRING22 = pWF22.fRING22
    fDAMP22 = pWF22.fDAMP22
    emm = pWFHM.emm
    fRING32 = pWFHM.fRING
    fDAMP32 = pWFHM.fDAMP
    fMECOlm = pWFHM.fMECOlm
    etaEMR = pWFHM.etaEMR
    m_over_2 = (emm * 0.5)
    amp_coeffs_22 = pWF22.amplitude
    chiPN = pWF22.chiPN
    dchi_half = (dchi * 0.5)
    (alambda32, lambda32, sigma32) = _xhm_rd_amp_fit_coeffs(
        32,
        eta,
        STotR,
        dchi_half,
        delta,
        chiPN,
    )
    (alpha0_S, alphaL_S, alpha2_S, alpha4_S, phi0_S) = _xhm_get_spheroidal_coeffs(
        pWFHM,
        pWF22,
        t0,
        phifRef,
    )
    (mu322, mu323) = _xhm_qnm_mu_l3m2(afinal)

    fIN = _xhm_fAmpMatchIN(pWFHM, pWF22)
    fIM = _xhm_fAmpMatchIM(pWFHM, pWF22)
    fRDAux32 = (fRING32 - fDAMP32)
    fAmpRDfalloff32 = (fRING32 + (2.0 * fDAMP32))

    lorentz = (;
        alambda = alambda32,
        lambda_ = lambda32,
        sigma = sigma32,
        fRING = fRING32,
        fDAMP = fDAMP32,
    )
    (rdaux1_32, rdaux2_32) = _xhm_rd_amp_rdaux_pts(eta, STotR, dchi_half, delta, chiPN)
    faux_mid32 = (0.5 * (fIM + fRDAux32))
    lor_fRDAux32 = xhm_lorentz(fRDAux32, lorentz)
    dlor_fRDAux32 = -xhm_decay(fRDAux32, lorentz) * lor_fRDAux32
    _A_rdaux = (
        (1.0, fIM, (fIM^2), (fIM^3)),
        (1.0, faux_mid32, (faux_mid32^2), (faux_mid32^3)),
        (1.0, fRDAux32, (fRDAux32^2), (fRDAux32^3)),
        (0.0, 1.0, (2.0 * fRDAux32), (3.0 * (fRDAux32^2))),
    )
    _b_rdaux = (abs(rdaux1_32), abs(rdaux2_32), lor_fRDAux32, dlor_fRDAux32)
    rdaux_poly_c_32 = xas_solve(_A_rdaux, _b_rdaux)
    rdaux_falloff_amp32 = xhm_lorentz(fAmpRDfalloff32, lorentz)
    rdaux_falloff_slope32 = xhm_decay(fAmpRDfalloff32, lorentz)
    modeTag = pWFHM.modeTag
    chiPN = pWF22.chiPN
    ampNorm = pWF22.ampNorm
    PNgf = (((2.0 / pWFHM.emm)^(-7.0 / 6.0)) * _AMP_PREFACTORS[pWFHM.modeInt + 1])
    pn_coeffs = _xhm_pn_amp_coeffs(modeTag, eta, delta, chi1L, chi2L)
    rd = (;
        alambda32,
        lambda32,
        sigma32,
        fRING32,
        fDAMP32,
        alpha0_S,
        alphaL_S,
        alpha2_S,
        alpha4_S,
        phi0_S,
        mu322,
        mu323,
        phase_coeffs,
        t0,
        phifRef,
        amp_coeffs_22,
        ampNorm,
        fRDAux32,
        fAmpRDfalloff32,
        rdaux_poly_c = rdaux_poly_c_32,
        rdaux_falloff_amp = rdaux_falloff_amp32,
        rdaux_falloff_slope = rdaux_falloff_slope32,
    )
    rho1, rho2, rho3 = xhm_rho(
        modeTag,
        eta,
        chiPN,
        dchi_half,
        delta,
        fIN,
        PNgf,
        pn_coeffs,
        ampNorm,
    )
    (int1_32, int2_32, int3_32, int4_32) = _xhm_inter_amp_colloc_pts(
        modeTag,
        eta,
        STotR,
        dchi_half,
        delta,
        chiPN,
    )
    int1_32 = abs(int1_32)
    int2_32 = abs(int2_32)
    int3_32 = abs(int3_32)
    int4_32 = abs(int4_32)
    df_inter = ((fIM - fIN) / 5.0)
    f_int1_32 = (fIN + df_inter)
    f_int2_32 = (fIN + (2.0 * df_inter))
    f_int3_32 = (fIN + (3.0 * df_inter))
    f_int4_32 = (fIN + (4.0 * df_inter))

    insp = (; PNgf, pn_coeffs, rho1, rho2, rho3, fIN, ampNorm)
    inspF_IN_32 = xhm_inspiral_strain(fIN, insp)
    d_inspF_IN_32 = xhm_slope(xhm_inspiral_strain, fIN, insp)
    rdF_IM_32 = xhm_mixed_amp(fIM, rd)
    d_rdF_IM_32 = xhm_slope(xhm_mixed_amp, fIM, rd)
    _AMP_EPS = 1.0e-15
    inspF_IN_32_s = ((abs(inspF_IN_32) < _AMP_EPS) ? _AMP_EPS : inspF_IN_32)
    rdF_IM_32_s = ((abs(rdF_IM_32) < _AMP_EPS) ? _AMP_EPS : rdF_IM_32)

    freqs_b_32 = (fIN, fIN, f_int1_32, f_int2_32, f_int3_32, f_int4_32, fIM, fIM)
    vals_b_32 = (
        inspF_IN_32_s,
        d_inspF_IN_32,
        int1_32,
        int2_32,
        int3_32,
        int4_32,
        rdF_IM_32_s,
        d_rdF_IM_32,
    )
    use_deriv_32 = (false, true, false, false, false, false, false, true)

    A_mat_32 = xhm_rows(freqs_b_32, use_deriv_32)
    inter_c_32 = xas_solve(A_mat_32, vals_b_32)
    fMatchIN = fMECOlm
    fEnd = (fRING22 - (0.5 * fDAMP22))
    fMatchIM = fEnd
    fcut = (((1.0 + (0.001 * ((0.25 / eta) - 1.0))) * m_over_2) * fMECO)
    f0 = fcut
    f1_ph = (((sqrt(3.0) * (fcut - fEnd)) + (2.0 * (fcut + fEnd))) / 4.0)
    f2_ph = (((3.0 * fcut) + fEnd) / 4.0)
    f3_ph = ((fcut + fEnd) / 2.0)
    all_freqs = (f0, f1_ph, f2_ph, f3_ph, fEnd, fEnd)
    psi4tostrain = pWF22.psi4
    DeltaT = ((-2.0 * Float64(π)) * (500.0 + psi4tostrain))
    all_vals = (
        _xhm_inter_phase_colloc_pts(2, eta, STotR, dchi, delta, chi1L, chi2L) .+ DeltaT
    )
    fcutRD = fMatchIM
    # Phase differences of ratios avoid crossing the branch cut. A fourth-order,
    # five-point stencil (wider than a three-point central difference) stabilizes the
    # second derivative for parameter AD. The step is small enough to be local in the
    # normalized frequency and large enough that the phase differences keep their precision.
    fstep = 1.0e-5
    z0 = xhm_mixed_ringdown(fcutRD, rd)
    p1 = angle(xhm_mixed_ringdown(fcutRD + fstep, rd) / z0)
    p2 = angle(xhm_mixed_ringdown(fcutRD + 2 * fstep, rd) / z0)
    m1 = angle(xhm_mixed_ringdown(fcutRD - fstep, rd) / z0)
    m2 = angle(xhm_mixed_ringdown(fcutRD - 2 * fstep, rd) / z0)
    phi0RD = angle(z0)
    dphi0RD = (8 * (p1 - m1) - (p2 - m2)) / (12 * fstep)
    d2phi0RD = (16 * (p1 + m1) - (p2 + m2)) / (12 * fstep^2)
    freq4 = ((eta > etaEMR) ? fcutRD : all_freqs[5])
    val4 = ((eta > etaEMR) ? dphi0RD : all_vals[5])
    freq5 = fcutRD
    val5 = d2phi0RD
    freqs_6 = (all_freqs[1], all_freqs[2], all_freqs[3], all_freqs[4], freq4, freq5)
    vals_6 = (all_vals[1], all_vals[2], all_vals[3], all_vals[4], val4, val5)

    rows = xhm_phase_row_32.(Base.front(freqs_6), fRING32, fDAMP32)
    A_ph = (rows..., xhm_dphase_row_32(freq5, fRING32, fDAMP32))
    coeffs_ph = xas_solve(A_ph, vals_6)
    c0_ph = coeffs_ph[1]
    cL_ph = coeffs_ph[2]
    c1_ph = coeffs_ph[3]
    c2_ph = coeffs_ph[4]
    c4_ph = coeffs_ph[5]
    c3_ph = coeffs_ph[6]
    inter_dphi_fcutRD = _xhm_inter_phase_ansatz_deriv_6(
        fcutRD,
        c0_ph,
        cL_ph,
        c1_ph,
        c2_ph,
        c4_ph,
        c3_ph,
        fRING32,
        fDAMP32,
    )
    c0_ph = ((eta <= etaEMR) ? ((c0_ph + dphi0RD) - inter_dphi_fcutRD) : c0_ph)
    LambdaPN = _xhm_insp_phase_LambdaPN(modeTag, eta)
    ins_phi_fIN = xhm_inspiral_phase(fMatchIN, phase_coeffs.ins, emm, eta, LambdaPN)
    ins_dphi_fIN = (
        xas_dinspiral_phase(phase_coeffs.ins, 2 * fMatchIN / emm) / eta + LambdaPN
    )
    inter_phi_fIN = _xhm_inter_phase_ansatz_int_6(
        fMatchIN,
        c0_ph,
        cL_ph,
        c1_ph,
        c2_ph,
        c4_ph,
        c3_ph,
        fRING32,
        fDAMP32,
    )
    inter_dphi_fIN = _xhm_inter_phase_ansatz_deriv_6(
        fMatchIN,
        c0_ph,
        cL_ph,
        c1_ph,
        c2_ph,
        c4_ph,
        c3_ph,
        fRING32,
        fDAMP32,
    )
    C1INSP = (inter_dphi_fIN - ins_dphi_fIN)
    CINSP = ((inter_phi_fIN - ins_phi_fIN) - (C1INSP * fMatchIN))
    falign = ((eta > etaEMR) ? ((0.6 * m_over_2) * fMECO) : (m_over_2 * fMECO))
    two_over_m = (1.0 / m_over_2)
    phi_22_at_falign = (
        (1.0 / eta) * xas_inspiral_phase(phase_coeffs.ins, (two_over_m * falign))
    )
    phi_ins_falign_with_C1 = (
        (
            xhm_inspiral_phase(falign, phase_coeffs.ins, emm, eta, LambdaPN) +
                (C1INSP * falign)
        ) +
            CINSP
    )
    deltaphiLM = mod(
        (
            (
                ((m_over_2 * phi_22_at_falign) + (t0 * falign)) -
                    (((3.0 * Float64(π)) / 4.0) * (1.0 - m_over_2))
            ) -
                phi_ins_falign_with_C1
        ),
        (2.0 * Float64(π)),
    )
    inter_phi_fIM = _xhm_inter_phase_ansatz_int_6(
        fMatchIM,
        c0_ph,
        cL_ph,
        c1_ph,
        c2_ph,
        c4_ph,
        c3_ph,
        fRING32,
        fDAMP32,
    )
    inter_dphi_fIM = _xhm_inter_phase_ansatz_deriv_6(
        fMatchIM,
        c0_ph,
        cL_ph,
        c1_ph,
        c2_ph,
        c4_ph,
        c3_ph,
        fRING32,
        fDAMP32,
    )
    C1RD = (inter_dphi_fIM - dphi0RD)
    CRD = ((inter_phi_fIM - phi0RD) - (C1RD * fMatchIM))

    return (;
        rd,
        phase_coeffs,
        eta,
        LambdaPN,
        C1INSP,
        CINSP,
        deltaphiLM,
        c0_ph,
        cL_ph,
        c1_ph,
        c2_ph,
        c4_ph,
        c3_ph,
        fRING32,
        fDAMP32,
        C1RD,
        CRD,
        PNgf,
        pn_coeffs,
        rho1,
        rho2,
        rho3,
        fIN,
        fIM,
        ampNorm,
        inter_c_32,
        fMatchIN,
        fMatchIM,
    )
end

function xhm_32(Mf, k)
    (;
        rd,
        phase_coeffs,
        eta,
        LambdaPN,
        C1INSP,
        CINSP,
        deltaphiLM,
        c0_ph,
        cL_ph,
        c1_ph,
        c2_ph,
        c4_ph,
        c3_ph,
        fRING32,
        fDAMP32,
        C1RD,
        CRD,
        PNgf,
        pn_coeffs,
        rho1,
        rho2,
        rho3,
        fIN,
        fIM,
        ampNorm,
        inter_c_32,
        fMatchIN,
        fMatchIM,
    ) = k
    if Mf >= fMatchIM
        return xhm_mixed_ringdown(Mf, rd) * cis(C1RD * Mf + CRD + deltaphiLM)
    end
    amp = if Mf < fIN
        ampNorm * _xhm_insp_rescaled(Mf, PNgf, pn_coeffs, rho1, rho2, rho3, fIN)
    else
        evalpoly((Mf - fIN) / (fIM - fIN), inter_c_32)
    end
    ph = if Mf < fMatchIN
        xas_inspiral_phase(phase_coeffs.ins, Mf) / eta + (LambdaPN + C1INSP) * Mf + CINSP
    else
        _xhm_inter_phase_ansatz_int_6(
            Mf,
            c0_ph,
            cL_ph,
            c1_ph,
            c2_ph,
            c4_ph,
            c3_ph,
            fRING32,
            fDAMP32,
        )
    end
    return amp * Mf^(-7 / 6) * cis(ph + deltaphiLM)
end

xhm_rho_row(x) = (x^(7 / 3), x^(8 / 3), x^3)

function xhm_rho_rhs(x, a, fc, PNgf, pn, an)
    f = x * fc
    return abs(a) * f^(7 / 6) / an - PNgf * abs(_xhm_pn_poly(f, pn))
end

# The pseudo-PN collocation points are fixed fractions of the matching frequency.
function xhm_rho(tag, eta, chiPN, dchi, delta, fc, PNgf, pn, an)
    iv = _xhm_insp_amp_colloc_pts(tag, eta, chiPN, dchi, delta)
    xs = (0.5, 0.75, 1.0)
    rows = map(xhm_rho_row, xs)
    rhs = xhm_rho_rhs.(xs, iv, fc, PNgf, Ref(pn), an)
    return xas_solve(rows, rhs)
end

function xhm_get_phase_coefficients(pWFHM, pWF22, t0)
    ell = pWFHM.ell
    emm = pWFHM.emm
    modeInt = pWFHM.modeInt
    eta = pWF22.eta
    STotR = pWF22.STotR
    dchi = pWF22.dchi
    delta = pWF22.delta
    chi1L = pWF22.chi1L
    chi2L = pWF22.chi2L
    fMECO = pWF22.fMECO

    phase_coeffs = pWF22.phase_coeffs

    fRING = pWFHM.fRING
    fDAMP = pWFHM.fDAMP
    fMECOlm = pWFHM.fMECOlm
    fMatchIN = fMECOlm
    fMatchIM = (fRING - fDAMP)
    m_over_2 = (emm * 0.5)
    fcut = (((1.0 + (0.001 * ((0.25 / eta) - 1.0))) * m_over_2) * fMECO)
    fring = fRING
    f0 = fcut
    f1 = (((sqrt(3.0) * (fcut - fring)) + (2.0 * (fcut + fring))) / 4.0)
    f2 = (((3.0 * fcut) + fring) / 4.0)
    f3 = ((fcut + fring) / 2.0)
    f4 = ((fcut + (3.0 * fring)) / 4.0)
    f5 = ((fcut + (7.0 * fring)) / 8.0)
    all_freqs = (f0, f1, f2, f3, f4, f5)
    psi4tostrain = pWF22.psi4
    DeltaT = ((-2.0 * Float64(π)) * (500.0 + psi4tostrain))
    all_vals = (
        _xhm_inter_phase_colloc_pts(modeInt, eta, STotR, dchi, delta, chi1L, chi2L) .+
            DeltaT
    )
    if pWFHM.modeTag == 21 && STotR >= 0.8
        insp_vals = xas_dphase.(Ref(phase_coeffs), 2 .* (f0, f1, f2))
        diff12 = (insp_vals[1] - insp_vals[2])
        diff23 = (insp_vals[2] - insp_vals[3])
        all_vals_21hs = _tuple_set(all_vals, all_vals[3] + diff23, 2)
        all_vals_21hs = _tuple_set(all_vals_21hs, all_vals_21hs[2] + diff12, 1)
        all_vals = all_vals_21hs
    end
    alpha2_22 = _xhm_rd_phase_alpha2_22fit(eta, STotR, dchi, delta)
    alphaL_22 = _xhm_rd_phase_alphaL_22fit(eta, STotR, dchi, delta, chi1L, chi2L)
    wlm = ((ell == emm) ? 2.0 : (emm / 3.0))
    alpha2 = ((wlm / (fRING^2)) * alpha2_22)
    alphaL = ((1.0 / eta) * alphaL_22)
    phi0RD = _xhm_rd_phase_ansatz_int(fMatchIM, 0.0, alpha2, alphaL, fRING, fDAMP)
    dphi0RD = _xhm_rd_phase_ansatz_deriv(fMatchIM, 0.0, alpha2, alphaL, fRING, fDAMP)
    etaEMR = pWFHM.etaEMR
    modeTag = pWFHM.modeTag
    cond_emr = (eta < etaEMR)
    cond_hispin_ll = ((ell == emm) && (STotR >= 0.8))
    cond_33_negspin = ((modeTag == 33) && (STotR < 0))
    cond_21_hispin = ((modeTag == 21) && (STotR >= 0.8))
    cond_emr_or_hispin = (cond_emr | (cond_hispin_ll | cond_33_negspin))
    cond_21_hs = (cond_21_hispin & !cond_emr_or_hispin)
    i2 = (cond_emr_or_hispin ? 3 : 2)
    i3 = ((cond_emr_or_hispin | cond_21_hs) ? 4 : 3)
    freqs_5 = (
        all_freqs[1],
        all_freqs[2],
        all_freqs[i2 + 1],
        all_freqs[i3 + 1],
        all_freqs[6],
    )
    vals_5 = (all_vals[1], all_vals[2], all_vals[i2 + 1], all_vals[i3 + 1], all_vals[6])

    A = xhm_phase_row.(freqs_5, fRING, fDAMP)
    coeffs = xas_solve(A, vals_5)
    (c0, cL, c1, c2, c4) = (coeffs[1], coeffs[2], coeffs[3], coeffs[4], coeffs[5])
    LambdaPN = _xhm_insp_phase_LambdaPN(modeTag, eta)
    ins_phi_fIN = xhm_inspiral_phase(fMatchIN, phase_coeffs.ins, emm, eta, LambdaPN)
    ins_dphi_fIN = (
        xas_dinspiral_phase(phase_coeffs.ins, 2 * fMatchIN / emm) / eta + LambdaPN
    )
    inter_phi_fIN = _xhm_inter_phase_ansatz_int(fMatchIN, c0, c1, c2, c4, cL, fRING, fDAMP)
    inter_dphi_fIN = _xhm_inter_phase_ansatz_deriv(
        fMatchIN,
        c0,
        c1,
        c2,
        c4,
        cL,
        fRING,
        fDAMP,
    )
    C1INSP = (inter_dphi_fIN - ins_dphi_fIN)
    CINSP = ((inter_phi_fIN - ins_phi_fIN) - (C1INSP * fMatchIN))
    inter_phi_fIM = _xhm_inter_phase_ansatz_int(fMatchIM, c0, c1, c2, c4, cL, fRING, fDAMP)
    inter_dphi_fIM = _xhm_inter_phase_ansatz_deriv(
        fMatchIM,
        c0,
        c1,
        c2,
        c4,
        cL,
        fRING,
        fDAMP,
    )
    C1RD = (inter_dphi_fIM - dphi0RD)
    CRD = ((inter_phi_fIM - phi0RD) - (C1RD * fMatchIM))
    falign = ((eta > etaEMR) ? ((0.6 * m_over_2) * fMECO) : (m_over_2 * fMECO))
    two_over_m = (1.0 / m_over_2)
    phi_22_at_falign = (
        (1.0 / eta) * xas_inspiral_phase(phase_coeffs.ins, (two_over_m * falign))
    )
    phi_ins_falign = xhm_inspiral_phase(falign, phase_coeffs.ins, emm, eta, LambdaPN)
    phi_ins_falign_with_C1 = ((phi_ins_falign + (C1INSP * falign)) + CINSP)
    deltaphiLM = (
        (
            ((m_over_2 * phi_22_at_falign) + (t0 * falign)) -
                (((3.0 * Float64(π)) / 4.0) * (1.0 - m_over_2))
        ) -
            phi_ins_falign_with_C1
    )
    if (modeTag == 21)
        ff = 0.008
        delta_mass = pWF22.delta
        pn_sign = (
            (
                (
                    ((((-16.0 * delta_mass) * eta) * ff) * (Float64(π)^1.5)) /
                        (3.0 * sqrt(5.0))
                ) +
                    (
                        (
                            (
                                (
                                    (
                                        (4.0 * (2.0^(1.0 / 3.0))) *
                                            (
                                                (chi1L - chi2L) +
                                                    (delta_mass * (chi1L + chi2L))
                                            )
                                    ) *
                                        eta
                                ) *
                                    (ff^(4.0 / 3.0))
                            ) *
                                (Float64(π)^(11.0 / 6.0))
                        ) /
                            sqrt(5.0)
                    )
            ) +
                (
                    (
                        (
                            (
                                ((2.0 * (2.0^(2.0 / 3.0))) * eta) *
                                    ((306.0 * delta_mass) - ((360.0 * delta_mass) * eta))
                            ) *
                                (ff^(5.0 / 3.0))
                        ) *
                            (Float64(π)^(13.0 / 6.0))
                    ) /
                        (189.0 * sqrt(5.0))
                )
        )
        deltaphiLM = ((pn_sign >= 0.0) ? (deltaphiLM + Float64(π)) : deltaphiLM)
    end
    deltaphiLM = mod(deltaphiLM, (2.0 * Float64(π)))
    return (;
        ins_C1INSP = C1INSP,
        ins_CINSP = CINSP,
        inter_c0 = c0,
        inter_c1 = c1,
        inter_c2 = c2,
        inter_c4 = c4,
        inter_cL = cL,
        rd_alpha2 = alpha2,
        rd_alphaL = alphaL,
        rd_C1RD = C1RD,
        rd_CRD = CRD,
        deltaphiLM = deltaphiLM,
        fMatchIN = fMatchIN,
        fMatchIM = fMatchIM,
        fRING = fRING,
        fDAMP = fDAMP,
    )
end

function xhm_phase(Mf, pPhase, pWFHM, pWF22)
    emm = pWFHM.emm
    modeTag = pWFHM.modeTag

    phase_coeffs = pWF22.phase_coeffs
    eta = pWF22.eta
    m_over_2 = (emm * 0.5)
    fMatchIN = pPhase.fMatchIN
    fMatchIM = pPhase.fMatchIM
    fRING = pPhase.fRING
    fDAMP = pPhase.fDAMP
    LambdaPN = _xhm_insp_phase_LambdaPN(modeTag, eta)

    phi = if Mf < fMatchIN
        (
            (
                (
                    (
                        (m_over_2 / eta) *
                            xas_inspiral_phase(phase_coeffs.ins, ((2.0 * Mf) / emm))
                    ) +
                        (LambdaPN * Mf)
                ) +
                    (pPhase.ins_C1INSP * Mf)
            ) +
                pPhase.ins_CINSP
        )
    elseif Mf < fMatchIM
        _xhm_inter_phase_ansatz_int(
            Mf,
            pPhase.inter_c0,
            pPhase.inter_c1,
            pPhase.inter_c2,
            pPhase.inter_c4,
            pPhase.inter_cL,
            fRING,
            fDAMP,
        )
    else
        (
            _xhm_rd_phase_ansatz_int(
                Mf,
                pPhase.rd_C1RD,
                pPhase.rd_alpha2,
                pPhase.rd_alphaL,
                fRING,
                fDAMP,
            ) +
                pPhase.rd_CRD
        )
    end
    return (phi + pPhase.deltaphiLM)
end

function xhm_get_amp_coefficients(pWFHM, pWF22)
    modeTag = pWFHM.modeTag
    modeInt = pWFHM.modeInt
    eta = pWF22.eta
    delta = pWF22.delta
    chiPN = pWF22.chiPN
    STotR = pWF22.STotR
    dchi = pWF22.dchi
    chi1L = pWF22.chi1L
    chi2L = pWF22.chi2L
    ampNorm = pWF22.ampNorm
    dchi_half = (dchi * 0.5)
    PNgf = (((2.0 / pWFHM.emm)^(-7.0 / 6.0)) * _AMP_PREFACTORS[modeInt + 1])
    pn_coeffs = _xhm_pn_amp_coeffs(modeTag, eta, delta, chi1L, chi2L)
    fIN = _xhm_fAmpMatchIN(pWFHM, pWF22)
    fIM = _xhm_fAmpMatchIM(pWFHM, pWF22)
    fRING = pWFHM.fRING
    fDAMP = pWFHM.fDAMP
    rho1, rho2, rho3 = xhm_rho(
        modeTag,
        eta,
        chiPN,
        dchi_half,
        delta,
        fIN,
        PNgf,
        pn_coeffs,
        ampNorm,
    )
    (rdcp1_raw, rdcp2_raw, rdcp3_raw) = _xhm_rd_amp_colloc_pts(
        modeTag,
        eta,
        STotR,
        dchi_half,
        delta,
        chiPN,
    )
    rdcp1 = abs(rdcp1_raw)
    rdcp2 = abs(rdcp2_raw)
    rdcp3 = abs(rdcp3_raw)
    rdcp3 = (
        (rdcp3 >= ((rdcp2^2) / ((rdcp1 > 0) ? rdcp1 : 1.0e-30))) ?
            ((0.5 * (rdcp2^2)) / ((rdcp1 > 0) ? rdcp1 : 1.0e-30)) :
            rdcp3
    )
    rdcp3 = ((rdcp3 > rdcp2) ? (0.5 * rdcp2) : rdcp3)
    rdcp3 = (((rdcp1 < rdcp2) & (rdcp3 > rdcp1)) ? rdcp1 : rdcp3)
    safe1 = ((rdcp1 > 0) ? rdcp1 : 1.0e-30)
    safe2 = ((rdcp2 > 0) ? rdcp2 : 1.0e-30)
    safe3 = ((rdcp3 > 0) ? rdcp3 : 1.0e-30)
    deno = (sqrt((safe1 / safe3)) - (safe1 / safe2))
    deno = ((deno <= 0) ? 1.0e-16 : deno)
    alambda = ((safe1 * fDAMP) / deno)
    sigma = sqrt((alambda / (safe2 * fDAMP)))
    lambda_ = ((0.5 * sigma) * log((safe1 / safe3)))

    ffall = fRING + 2 * fDAMP
    rd = (; alambda, lambda_, sigma, fRING, fDAMP)
    fallamp = xhm_lorentz(ffall, rd)
    slope = xhm_decay(ffall, rd)
    deltaf = ((fIM - fIN) / 5.0)
    f_int1 = (fIN + deltaf)
    f_int2 = (fIN + (2.0 * deltaf))
    f_int3 = (fIN + (3.0 * deltaf))
    f_int4 = (fIN + (4.0 * deltaf))
    (int1, int2, int3, int4) = _xhm_inter_amp_colloc_pts(
        modeTag,
        eta,
        STotR,
        dchi_half,
        delta,
        chiPN,
    )
    int1 = abs(int1)
    int2 = abs(int2)
    int3 = abs(int3)
    int4 = abs(int4)

    insp = (; PNgf, pn_coeffs, rho1, rho2, rho3, fIN, ampNorm)
    inspF_IN = xhm_inspiral_strain(fIN, insp)
    d_inspF_IN = xhm_slope(xhm_inspiral_strain, fIN, insp)

    rdF_IM = xhm_lorentz(fIM, rd)
    d_rdF_IM = -xhm_decay(fIM, rd) * rdF_IM
    inspF_IN_s = ((abs(inspF_IN) < 1.0e-15) ? 1.0e-15 : inspF_IN)
    rdF_IM_s = ((abs(rdF_IM) < 1.0e-15) ? 1.0e-15 : rdF_IM)
    if (modeTag == 21)
        freqs_b = (fIN, f_int1, f_int3, fIM, fIM)
        vals_b = (inspF_IN_s, int1, int3, rdF_IM_s, d_rdF_IM)
        use_deriv = (false, false, false, false, true)
    else
        freqs_b = (fIN, fIN, f_int1, f_int2, f_int3, f_int4, fIM, fIM)
        vals_b = (inspF_IN_s, d_inspF_IN, int1, int2, int3, int4, rdF_IM_s, d_rdF_IM)
        use_deriv = (false, true, false, false, false, false, false, true)
    end

    A_mat = xhm_rows(freqs_b, use_deriv)
    inter_c = xas_solve(A_mat, vals_b)
    return (;
        PNgf,
        pn_coeffs,
        rho1,
        rho2,
        rho3,
        fIN,
        inter_c,
        fIM,
        rd,
        ampNorm,
        fallamp,
        slope,
        ffall,
    )
end

function xhm_lorentz(f, rd)
    return _xhm_rd_rescaled_v1(f, rd.alambda, rd.lambda_, rd.sigma, rd.fRING, rd.fDAMP)
end

function xhm_decay(f, rd)
    width = rd.fDAMP * rd.sigma
    df = f - rd.fRING
    return rd.lambda_ / width + 2df / (df^2 + width^2)
end

function xhm_amp(f, k)
    (;
        PNgf,
        pn_coeffs,
        rho1,
        rho2,
        rho3,
        fIN,
        inter_c,
        fIM,
        rd,
        ampNorm,
        fallamp,
        slope,
        ffall,
    ) = k
    if f < fIN
        return ampNorm /
            (f * sqrt(cbrt(f))) *
            _xhm_insp_rescaled(f, PNgf, pn_coeffs, rho1, rho2, rho3, fIN)
    elseif f < fIM
        return evalpoly((f - fIN) / (fIM - fIN), inter_c) / (f * sqrt(cbrt(f)))
    elseif f < ffall
        return xhm_lorentz(f, rd)
    end
    return fallamp * exp(-slope * (f - ffall))
end
