# Preparation indexes the host QNM tables at a traced position.
function F.spline_eval(s::F.NaturalCubicSpline, x::TracedRNumber)
    return @allowscalar invoke(F.spline_eval, Tuple{F.NaturalCubicSpline, Any}, s, x)
end

function F._phenomd_phase(m, Mf::TracedRNumber, pm)
    c = m.phi
    ins = F.phi_ins_ansatz_int(Mf, pm, m.phi_pre, c)
    mrd = c.eta_inv * F.phi_mrd_ansatz_int(Mf, c) + m.conn.c1_mrd + m.conn.c2_mrd * Mf
    int = c.eta_inv * F.phi_int_ansatz(Mf, c) + m.conn.c1_int + m.conn.c2_int * Mf
    return ifelse(Mf < F.PHI_FJOIN_INS, ins, ifelse(Mf >= m.conn.f_mrd_join, mrd, int))
end

function F._phenomd_amplitude(a, Mf::TracedRNumber, pm)
    value = ifelse(
        Mf < F.AMP_FJOIN_INS,
        F.amp_ins_ansatz(Mf, pm, a.pre),
        ifelse(Mf >= a.f_max_calc, F.amp_mrd_ansatz(Mf, a), F.amp_int_ansatz(Mf, a)),
    )
    return a.amp0 * pm.m_seven_sixths * value
end

function F.phenomd_amplitude_phase(frequency, model, amp0::TracedRNumber, cutoff)
    active = frequency < cutoff
    amp, phase = F.phenomd_sample(
        ifelse(active, frequency, model.mf_ref / model.M_sec),
        model,
        amp0,
    )
    return ifelse(active, amp, zero(amp)), ifelse(active, phase, zero(phase))
end
