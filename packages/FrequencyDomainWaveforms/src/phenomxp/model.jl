# MSA angles and the orbit-averaged final spin (PrecVersion 223). Only the
# ringdown frequencies change. The ISCO uses the aligned remnant.
function xp_precession(p, fref, r)
    (; mass_1, mass_2, s1x, s1y, s1z, s2x, s2y, s2z, iota, phase) = p
    M = mass_1 + mass_2
    x1, x2 = mass_1 / M, mass_2 / M
    v = cbrt(π * M * MTSUN_SI * fref)
    lc = xp_l_coefficients(r.eta, r.eta^2, s1z, s2z, r.delta, π^2)
    L = XLALSimIMRPhenomXLPNAnsatz(v, r.eta / v, lc...)
    θ, _, _, φ, κ, ζ = compute_thetaJN_kappa_and_zeta(x1, x2, s1x, s1y, s1z, s2x, s2y, s2z, L, phase, iota)
    msa = xp_initialize_msa_system(mass_1, mass_2, s1x, s1y, s1z, s2x, s2y, s2z, fref)
    α, ϵ, _ = xp_phi_zeta_costhetal_msa(v, msa)
    Lfinal = r.a - x1^2 * s1z - x2^2 * s2z
    a = copysign(min(1, sqrt(msa.SAv2 + Lfinal^2 + 2Lfinal * (msa.S1L_pav + msa.S2L_pav))), r.a)
    f_rd, fdamp = xas_ringdown(a, r.Erad)
    return merge(r, (; a, f_rd, fdamp)), θ, ζ, (; msa, alpha = π - κ - α, epsilon = φ - π - ϵ)
end

function xp_angles(prec, f, m)
    α, ϵ, b = xp_phi_zeta_costhetal_msa(cbrt(π * f * (2 / m)), prec.msa)
    return (α + prec.alpha, ϵ + prec.epsilon, b)
end

function xp_harmonics(::Val{l}, θ) where {l}
    m = ntuple(identity, Val(2l + 1)) .- (l + 1)
    return real.(sylm_m2.(l, m, θ, zero(θ)))
end

# Wigner d columns m'=l and m'=l-1. The latter is the derivative
# of the extremal column with respect to the half angle, divided by sqrt(2l).
function xp_twist(Y, m, angles, h)
    α, ϵ, b = angles
    c, s = sqrt((1 + b) / 2), sqrt((1 - b) / 2)
    l = length(Y) ÷ 2
    a = zero(h)
    d = zero(h)
    for j in 0:2l
        k = 2l - j
        w = sqrt(Float64(binomial(2l, j)))
        if m == l
            w *= c^j * s^k
        else
            w *= ((k == 0 ? zero(c) : k * c^(j + 1) * s^(k - 1)) - (j == 0 ? zero(c) : j * c^(j - 1) * s^(k + 1))) / sqrt(2l)
        end
        term = cis((j - l) * α) * w
        a += term * Y[k + 1] * (isodd(j - l - m) ? -1 : 1)
        d += term * Y[j + 1]
    end
    z = cis(-m * ϵ) * h / 2
    return (z * ((-1)^l * a + d), im * z * ((-1)^l * a - d))
end

function xp_kernel(p, fref, g)
    (; mass_1, mass_2, s1z, s2z) = p
    r0 = xas_remnant(mass_1, mass_2, s1z, s2z)
    r, θ, ζ, prec = xp_precession(p, fref, r0)
    # Convention 1 puts the orbital phase in the rotation. Cancel the extra
    # ChooseFDWaveform π shift in the aligned quadrupole.
    model = phenomxas_model(r, mass_1 + mass_2, s1z, s2z, fref, π / 2)
    scale = phenom_amplitude_scale(mass_1, mass_2, p.luminosity_distance) / sqrt(5 / (16π))
    ampNorm = sqrt(2r.eta / 3) * Float64(π)^(-1 / 6)
    cutoff = ((mass_1 * s1z + mass_2 * s2z) / (mass_1 + mass_2) > 0.99 ? 0.33 : 0.3) / model.M_sec
    hm = g isa IMRPhenomXP ? nothing : xhm_setup(model, s1z, s2z, ampNorm, θ)
    return (; model, prec, scale, ampNorm, cutoff, hm, Y2 = xp_harmonics(Val(2), θ), rotation = sincos(2ζ))
end

function xhm_setup(model, chi1L, chi2L, ampNorm, θ)
    r = model.r
    p = (;
        r.eta,
        r.delta,
        STotR = r.s_tot_r,
        dchi = r.chia,
        chi1L,
        chi2L,
        afinal = r.a,
        finmass = 1 - r.Erad,
        fMECO = r.f_meco,
        fRING22 = r.f_rd,
        fDAMP22 = r.fdamp,
        chiPN = r.S,
        ampNorm,
        psi4 = last(xas_phase_at_peak(r.eta, r.s_tot_r, r.chia, r.delta)),
        phase_coeffs = model.phase,
        model.amplitude,
    )
    mix = xhm_32_coefficients(xhm_set_waveform_variables(3, 2, p), p, model.linb, model.phiref)
    modes = xhm_mode_setup.(((2, 1), (3, 3), (4, 4)), Ref(p), model.linb)
    return (; p, modes, mix, Y3 = xp_harmonics(Val(3), θ), Y4 = xp_harmonics(Val(4), θ))
end

function xhm_mode_setup((l, m), p, linb)
    wf = xhm_set_waveform_variables(l, m, p)
    return (; wf, phase = xhm_get_phase_coefficients(wf, p, linb), amp = xhm_get_amp_coefficients(wf, p))
end

function xp_sample(k, f)
    (; model, prec, hm, Y2) = k
    amp = k.ampNorm * phenomxas_amplitude(model.amplitude, f)
    phi = phenomxas_phase(model.phase, f) + model.linb * f + model.phiref
    angles = xp_angles(prec, f, 2)
    hp, hc = xp_twist(Y2, 2, angles, amp * cis(phi))
    if !isnothing(hm)
        p, c = xp_twist(hm.Y3, 2, angles, xhm_32(f, hm.mix) * cis(model.phiref))
        hp += p
        hc += c
        p21, c21 = xhm_sample(k, f, hm.modes[1], Y2)
        p33, c33 = xhm_sample(k, f, hm.modes[2], hm.Y3)
        p44, c44 = xhm_sample(k, f, hm.modes[3], hm.Y4)
        hp += p21 + p33 + p44
        hc += c21 + c33 + c44
    end
    s, c = k.rotation
    return k.scale * (c * hp + s * hc), k.scale * (c * hc - s * hp)
end

function xhm_sample(k, f, mode, Y)
    (; wf, phase, amp) = mode
    m = wf.emm
    p = k.hm.p
    if isodd(m) && iszero(p.delta) && iszero(p.dchi)
        z = complex(zero(f))
        return z, z
    end
    φ = xhm_phase(f, phase, wf, p) + m / 2 * k.model.phiref
    h = xhm_amp(f, amp) * cis(φ)
    return xp_twist(Y, m, xp_angles(k.prec, f, m), h)
end
