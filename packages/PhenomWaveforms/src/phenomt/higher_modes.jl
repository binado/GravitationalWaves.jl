# LAL's fixed rotations put the leading PN amplitudes on the real axis.
phenomt_rotation(::Val{1}) = pi / 2
phenomt_rotation(::Val{3}) = -pi / 2
phenomt_rotation(::Val{4}) = Float64(pi)
phenomt_rotation(::Val{5}) = pi / 2

function harmonic_model(m, mode::Val{K}) where {K}
    f = higher_fits(mode, m.args, m.chi1, m.chi2, m.qnm.spin)
    scale = 2pi / m.qnm.mass
    alpha = scale * f.alpha
    ring = scale * f.ring
    amp = fit_amplitude(
        m.ph,
        f.pn,
        m.amp.fac,
        alpha,
        scale * f.alpha2,
        f.values,
        f.amp_cp,
        f.peak,
        f.c3,
        f.shift,
    )

    # At the inspiral boundary the complex PN amplitude also contributes
    # to the mode phase and instantaneous frequency.
    t = AMPLITUDE_CUT
    h = 1.0e-3
    z = inspiral_amplitude(orbital_x(t, m.ph), amp.pn, amp.c, amp.fac)
    left = inspiral_amplitude(orbital_x(t - h, m.ph), amp.pn, amp.c, amp.fac)
    right = inspiral_amplitude(orbital_x(t + h, m.ph), amp.pn, amp.c, amp.fac)
    omega = K / 2 * phenomt_frequency(t, m.ph) - angle(right * conj(left)) / (2h)
    domega = K /
        2 *
        (phenomt_frequency(t + h, m.ph) - phenomt_frequency(t - h, m.ph)) /
        (2h)
    w = merger_coefficients(
        t,
        -25.0,
        omega,
        domega,
        f.omega_cp,
        f.omega_peak,
        ring,
        alpha,
        f.d2,
        f.d3,
    )
    offset = K / 2 * phenomt_phase(t, m.ph) -
        merger_phase(t, alpha, w) -
        angle(z * (real(z) < 0 ? -1.0 : 1.0))
    d1 = (1 + f.d3) * (ring - f.omega_peak) / (f.d2 * f.d3)
    return (; amp, w, offset, alpha, ring, d1, f.d2, f.d3)
end

# Harmonics of the sample `i` at time `t`, from `x` and the phase of the (2,2) mode there.
fill_harmonics!(modes, i, t, x, phase, m, ::Tuple{}) = nothing
function fill_harmonics!(modes, i, t, x, phase, m, harmonics::NTuple{4, Any})
    a1, a3, a4, a5 = harmonics
    fill_harmonic!(modes, i, 3, t, x, phase, m, a1, 2, Val(1))
    fill_harmonic!(modes, i, 5, t, x, phase, m, a3, 3, Val(3))
    fill_harmonic!(modes, i, 7, t, x, phase, m, a4, 4, Val(4))
    fill_harmonic!(modes, i, 9, t, x, phase, m, a5, 5, Val(5))
    return nothing
end

fill_harmonic!(modes, i, j, t, x, phase, m, ::Nothing, l, ::Val) = nothing
function fill_harmonic!(modes, i, j, t, x, phase, m, a, l, mode::Val{K}) where {K}
    phi = if t < AMPLITUDE_CUT
        K / 2 * phase
    elseif t <= 0
        merger_phase(t, a.alpha, a.w) + a.offset
    else
        a.ring * t + a.d1 * log((1 + a.d3 * exp(-a.d2 * t)) / (1 + a.d3)) + a.offset
    end
    reference = K / 2 * m.offset + phenomt_rotation(mode)
    h = m.scale * mode_amplitude(t, a.amp, x) * cis(reference - phi)
    modes[i, j] = h
    modes[i, j + 1] = (-1)^l * conj(h)
    return nothing
end
