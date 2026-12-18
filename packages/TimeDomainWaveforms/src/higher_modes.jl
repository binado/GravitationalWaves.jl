# LAL's fixed rotations put the leading PN amplitudes on the real axis.
rotation(::Val{1}) = pi / 2
rotation(::Val{3}) = -pi / 2
rotation(::Val{4}) = Float64(pi)
rotation(::Val{5}) = pi / 2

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
    omega = K / 2 * frequency(t, m.ph) - angle(right * conj(left)) / (2h)
    domega = K / 2 * (frequency(t + h, m.ph) - frequency(t - h, m.ph)) / (2h)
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
    offset = K / 2 * phase(t, m.ph) -
        merger_phase(t, alpha, w) -
        angle(z * (real(z) < 0 ? -1.0 : 1.0))
    d1 = (1 + f.d3) * (ring - f.omega_peak) / (f.d2 * f.d3)
    return (; amp, w, offset, alpha, ring, d1, f.d2, f.d3)
end

function fill_harmonic!(modes, j, times, m, l, mode::Val{K}) where {K}
    if isodd(K) && m.args[4] < 1.0e-10 && abs(m.chi1 - m.chi2) < 1.0e-10
        return nothing
    end
    a = harmonic_model(m, mode)
    reference = K / 2 * m.offset + rotation(mode)
    for i in eachindex(times)
        t = times[i] / m.seconds
        if m.start * m.seconds <= times[i] && t <= 500
            phi = if t < AMPLITUDE_CUT
                K / 2 * phase(t, m.ph)
            elseif t <= 0
                merger_phase(t, a.alpha, a.w) + a.offset
            else
                a.ring * t + a.d1 * log((1 + a.d3 * exp(-a.d2 * t)) / (1 + a.d3)) + a.offset
            end
            h = m.scale * mode_amplitude(t, a.amp, m.ph) * cis(reference - phi)
            modes[i, j] = h
            modes[i, j + 1] = (-1)^l * conj(h)
        end
    end
    return nothing
end
