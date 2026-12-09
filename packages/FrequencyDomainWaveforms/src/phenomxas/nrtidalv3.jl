# IMRPhenomXAS plus the NRTidalv3 tidal layer.
#
# The black-hole amplitude and phase are the native PhenomXAS model. Tidal and
# spin-tidal corrections, the merger taper and the coalescence-time condition at
# `min(f_merger, f_Nyquist)` follow ripple's `IMRPhenomXAS_NRTidalv3`
# (GW-JAX-Team/ripple 3a61e76). The final `π` puts the strain in this package's
# polarization convention, the same shift `phenomxas_model` applies.

function check_waveform_inputs(
        g::IMRPhenomXAS_NRTidalv3, delta_f, params::NamedTuple, f_start, f_max,
    )
    return check_waveform_inputs(
        IMRPhenomXAS(
            g.reference_frequency, g.minimum_frequency, g.maximum_frequency, g.pn_amplitude_order,
        ),
        delta_f, params, f_start, f_max,
    )
end

# Nyquist-style point one bin past the grid, then the merger frequency when it is earlier.
function nrtidalv3_alignment_frequency(f::AbstractRange{Float64}, f_merger)
    f_end = last(f) + step(f)
    if f_merger < f_end
        return f_merger
    end
    return f_end + zero(f_merger)
end

function nrtidalv3_xas_phase(bbh, linb, Mf, Mfref, bbh_ref, phi_ref, coalescence_phase, psi)
    return bbh + linb * (Mf - Mfref) - bbh_ref + phi_ref + PI_4 + 2 * coalescence_phase -
        psi - Float64(π)
end

# Nonnegative amplitude and unwrapped phase. Zero outside `[f_start, f_max]`, above the
# inclusive PhenomXAS cutoff, and — through the Planck taper — above the tidal merger window.
# Inputs are trusted; run `validate_parameters` on the host first.
function amplitude_phase_fd(
        f::AbstractRange{Float64}, params::Union{NamedTuple, AlignedTidalParameters},
        g::IMRPhenomXAS_NRTidalv3,
    )
    base = aligned_parameters(params)
    T, p = promote_parameters(merge(base, tidal_lambdas(params, base)))
    f_min, f_max = frequency_bounds(g, f)
    f_start = start_frequency(g, f_min)
    amplitude = zeros(T, length(f))
    phase = zeros(T, length(f))
    lo, hi = frequency_slice(f, f_start, f_min, f_max)
    lo > hi && return (; amplitude, phase)

    f_ref = phenom_reference_frequency(g, f_start)
    remnant = xas_remnant(p.mass_1, p.mass_2, p.chi_1, p.chi_2)
    bbh_amplitude = xas_amplitude_coefficients(remnant, p.chi_1, p.chi_2)
    bbh_phase = xas_phase_coefficients(remnant, p.chi_1, p.chi_2)
    M_sec = (p.mass_1 + p.mass_2) * MTSUN_SI
    amp0 = phenom_amplitude_scale(p.mass_1, p.mass_2, p.luminosity_distance)
    norm = amp0 * sqrt(2 * remnant.eta / 3) * Float64(π)^(-1 / 6)
    cutoff = 0.3 / M_sec
    tidal = nrtidalv3_model(p.mass_1, p.mass_2, p.chi_1, p.chi_2, p.lambda_1, p.lambda_2)
    f_merger = nrtidalv3_merger_frequency(p.mass_1, p.mass_2, p.chi_1, p.chi_2, p.lambda_1, p.lambda_2)
    Mf_merger = M_sec * f_merger
    f_align = nrtidalv3_alignment_frequency(f, f_merger)
    Mfref = M_sec * f_ref
    Mf_align = M_sec * f_align
    bbh_ref = phenomxas_phase(bbh_phase, Mfref)
    linb = nrtidalv3_phase_derivative(Mf_align, tidal, Mf_merger) - xas_dphase(bbh_phase, Mf_align)
    phi_ref = nrtidalv3_phase_correction(Mfref, tidal, Mf_merger)

    nr_phase = zeros(T, length(f))
    for i in eachindex(f)
        if f[i] > 0
            nr_phase[i] = nrtidalv3_nr_phase(M_sec * f[i], tidal)
        end
    end
    nrtidalv3_freeze_minimum!(nr_phase, f, 0.9 * f_merger)

    phase_start = 1.15 * Mf_merger
    phase_end = 1.35 * Mf_merger
    amplitude_end = 1.2 * Mf_merger
    for i in lo:hi
        frequency = f[i]
        frequency <= cutoff || continue
        Mf = M_sec * frequency
        bbh_amp = norm * phenomxas_amplitude(bbh_amplitude, Mf)
        x = (Float64(π) * Mf)^(2 / 3)
        tidal_amp = nrtidal_amplitude_correction(x, tidal.kappa, amp0)
        window = 1 - planck_taper(Mf, Mf_merger, amplitude_end)
        signed = window * (bbh_amp + tidal_amp)
        taper = planck_taper(Mf, phase_start, phase_end)
        psi = nr_phase[i] * (1 - taper) + nrtidalv3_pn_phase(Mf, tidal) * taper +
            nrtidalv3_spin_phase(Mf, tidal)
        bbh = phenomxas_phase(bbh_phase, Mf)
        phi = nrtidalv3_xas_phase(bbh, linb, Mf, Mfref, bbh_ref, phi_ref, p.phase, psi)
        amplitude[i], phase[i] = canonical_amplitude_phase(signed, phi)
    end
    return (; amplitude, phase)
end
