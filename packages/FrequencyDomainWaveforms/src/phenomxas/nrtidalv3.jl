# IMRPhenomXAS plus the NRTidalv3 tidal layer.
#
# The black-hole amplitude and phase are the native PhenomXAS model. Tidal and
# spin-tidal corrections, the merger taper and the coalescence-time condition at
# `min(f_merger, f_Nyquist)` follow ripple's `IMRPhenomXAS_NRTidalv3`
# (GW-JAX-Team/ripple 3a61e76). The final `π` puts the strain in this package's
# polarization convention, the same shift `phenomxas_model` applies.

function check_waveform_inputs(
    g::IMRPhenomXAS_NRTidalv3,
    delta_f,
    params::NamedTuple,
    f_start,
    f_max,
)
    return check_waveform_inputs(
        IMRPhenomXAS(
            g.reference_frequency,
            g.minimum_frequency,
            g.maximum_frequency,
            g.pn_amplitude_order,
        ),
        delta_f,
        params,
        f_start,
        f_max,
    )
end

# Nyquist-style point one bin past the grid, then the merger frequency when it is earlier.
function nrtidalv3_alignment_frequency(f::AbstractRange{<:Real}, f_merger)
    f_end = last(f) + step(f)
    if f_merger < f_end
        return f_merger
    end
    return f_end + zero(f_merger)
end

function nrtidalv3_xas_phase(bbh, linb, Mf, Mfref, bbh_ref, phi_ref, coalescence_phase, psi)
    return bbh +
        linb * (Mf - Mfref) -
        bbh_ref +
        phi_ref +
        PI_4 +
        2 * coalescence_phase -
        psi -
        Float64(π)
end

struct NRTidalv3Coefficients{BA, BP, TM, T}
    bbh_amplitude::BA
    bbh_phase::BP
    tidal::TM
    cutoff::T
    M_sec::T
    norm::T
    amp0::T
    Mf_merger::T
    amplitude_end::T
    phase_start::T
    phase_end::T
    linb::T
    Mfref::T
    bbh_ref::T
    phi_ref::T
    coalescence_phase::T
end

struct NRTidalv3Kernel{C, V}
    coefficients::C
    nr_phase::V
end

function (kernel::NRTidalv3Kernel)(f, i)
    k = kernel.coefficients
    frequency = f[i]
    frequency <= k.cutoff || return (zero(k.amp0), zero(k.amp0))
    Mf = k.M_sec * frequency
    Mf < k.amplitude_end || return (zero(k.amp0), zero(k.amp0))
    return nrtidalv3_sample(k, Mf, kernel.nr_phase[i])
end

function nrtidalv3_sample(k, Mf, nr)
    f13 = cbrt(Mf)
    v = NRTIDAL_PI_CBRT * f13
    x = v * v
    bbh_amp = k.norm * phenomxas_amplitude(k.bbh_amplitude, Mf, f13)
    tidal_amp = nrtidal_amplitude_correction_from_v(v, x, k.tidal.kappa, k.amp0)
    window = 1 - planck_taper(Mf, k.Mf_merger, k.amplitude_end)
    signed = window * (bbh_amp + tidal_amp)
    psi = nrtidalv3_blend(k, Mf, v, nr) + nrtidalv3_spin_phase_from_v(v, x, k.tidal)
    bbh = phenomxas_phase(k.bbh_phase, Mf, f13)
    phi = nrtidalv3_xas_phase(
        bbh,
        k.linb,
        Mf,
        k.Mfref,
        k.bbh_ref,
        k.phi_ref,
        k.coalescence_phase,
        psi,
    )
    return canonical_amplitude_phase(signed, phi)
end

# Nonnegative amplitude and unwrapped phase. Zero outside `[f_start, f_max]`, above the
# inclusive PhenomXAS cutoff, and — through the Planck taper — above the tidal merger window.
# Inputs are trusted; run `validate_parameters` on the host first.
function build_kernel(
    f::AbstractRange{<:Real},
    p,
    g::IMRPhenomXAS_NRTidalv3,
    f_start,
    f_max,
)
    f_ref = phenom_reference_frequency(g, f_start)
    remnant = xas_remnant(p.mass_1, p.mass_2, p.chi_1, p.chi_2)
    bbh_amplitude = xas_amplitude_coefficients(remnant, p.chi_1, p.chi_2)
    bbh_phase = xas_phase_coefficients(remnant, p.chi_1, p.chi_2)
    M_sec = (p.mass_1 + p.mass_2) * MTSUN_SI
    amp0 = phenom_amplitude_scale(p.mass_1, p.mass_2, p.luminosity_distance)
    norm = amp0 * sqrt(2 * remnant.eta / 3) * Float64(π)^(-1 / 6)
    cutoff = 0.3 / M_sec
    tidal = nrtidalv3_model(p.mass_1, p.mass_2, p.chi_1, p.chi_2, p.lambda_1, p.lambda_2)
    f_merger = nrtidalv3_merger_frequency(
        p.mass_1,
        p.mass_2,
        p.chi_1,
        p.chi_2,
        p.lambda_1,
        p.lambda_2,
    )
    Mf_merger = M_sec * f_merger
    f_align = nrtidalv3_alignment_frequency(f, f_merger)
    Mfref = M_sec * f_ref
    Mf_align = M_sec * f_align
    bbh_ref = phenomxas_phase(bbh_phase, Mfref)
    linb = nrtidalv3_phase_derivative(Mf_align, tidal, Mf_merger) -
        xas_dphase(bbh_phase, Mf_align)
    phi_ref = nrtidalv3_phase_correction(Mfref, tidal, Mf_merger)

    phase_start = 1.15 * Mf_merger
    phase_end = 1.35 * Mf_merger
    amplitude_end = 1.2 * Mf_merger
    nr_phase = nrtidalv3_grid_phase(f, M_sec, tidal, cutoff, amplitude_end, f_merger)

    coefficients = NRTidalv3Coefficients(
        bbh_amplitude,
        bbh_phase,
        tidal,
        cutoff,
        M_sec,
        norm,
        amp0,
        Mf_merger,
        amplitude_end,
        phase_start,
        phase_end,
        linb,
        Mfref,
        bbh_ref,
        phi_ref,
        p.phase,
    )
    return NRTidalv3Kernel(coefficients, nr_phase)
end

function nrtidalv3_grid_phase(f, M_sec, tidal, cutoff, amplitude_end, f_merger)
    nr_phase = zeros(typeof(M_sec), length(f))
    for (i, fi) in pairs(f)
        if fi > 0 && fi <= cutoff && M_sec * fi < amplitude_end
            nr_phase[i] = nrtidalv3_nr_phase(M_sec * fi, tidal)
        end
    end
    return nrtidalv3_freeze_minimum!(nr_phase, f, 0.9 * f_merger)
end

function nrtidalv3_blend(k, Mf, v, nr)
    Mf <= k.phase_start && return nr
    return nrtidalv3_blend_pn(k, Mf, v, nr)
end

function nrtidalv3_blend_pn(k, Mf, v, nr)
    taper = planck_taper(Mf, k.phase_start, k.phase_end)
    return nr * (1 - taper) + nrtidalv3_pn_phase_from_v(v, k.tidal) * taper
end
