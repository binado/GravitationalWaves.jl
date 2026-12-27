# SPDX-License-Identifier: GPL-3.0-or-later
# (2,2) mode, nonquasicircular corrections and merger-ringdown ansatz of pySEOBNR 0.3.7;
# see ../NOTICE.md. Matching uses derivatives of the continuous solution instead of sampled splines.

# Logarithm of the factorized (2,2) mode along the trajectory, at time `t` in units of the total mass.
function log_inspiral_mode(e, t)
    r, phi, pr, L = e.solution(t)
    H = e.H
    omega = orbital_frequency(H, r, pr, L)
    omega_circular = circular_frequency(H, r, L)
    energy = H.nu * H(r, pr, L)
    return log_factorized_mode(
        e.modes[1, 2],
        H.nu,
        phi - e.phi_ref,
        L,
        omega,
        omega_circular,
        energy,
    )
end

# Radial-velocity functions that multiply the amplitude (first three) and phase (last two).
function nonquasicircular_basis(e, t)
    r, _, pr, L = e.solution(t)
    p = pr / (r * orbital_frequency(e.H, r, pr, L))
    return SVector(p^2, p^2 / r, p^2 / (r * sqrt(r)), p, p * pr^2)
end

# Value and first two derivatives of a function of one variable.
struct Derivative{L <: Level, F}
    f::F
end
Derivative(::Type{L}, f::F) where {L <: Level, F} = Derivative{L, F}(f)
(d::Derivative{L})(t) where {L} = derivative(L, d.f, t)
jet(f, t) = (f(t), derivative(OUTER, f, t), derivative(OUTER, Derivative(INNER, f), t))

# Amplitude, its products with the first three basis functions, phase, and the last two basis functions.
struct MatchingFunctions{E}
    e::E
end
function (f::MatchingFunctions)(t)
    h = log_inspiral_mode(f.e, t)
    n = nonquasicircular_basis(f.e, t)
    amplitude = exp(real(h))
    return SVector(
        amplitude,
        amplitude * n[1],
        amplitude * n[2],
        amplitude * n[3],
        imag(h),
        n[4],
        n[5],
    )
end

# Corrections that give the mode the calibrated amplitude, frequency and their slopes at attachment.
# The amplitude has a maximum there, so this time is also the peak of the waveform.
function nonquasicircular_corrections(e)
    t, H = e.t_attach, e.H
    y0, y1, y2 = jet(MatchingFunctions(e), t)
    amplitudes = hcat(y0, y1, y2)'
    target = H.nu * SVector(iv_habs(H), 0, iv_hdotdot(H))
    a = SMatrix{3, 3}(amplitudes[:, SVector(2, 3, 4)]) \ (target - amplitudes[:, 1])
    rates = hcat(y1, y2)'
    slowdown = SVector(abs(iv_omega(H)), abs(iv_omegadot(H)))
    # Upstream matches magnitudes; the mode phase decreases.
    b = SMatrix{2, 2}(rates[:, SVector(6, 7)]) \ (-slowdown - rates[:, 5])
    return (; a, b)
end

function log_corrected_mode(e, nqc, t)
    n = nonquasicircular_basis(e, t)
    # The amplitude factor may become negative after the attachment, hence the complex logarithm.
    return log_inspiral_mode(e, t) +
        log(complex(1 + dot(nqc.a, n[SVector(1, 2, 3)]))) +
        im * dot(nqc.b, n[SVector(4, 5)])
end

# Merger-ringdown ansatz for the time `t` after attachment, where amplitude and frequency continue
# the corrected inspiral.
struct Ringdown{T <: Real}
    amplitude_offset::T
    amplitude_scale::T
    amplitude_rate::T
    amplitude_shift::T
    phase0::T
    phase_scale::T
    phase_rate::T
    phase_shift::T
    decay::T
    frequency::T
end

function Ringdown(H::AlignedHamiltonian, phase0)
    omega = qnm_220(final_spin(H)) / final_mass(H)
    decay, frequency = -imag(omega), real(omega)
    c1, c2, d1, d2 = mr_c1f(H), mr_c2f(H), mr_d1f(H), mr_d2f(H)
    # Keeps the attachment point an amplitude maximum.
    if -decay > 2 * c1 * tanh(c2)
        c1 = -decay / (2 * tanh(c2))
    end
    amplitude = H.nu * iv_habs(H)
    slope = decay * amplitude
    return Ringdown(promote(
        amplitude - slope * cosh(c2) * sinh(c2) / c1,
        slope * cosh(c2)^2 / c1,
        c1,
        c2,
        phase0,
        (frequency - abs(iv_omega(H))) * (1 + d2) / (d1 * d2),
        d1,
        d2,
        decay,
        frequency,
    )...)
end

# Logarithm of the mode in the ringdown.
function (m::Ringdown)(t)
    envelope = m.amplitude_scale * tanh(m.amplitude_rate * t + m.amplitude_shift) +
        m.amplitude_offset
    drift = log((1 + m.phase_shift * exp(-m.phase_rate * t)) / (1 + m.phase_shift))
    return complex(
        log(envelope) - m.decay * t,
        m.phase0 - m.phase_scale * drift - m.frequency * t,
    )
end
