# SPDX-License-Identifier: GPL-3.0-or-later
# Nonquasicircular corrections and merger-ringdown ansatz of pySEOBNR 0.3.7; see ../NOTICE.md. Matching
# uses exact time derivatives instead of sampled splines.

# `mode_factors` of the multipole `c` in the state `u`.
function mode_factors(e, u, c::Multipole)
    r, _, pr, L = u
    H = e.H
    omega = orbital_frequency(H, r, pr, L)
    omega_circular = circular_frequency(H, r, L)
    energy = H.nu * H(r, pr, L)
    return mode_factors(c, H.nu, L, omega, omega_circular, energy)
end

# Time from the attachment of a mode to that of the others, in units of the total mass.
attachment_lead((l, m)) = (l, m) == (5, 5) ? 10.0 : 0.0

# Power of v whose coefficient fixes the amplitude of a mode at attachment, and the smallest amplitude
# used there, as a fraction of the one of (2,2).
amplitude_term(::Val) = nothing
amplitude_term(::Val{(2, 1)}) = (; power = 7, floor = 1 / 300)
amplitude_term(::Val{(5, 5)}) = (; power = 5, floor = 1 / 2000)

# The multipole (ℓ, m) to return, attached at time `t`. The factorized (2,1) and (5,5) can vanish close
# to the merger, so an additional term brings them to the calibrated amplitude. The energy flux does not
# contain it.
function calibrated_multipole(e, (l, m), t)
    c = e.modes[l - 1, m]
    term = amplitude_term(Val((l, m)))
    isnothing(term) && return c
    u = e.solution(t)
    prefactor, residual = mode_factors(e, u, c)
    # Equal masses and spins, where the mode vanishes at all times.
    iszero(primal(real(residual))) && return c
    r, _, pr, L = u
    amplitude = signed_amplitude(e.binary, Val((l, m)))
    smallest = term.floor * input_values(e.binary, Val((2, 2))).amplitude
    if abs(amplitude) < smallest
        amplitude = amplitude <= -1.0e-4 ? -smallest : smallest
    end
    v = cbrt(orbital_frequency(e.H, r, pr, L))
    missing_part = e.binary.nu * amplitude / exp(real(prefactor)) - real(residual)
    return with_amplitude_term(c, missing_part / v^term.power, term.power)
end

# Radial-velocity functions that multiply the amplitude (first three) and phase (last two).
function nonquasicircular_basis(e, u)
    r, _, pr, L = u
    p = pr / (r * orbital_frequency(e.H, r, pr, L))
    return SVector(p^2, p^2 / r, p^2 / (r * sqrt(r)), p, p * pr^2)
end

# Amplitude, its products with the first three basis functions, phase, and the last two basis functions.
# The amplitude has the sign of the residual one, so that both are smooth where the mode vanishes.
function matching_functions(e, u, c)
    prefactor, residual = mode_factors(e, u, c)
    n = nonquasicircular_basis(e, u)
    # Only (3,3) has an imaginary residual. A mode that vanishes has no phase of its own.
    tilt = iszero(primal(real(residual))) ?
        zero(real(residual)) :
        imag(residual) / real(residual)
    amplitude = exp(real(prefactor)) * real(residual) * sqrt(1 + tilt^2)
    phase = imag(prefactor) + imag(log(complex(one(tilt), tilt))) - c.m * (u[2] - e.phi_ref)
    return SVector(
        amplitude,
        amplitude * n[1],
        amplitude * n[2],
        amplitude * n[3],
        phase,
        n[4],
        n[5],
    )
end

# Values and first two time derivatives of the matching functions at time `t`. The equations of motion
# give the velocity, and applied to a moving state its rate of change.
function matching_jets(e, t::T, c) where {T <: Real}
    (; H, modes, phi_ref) = map_reals(Jet{T}, (; e.H, e.modes, e.phi_ref))
    c = map_reals(Jet{T}, c)
    u = e.solution(t)
    velocity = equations_of_motion(u, e, t)
    moving = Jet.(u, velocity, zero(T))
    acceleration = getfield.(equations_of_motion(moving, (; H, modes), t), :rate)
    y = matching_functions((; H, modes, phi_ref), Jet.(u, velocity, acceleration), c)
    return getfield.(y, :value), getfield.(y, :rate), getfield.(y, :acceleration)
end

# Corrections that give the multipole `c` the calibrated amplitude, frequency and their slopes when it is
# attached at time `t`, and the values with which the ringdown starts. The amplitude of (2,2) has a maximum there, which defines the
# origin of time.
function nonquasicircular_corrections(e, c, t)
    y0, y1, y2 = matching_jets(e, t, c)
    input = input_values(e.binary, Val((c.l, c.m)))
    amplitudes = hcat(y0, y1, y2)'
    # The odd-m modes of binaries with equal masses and spins vanish at all times. The limit of their
    # corrections depends on how that point is approached, so they are left out, also of the derivatives.
    # Otherwise the calibrated amplitude is positive.
    vanishes = iszero(primal(y0[1]))
    target = vanishes ?
        amplitudes[:, 1] :
        sign(y0[1]) *
            e.binary.nu *
            SVector(input.amplitude, input.amplitude_rate, input.amplitude_acceleration)
    a = vanishes ?
        zero(target) :
        SMatrix{3, 3}(amplitudes[:, SVector(2, 3, 4)]) \ (target - amplitudes[:, 1])
    rates = hcat(y1, y2)'
    # Upstream matches magnitudes; the mode phase decreases.
    b = SMatrix{2, 2}(rates[:, SVector(6, 7)]) \
        (-SVector(input.frequency, input.frequency_rate) - rates[:, 5])
    start = (;
        amplitude = target[1],
        amplitude_rate = target[2],
        phase = y0[5] + dot(b, y0[SVector(6, 7)]),
        input.frequency,
    )
    return (; a, b, start)
end

# The corrected mode without its fast phase: h_ℓm exp(imϕ) in units of the total mass.
function mode_envelope(e, nqc, u, c)
    prefactor, residual = mode_factors(e, u, c)
    n = nonquasicircular_basis(e, u)
    return exp(prefactor + im * dot(nqc.b, n[SVector(4, 5)])) *
        residual *
        (1 + dot(nqc.a, n[SVector(1, 2, 3)]))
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

# `start` comes from `nonquasicircular_corrections`. The remnant is an argument because its spin is not
# always that of an aligned binary.
function Ringdown(b, mode, start, final_mass, final_spin)
    omega = qnm_frequency(final_spin, Val(mode)) / final_mass
    decay, frequency = -imag(omega), real(omega)
    (; c1, c2, d1, d2) = ringdown_coefficients(b, Val(mode))
    # Keeps the attachment point an amplitude maximum of the dominant mode.
    if mode == (2, 2) && -decay > 2 * c1 * tanh(c2)
        c1 = -decay / (2 * tanh(c2))
    end
    slope = start.amplitude_rate + decay * start.amplitude
    return Ringdown(promote(
        start.amplitude - slope * cosh(c2) * sinh(c2) / c1,
        slope * cosh(c2)^2 / c1,
        c1,
        c2,
        start.phase,
        (frequency - start.frequency) * (1 + d2) / (d1 * d2),
        d1,
        d2,
        decay,
        frequency,
    )...)
end

function (m::Ringdown)(t)
    envelope = m.amplitude_scale * tanh(m.amplitude_rate * t + m.amplitude_shift) +
        m.amplitude_offset
    drift = log((1 + m.phase_shift * exp(-m.phase_rate * t)) / (1 + m.phase_shift))
    return envelope *
        exp(complex(-m.decay * t, m.phase0 - m.phase_scale * drift - m.frequency * t))
end
