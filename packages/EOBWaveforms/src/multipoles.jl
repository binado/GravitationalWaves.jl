# SPDX-License-Identifier: GPL-3.0-or-later
# Derived from pySEOBNR 0.3.7 (waveform.pyx and GSF_fits.py); see ../NOTICE.md.

const LMAX = 8

# Scalar harmonic Y_{L,-m}(π/2, 0) with upstream's signs, for even L + m.
function equatorial_harmonic(L, m)
    ratio = prod((k - 1) / k for n in (L - m, L + m) for k in 2:2:n; init = (2 * L + 1) /
        4π)
    return (-1)^((L - m) ÷ 2) * sqrt(ratio)
end

# Everything one factorized multipole needs apart from the dynamics. The tuples hold polynomial
# coefficients in v (or in v_h = (H Ω)^(1/3) for `delta_h`), lowest power first.
struct Multipole{T <: Real}
    l::Int
    m::Int
    # Newtonian prefactor and harmonic, without the mass difference for odd m.
    newtonian::Complex{T}
    # That mass difference for odd m, one for even m.
    weight::T
    rho::NTuple{11, T}
    rho_log::NTuple{11, T}
    f::NTuple{11, T}
    f_h::T # imaginary v_h^6 term of (3,3)
    delta::NTuple{11, T}
    delta_h::NTuple{11, T}
end

parity(c::Multipole) = isodd(c.l + c.m)

function map_reals(f, c::Multipole)
    return Multipole(
        c.l,
        c.m,
        map_reals(f, c.newtonian),
        map_reals(f, c.weight),
        map_reals(f, c.rho),
        map_reals(f, c.rho_log),
        map_reals(f, c.f),
        map_reals(f, c.f_h),
        map_reals(f, c.delta),
        map_reals(f, c.delta_h),
    )
end

# The multipole with the coefficient of vᵖ in `f` set to `value`.
function with_amplitude_term(c::Multipole, value, p)
    return Multipole(
        c.l,
        c.m,
        c.newtonian,
        c.weight,
        c.rho,
        c.rho_log,
        Base.setindex(c.f, value, p + 1),
        c.f_h,
        c.delta,
        c.delta_h,
    )
end

"""
    multipoles(binary::AlignedBinary) -> Matrix{Multipole}

Waveform multipoles of a binary, with (ℓ, m) at index `[ℓ - 1, m]`; entries with `m > ℓ` are zero.
"""
function multipoles(binary::AlignedBinary{T}) where {T}
    (; X_1, X_2, chi_1, chi_2, nu) = binary
    rho, rho_log, f, f_h, delta, delta_h = ntuple(_ -> zeros(T, 9, 9, 11), 6)
    chiS, chiA, dm = (chi_1 + chi_2) / 2, (chi_1 - chi_2) / 2, X_1 - X_2
    a = (1 - 2 * nu) * chiS + dm * chiA
    rho_coefficients!(rho, rho_log, f, f_h, nu, dm, a, chiS, chiA)
    delta_coefficients!(delta, delta_h, nu, dm, chiS, chiA)
    add_self_force_terms!(rho, rho_log, nu)
    row(x, l, m) = ntuple(n -> x[l + 1, m + 1, n], Val(11))
    return [
        Multipole{T}(
            l,
            m,
            newtonian_prefactor(X_1, X_2, l, m),
            isodd(m) ? dm : one(T),
            Base.setindex(row(rho, l, m), one(T), 1),
            row(rho_log, l, m),
            row(f, l, m),
            f_h[l + 1, m + 1, 7],
            row(delta, l, m),
            row(delta_h, l, m),
        )
        for l in 2:LMAX, m in 1:LMAX
    ]
end

# Nonspinning second-order self-force corrections, as (ℓ, m, power, constant, linear in ν).
const SELF_FORCE_RHO = (
    (2, 2, 8, 0.0, 21.2),
    (2, 2, 10, 0.0, -411.0),
    (3, 3, 8, 0.0, 12.0),
    (3, 3, 10, 0.0, -215.0),
    (2, 1, 6, 0.0, 1.65),
    (2, 1, 8, 0.0, 26.5),
    (2, 1, 10, 0.0, 80.0),
    (4, 4, 6, 0.0, -3.56),
    (4, 4, 8, 0.0, 15.6),
    (4, 4, 10, 0.0, -216.0),
    (5, 5, 4, 0.0, -2.61),
    (5, 5, 6, 0.0, 1.25),
    (5, 5, 8, 0.0, -35.7),
    (3, 2, 6, 0.0, 0.333),
    (3, 2, 8, 0.0, -6.5),
    (3, 2, 10, -1312549797426453052 / 176264081083715625, 98.0),
    (4, 3, 4, 0.0, -0.654),
    (4, 3, 6, 0.0, -3.69),
    (4, 3, 8, -2465107182496333 / 460490801971200, 18.5),
)

function add_self_force_terms!(rho, rho_log, nu)
    for (l, m, n, constant, linear) in SELF_FORCE_RHO
        rho[l + 1, m + 1, n + 1] += constant + linear * nu
    end
    rho_log[4, 3, 11] += 18778864 / 12629925
    rho_log[5, 4, 9] += 174381 / 67760
    return nothing
end

# Newtonian multipole prefactor times Y_{ℓ-ϵ, -m}(π/2, 0). For odd m the mass difference is
# divided out, using X₁ᵏ - X₂ᵏ = (X₁ - X₂) Σᵢ X₁ⁱ X₂ᵏ⁻¹⁻ⁱ; it multiplies ρˡ instead.
function newtonian_prefactor(X_1, X_2, l, m)
    l >= m || return zero(complex(X_1))
    odd = isodd(l + m)
    k = l + odd - 1
    c = iseven(m) ? X_2^k + X_1^k : -sum(X_1^i * X_2^(k - 1 - i) for i in 0:(k - 1))
    n = (im * m)^l * 8π / prod(1:2:(2 * l + 1))
    if odd
        n *= -2im *
            sqrt(
                (2 * l + 1) * (l + 2) * (l^2 - m^2) / ((2 * l - 1) * (l + 1) * l * (l - 1)),
            )
    else
        n *= sqrt((l + 1) * (l + 2) / (l * (l - 1)))
    end
    return n * X_1 * X_2 * c * equatorial_harmonic(l - odd, m)
end

# Factorized residual amplitude f_ℓm. For odd m it includes the mass difference that upstream keeps
# in the Newtonian prefactor.
function residual_amplitude(c::Multipole, v, vh)
    logarithm = eulergamma + log(2 * c.m * v)
    rho = evalpoly(v, c.rho) + evalpoly(v, c.rho_log) * logarithm
    amplitude = c.weight * rho^c.l + evalpoly(v, c.f)
    return complex(amplitude, c.f_h * vh^6)
end

# Quantities shared by all multipoles. `L` is the orbital angular momentum, `energy` the total one.
function source_terms(nu, L, omega, omega_circular, energy)
    v = cbrt(omega)
    return (;
        v,
        vh = cbrt(energy * omega),
        even = (energy^2 - 1) / (2 * nu) + 1,
        odd = v * L,
        v_phi = omega / cbrt(omega_circular)^2,
    )
end

# Energy flux through every multipole with 2 ≤ ℓ ≤ 8.
function radiation_flux(modes, nu, L, omega, omega_circular, energy)
    s = source_terms(nu, L, omega, omega_circular, energy)
    flux = zero(omega)
    for m in axes(modes, 2)
        # |T_ℓm|² = prefactor ∏ₛ (s² + khat4) / (ℓ!)²
        khat = m * energy * omega
        tail = 4π * khat / (1 - exp(-4π * khat))
        for j in 1:(max(m, 2) - 1)
            tail *= (1 + 4 * khat^2 / j^2)
        end
        for l in max(m, 2):LMAX
            tail *= (1 + 4 * khat^2 / l^2)
            c = modes[l - 1, m]
            source = parity(c) ? s.odd : s.even
            amplitude = abs2(c.newtonian) * abs2(residual_amplitude(c, s.v, s.vh))
            flux += m^2 * tail * source^2 * s.v_phi^(2 * (l + parity(c))) * amplitude
        end
    end
    return omega^2 * flux / 8π
end

# Radial and azimuthal radiation-reaction forces per reduced mass. `energy` is the total energy.
function radiation_reaction(modes, nu, pr, L, omega, omega_circular, energy)
    force = -radiation_flux(modes, nu, L, omega, omega_circular, energy) / (nu * omega)
    return force * pr / L, force
end

# log Γ and its derivatives: order -1 is loggamma, 0 digamma and k ≥ 1 polygamma(k). SpecialFunctions
# has no complex rules for ForwardDiff.
gamma_derivative(k, z::Complex{<:AbstractFloat}) = k < 0 ?
    loggamma(z) :
    k == 0 ? digamma(z) : polygamma(k, z)
function gamma_derivative(k, z::Complex{ForwardDiff.Dual{Tag, V, N}}) where {Tag, V, N}
    z0 = complex(ForwardDiff.value(real(z)), ForwardDiff.value(imag(z)))
    y, slope = gamma_derivative(k, z0), gamma_derivative(k + 1, z0)
    dre, dim = ForwardDiff.partials(real(z)), ForwardDiff.partials(imag(z))
    return complex(
        ForwardDiff.Dual{Tag}(real(y), real(slope) * dre - imag(slope) * dim),
        ForwardDiff.Dual{Tag}(imag(y), imag(slope) * dre + real(slope) * dim),
    )
end
function gamma_derivative(k, z::Complex{<:Jet})
    z0 = value(z)
    return chain(
        z,
        gamma_derivative(k, z0),
        gamma_derivative(k + 1, z0),
        gamma_derivative(k + 2, z0),
    )
end

# Logarithm of the resummed leading logarithms of the tail, with the scale r₀ = 2/√e.
function log_tail_factor(c::Multipole, omega, energy)
    k = c.m * omega
    khat = energy * k
    z = complex(c.l + 1 + zero(khat), -2 * khat)
    return gamma_derivative(-1, z) +
        π * khat +
        2im * khat * (log(4 * k) - 0.5) -
        log(factorial(c.l))
end

# Factors of the inspiral mode h_ℓm exp(imϕ) / (total mass), without nonquasicircular corrections: the
# logarithm of everything but the residual amplitude, and that amplitude. Only the latter can vanish,
# so the logarithm is finite and its imaginary part continuous in time.
function mode_factors(c::Multipole, nu, L, omega, omega_circular, energy)
    s = source_terms(nu, L, omega, omega_circular, energy)
    delta = evalpoly(s.v, c.delta) + evalpoly(s.vh, c.delta_h)
    source = parity(c) ? s.odd : s.even
    prefactor = log(c.newtonian * source) +
        (c.l + parity(c)) * log(s.v_phi) +
        log_tail_factor(c, omega, energy) +
        im * delta
    return prefactor, residual_amplitude(c, s.v, s.vh)
end
