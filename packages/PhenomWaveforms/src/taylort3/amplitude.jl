# Amplitude of the (2,2) mode of TaylorT3, relative to its leading order:
#
#     h₂₂ ∝ x H₂₂ exp(-2iψ),    H₂₂ = Σₖ (aₖ + bₖ log v + i cₖ) vᵏ,    v = √x = (π M f)^(1/3).
#
# Without spins H₂₂ is Eq. (11) of arXiv:2304.11185, to 4PN order. The spin terms are those of Henry,
# Marsat & Khalil, PRD 106, 124018 (2022), arXiv:2209.00374, to 3.5PN order, with the multipole
# constants of black holes. Both define the spins as `pn_variables` does, and ψ and x as in model.jl.

const MAX_TAYLORT3_AMPLITUDE_ORDER = 8

# The logarithm in the papers is log(16x) = 4 log 2 + 2 log v.
function h22_log_terms(ν)
    z = zero(ν)
    return promote(z, z, z, z, z, z, -856 / 105, z, 45796 / 2205 + 15284 / 441 * ν, z)
end

function h22_real_terms(ν)
    z = zero(ν)
    tail = GAMMA + 2 * log(2)
    return promote(
        one(ν),
        z,
        -107 / 42 + 55 / 42 * ν,
        2π,
        evalpoly(ν, (-2173 / 1512, -1069 / 216, 2047 / 1512)),
        π * (-107 / 21 + 34 / 21 * ν),
        evalpoly(
            ν,
            (
                27027409 / 646800 - 856 / 105 * tail + 2 / 3 * π^2,
                -278185 / 33264 + 41 / 96 * π^2,
                -20261 / 2772,
                114635 / 99792,
            ),
        ),
        π * evalpoly(ν, (-2173 / 756, -2495 / 378, 40 / 27)),
        evalpoly(
            ν,
            (
                -846557506853 / 12713500800 + 45796 / 2205 * tail - 107 / 63 * π^2,
                -336005827477 / 4237833600 + 15284 / 441 * tail - 9755 / 32256 * π^2,
                256450291 / 7413120 - 1025 / 1008 * π^2,
                -81579187 / 15567552,
                26251249 / 31135104,
            ),
        ),
        z,
    )
end

function h22_imaginary_terms(ν)
    z = zero(ν)
    return promote(
        z,
        z,
        z,
        z,
        z,
        -24 * ν,
        428 / 105 * π,
        evalpoly(ν, (0, 14333 / 162, -4066 / 945)),
        -π * (22898 / 2205 + 219314 / 2205 * ν),
        z,
    )
end

function h22_real_spin_terms(ν, δ, S, Σ)
    D = δ * Σ
    A = 2 * S + D
    z = zero(A * ν)
    return promote(
        z,
        z,
        z,
        -2 * S - 2 / 3 * D,
        A^2,
        (-163 / 63 - 92 / 63 * ν) * S + (-1 / 21 + 20 / 63 * ν) * D,
        -4π * S -
            4 / 3 * π * D +
            (-71 / 9 + 136 / 21 * ν) * S^2 +
            (-739 / 63 + 136 / 21 * ν) * S * D +
            evalpoly(ν, (-26 / 7, 347 / 21, -136 / 21)) * Σ^2,
        evalpoly(ν, (1061 / 84, 4043 / 84, 499 / 84)) * S +
            evalpoly(ν, (3931 / 756, 7813 / 378, 1025 / 252)) * D +
            2π * A^2 +
            4 / 3 * A^2 * (S + D),
        z,
        z,
    )
end

function h22_imaginary_spin_terms(S)
    z = zero(S)
    return promote(z, z, z, z, z, z, -4 / 3 * S, z, z, z)
end

function taylort3_amplitude_series((; ν, δ, S, Σ), order, spin_order)
    return (;
        a = pn_truncate(
            h22_real_terms(ν),
            h22_real_spin_terms(ν, δ, S, Σ),
            order,
            spin_order,
        ),
        b = h22_log_terms(ν) .* (PN_ORDERS .<= order),
        c = pn_truncate(
            h22_imaginary_terms(ν),
            h22_imaginary_spin_terms(S),
            order,
            spin_order,
        ),
    )
end

# H₂₂ at v.
function taylort3_relative_amplitude(v, (; a, b, c))
    return complex(evalpoly(v, a) + log(v) * evalpoly(v, b), evalpoly(v, c))
end
