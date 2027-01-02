# Series Σₖ (aₖ + bₖ log u + cₖ log²u) uᵏ, k = 0…9, shared by TaylorF2 and TaylorT3. The only nonzero c is
# at k = 8. The coefficients are generated in pn_coefficients.jl.

const PN_ORDERS = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9)
const MAX_PN_PHASE_ORDER = 9
const MAX_PN_SPIN_ORDER = 8

# Orders of the phase and of its spin terms, with -1 for the highest ones.
function pn_orders(g)
    phase = g.pn_phase_order == -1 ? MAX_PN_PHASE_ORDER : g.pn_phase_order
    spin = g.pn_spin_order == -1 ? MAX_PN_SPIN_ORDER : g.pn_spin_order
    return phase, spin
end

# Arguments of the generated coefficients: the mass ratio, the mass difference and the spins.
function pn_variables(m1, m2, χ1, χ2)
    X1, X2 = m1 / (m1 + m2), m2 / (m1 + m2)
    return (; ν = X1 * X2, δ = X1 - X2, S = X1^2 * χ1 + X2^2 * χ2, Σ = X2 * χ2 - X1 * χ1)
end

# `a` and `b` are pairs of coefficients: without spins, and what the spins add.
function pn_series(a, b, c, phase_order, spin_order)
    return (;
        a = pn_truncate(a..., phase_order, spin_order),
        b = pn_truncate(b..., phase_order, spin_order),
        c = c * (phase_order >= 8),
    )
end

function pn_truncate(plain, spin, phase_order, spin_order)
    return plain .* (PN_ORDERS .<= phase_order) .+
        spin .* (PN_ORDERS .<= min(phase_order, spin_order))
end

function pn_sum(u, (; a, b, c))
    l = log(u)
    return evalpoly(u, a) + l * (evalpoly(u, b) + l * c * u^8)
end
