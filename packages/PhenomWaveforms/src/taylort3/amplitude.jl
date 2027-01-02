# Amplitude of the (2,2) mode of TaylorT3, relative to its leading order:
#
#     h₂₂ ∝ x H₂₂ exp(-2iψ),    H₂₂ = Σₖ (aₖ + bₖ log v + i cₖ) vᵏ,    v = √x = (π M f)^(1/3).
#
# The coefficients are in pn_coefficients.jl, and their sources in gen/physics.jl.
function taylort3_amplitude_series((; ν, δ, S, Σ), order, spin_order)
    return (;
        a = pn_truncate(
            h22_real_terms(ν),
            h22_real_spin_terms(ν, δ, S, Σ),
            order,
            spin_order,
        ),
        b = h22_real_log_terms(ν) .* (PN_ORDERS .<= order),
        c = pn_truncate(
            h22_imaginary_terms(ν),
            h22_imaginary_spin_terms(ν, δ, S, Σ),
            order,
            spin_order,
        ),
    )
end

# H₂₂ at v.
function taylort3_relative_amplitude(v, (; a, b, c))
    return complex(evalpoly(v, a) + log(v) * evalpoly(v, b), evalpoly(v, c))
end
