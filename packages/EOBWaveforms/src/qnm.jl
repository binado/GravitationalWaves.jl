# Piecewise cubic with highest power first in each row of `coeffs`. The original knots are kept:
# resampling them loses up to 1e-5 at high spin.
function qnm_cubic(a, knots, coeffs)
    a <= last(knots) ||
        throw(ArgumentError("remnant spin $a exceeds the tabulated maximum $(last(knots))"))
    i = clamp(searchsortedlast(knots, a), firstindex(knots), lastindex(knots) - 1)
    return evalpoly(a - knots[i], (coeffs[i, 4], coeffs[i, 3], coeffs[i, 2], coeffs[i, 1]))
end

# Complex (2,2,0) frequency times the remnant mass. Negative spins use the retrograde branch.
function qnm_220(a)
    if a > 0
        return complex(
            qnm_cubic(a, QNM_POSITIVE_REAL_KNOTS, QNM_POSITIVE_REAL_COEFFS),
            qnm_cubic(a, QNM_POSITIVE_IMAG_KNOTS, QNM_POSITIVE_IMAG_COEFFS),
        )
    end
    return complex(
        qnm_cubic(-a, QNM_NEGATIVE_REAL_KNOTS, QNM_NEGATIVE_REAL_COEFFS),
        qnm_cubic(-a, QNM_NEGATIVE_IMAG_KNOTS, QNM_NEGATIVE_IMAG_COEFFS),
    )
end
