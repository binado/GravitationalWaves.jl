# Dimensionless time t is measured in total masses from the amplitude peak.
phenomt_theta(t, eta) = (-eta * t / 5)^(-1 / 8)
const THETA_CP = SVector(0.33, 0.45, 0.55, 0.65, 0.75, 0.82)
const INSPIRAL_MATRIX = lu(SMatrix{6, 6}([x^k for x in THETA_CP, k in 8:13]))
const LOG_PN = 107 / 280

function taylor_t3(x, pn)
    return x^3 /
        4 *
        (
            1 +
                pn.c1 * x^2 +
                pn.c15 * x^3 +
                pn.c2 * x^4 +
                pn.c25 * x^5 +
                (pn.c3 + LOG_PN * log(x)) * x^6 +
                pn.c35 * x^7
        )
end

function inspiral_frequency(x, pn, c)
    return taylor_t3(x, pn) + x^11 / 4 * evalpoly(x, Tuple(c))
end

# Integrate omega dt with dt/dtheta = 40 / (eta theta^9).
function inspiral_phase(x, eta, pn, c)
    l = log(x)
    return 10 /
        eta *
        (
            -x^(-5) / 5 -
                pn.c1 * x^(-3) / 3 -
                pn.c15 * x^(-2) / 2 -
                pn.c2 / x +
                pn.c25 * l +
                (pn.c3 + LOG_PN * (l - 1)) * x +
                pn.c35 * x^2 / 2 +
                x^3 *
                    evalpoly(
                        x,
                        (c[1] / 3, c[2] / 4, c[3] / 5, c[4] / 6, c[5] / 7, c[6] / 8),
                    )
        )
end

function inspiral_slope(x, eta, pn, c)
    v = 3 +
        5 * pn.c1 * x^2 +
        6 * pn.c15 * x^3 +
        7 * pn.c2 * x^4 +
        8 * pn.c25 * x^5 +
        (9 * (pn.c3 + LOG_PN * log(x)) + LOG_PN) * x^6 +
        10 * pn.c35 * x^7
    for i in eachindex(c)
        v += (10 + i) * c[i] * x^(7 + i)
    end
    return v * eta * x^11 / 160
end

# Merger frequency is a quartic in asinh(alpha*t). Integrate by parts,
# choosing the integration constant so phenomt_phase(0) = 0.
function merger_phase(t, alpha, w)
    x = asinh(alpha * t)
    y = sqrt(1 + (alpha * t)^2) / alpha
    i1 = t * x - y + 1 / alpha
    i2 = t * x^2 - 2 * x * y + 2 * t
    i3 = t * x^3 - 3 * x^2 * y + 6 * i1
    i4 = t * x^4 - 4 * x^3 * y + 12 * i2
    return w[1] * t + w[2] * i1 + w[3] * i2 + w[4] * i3 + w[5] * i4
end

function phase_model(args, chi1, chi2, qnm)
    eta, _, _, delta = args
    (; ring, alpha) = qnm
    pn = omega_pn(eta, delta, chi1, chi2)
    # In the three-region model t0 calibrates only the first collocation point.
    early = -5 / (eta * THETA_CP[1]^8)
    t0 = taylor_t0(args...)
    values = SVector(
        taylor_t3(phenomt_theta(early - t0, eta), pn),
        frequency_cp1(args...),
        frequency_cp2(args...),
        frequency_cp3(args...),
        frequency_cp4(args...),
        frequency_cp5(args...),
    )
    rhs = 4 .* (values .- taylor_t3.(THETA_CP, Ref(pn))) ./ THETA_CP.^3
    c = INSPIRAL_MATRIX \ rhs

    peak = peak_frequency(args...)
    d2 = frequency_d2(args...)
    d3 = frequency_d3(args...)
    d1 = (1 + d3) * (ring - peak) / (d2 * d3)
    # Match frequency and its derivative at both boundaries, plus one interior value.
    cut = -5 / (eta * 0.81^8)
    w = merger_coefficients(
        cut,
        -5 / (eta * 0.95^8),
        inspiral_frequency(0.81, pn, c),
        inspiral_slope(0.81, eta, pn, c),
        merger_frequency_cp(args...),
        peak,
        ring,
        alpha,
        d2,
        d3,
    )
    offset = merger_phase(cut, alpha, w) - inspiral_phase(0.81, eta, pn, c)
    return (; eta, pn, c, cut, w, alpha, offset, ring, d1, d2, d3)
end

function phenomt_frequency(t, p)
    if t < p.cut
        return inspiral_frequency(phenomt_theta(t, p.eta), p.pn, p.c)
    elseif t <= 0
        return evalpoly(asinh(p.alpha * t), p.w)
    end
    z = p.d3 * exp(-p.d2 * t)
    return p.ring - p.d1 * p.d2 * z / (1 + z)
end

function phenomt_phase(t, p)
    if t < p.cut
        return inspiral_phase(phenomt_theta(t, p.eta), p.eta, p.pn, p.c) + p.offset
    elseif t <= 0
        return merger_phase(t, p.alpha, p.w)
    end
    return p.ring * t + p.d1 * log((1 + p.d3 * exp(-p.d2 * t)) / (1 + p.d3))
end

# Refine the bracket with Newton's method so the root has the implicit derivative with respect to
# the physical parameters even though the bisection decisions are discrete.
function time_at_frequency(target, p)
    require(
        (0 < target) & (target <= p.w[1]),
        "frequency must be positive and at or below the peak frequency",
    )
    lo, hi = -1.0e9, 0.0
    for _ in 1:46
        mid = (lo + hi) / 2
        if phenomt_frequency(mid, p) < target
            lo = mid
        else
            hi = mid
        end
    end
    t = (lo + hi) / 2
    if t < p.cut
        slope = inspiral_slope(phenomt_theta(t, p.eta), p.eta, p.pn, p.c)
    else
        x = asinh(p.alpha * t)
        w = p.w
        slope = p.alpha / cosh(x) * evalpoly(x, (w[2], 2w[3], 3w[4], 4w[5]))
    end
    return t + (target - phenomt_frequency(t, p)) / slope
end

function merger_coefficients(cut, cp, omega, domega, omega_cp, peak, ring, alpha, d2, d3)
    x = asinh(alpha * cut)
    y = asinh(alpha * cp)
    slope = (ring - peak) * d2 / ((1 + d3) * alpha)
    mat = @SMatrix [x^2 x^3 x^4; y^2 y^3 y^4; 2x 3x^2 4x^3]
    b = SVector(
        omega - peak - slope * x,
        omega_cp - peak - slope * y,
        domega * cosh(x) / alpha - slope,
    )
    return (peak, slope, (lu(mat) \ b)...)
end
