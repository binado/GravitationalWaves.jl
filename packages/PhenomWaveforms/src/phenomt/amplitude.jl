const AMPLITUDE_CUT = -150.0

# PN amplitudes are polynomials in v = sqrt(x), with a 3PN logarithm for (2,2).
function pn_real(x, p)
    c3 = p.c3r + p.logterm * log(16x)
    return evalpoly(sqrt(x), (p.c0, p.c05r, p.c1r, p.c15r, p.c2r, p.c25r, c3, p.c35r))
end

function inspiral_amplitude(x, p, c, fac)
    v = sqrt(x)
    re = pn_real(x, p) + x^4 * evalpoly(v, Tuple(c))
    im = x^2 * evalpoly(v, (p.c2i, p.c25i, p.c3i, p.c35i))
    return fac * x * complex(re, im)
end

orbital_x(t, ph) = (phenomt_frequency(t, ph) / 2)^(2 / 3)
merger_basis(t, alpha) = SVector(1, sech(alpha * t), sech(2alpha * t)^(1 / 7), t^2)

function amplitude_model(args, chi1, chi2, qnm, ph)
    eta, S, _, delta = args
    (; alpha, alpha2) = qnm
    pn = amplitude_pn(eta, delta, chi1, chi2)
    fac = 2eta * sqrt(16pi / 5)
    values = SVector(amplitude_cp1(args...), amplitude_cp2(args...), amplitude_cp3(args...))
    return fit_amplitude(
        ph,
        pn,
        fac,
        alpha,
        alpha2,
        values,
        merger_amplitude_cp(args...),
        peak_amplitude(args...),
        amplitude_c3(eta, S),
        0.0,
    )
end

function fit_amplitude(ph, pn, fac, alpha, alpha2, values, amp_cp, peak, c3, shift)
    x = orbital_x.(SVector(-2000.0, -250.0, AMPLITUDE_CUT), Ref(ph))
    mat = hcat(x.^4, x.^4 .* sqrt.(x), x.^5)
    c = lu(mat) \ (values ./ (fac .* x) .- pn_real.(x, Ref(pn)))

    # The inspiral calibration uses the real PN amplitude. Match its complex
    # magnitude and slope at -150 M, then the value at -25 M and the peak.
    t = AMPLITUDE_CUT
    h = 1.0e-3
    left = inspiral_amplitude(orbital_x(t - h, ph), pn, c, fac)
    right = inspiral_amplitude(orbital_x(t + h, ph), pn, c, fac)
    z = inspiral_amplitude(x[3], pn, c, fac)
    orientation = (real(z) < 0 ? -1.0 : 1.0)
    u = t - shift
    row = merger_basis(u, alpha)
    derivative = SVector(
        0,
        -alpha * row[2] * tanh(alpha * u),
        -2alpha / 7 * row[3] * tanh(2alpha * u),
        2u,
    )
    a = hcat(row, merger_basis(-25.0 - shift, alpha), merger_basis(0.0, alpha), derivative)
    b = SVector(
        orientation * abs(z),
        amp_cp,
        peak,
        orientation * (abs(right) - abs(left)) / (2h),
    )
    merger = lu(transpose(a)) \ b

    c2 = (alpha2 - alpha) / 2
    limit = -alpha / (2tanh(c3))
    if abs(c2) > abs(limit)
        c2 = limit
    end
    c1 = peak * alpha * cosh(c3)^2 / c2
    c4 = peak - c1 * tanh(c3)
    return (; shift, pn, c, fac, merger, alpha, c1, c2, c3, c4)
end

# `x` is `orbital_x(t, ph)`, shared by all modes and read only before `AMPLITUDE_CUT`.
function mode_amplitude(t, a, x)
    if t < AMPLITUDE_CUT
        return inspiral_amplitude(x, a.pn, a.c, a.fac)
    end
    u = t - a.shift
    if u <= 0
        return complex(dot(a.merger, merger_basis(u, a.alpha)))
    end
    return complex(exp(-a.alpha * u) * (a.c1 * tanh(a.c2 * u + a.c3) + a.c4))
end
