const AMPLITUDE_CUT = -150.0

function pn_real(x, p)
    return 1 + p.c1 * x + p.c15 * x * sqrt(x) + p.c2 * x^2 + p.c25 * x^2 * sqrt(x) +
        (p.c3 - 428 / 105 * log(16x)) * x^3 + p.c35 * x^3 * sqrt(x)
end

function inspiral_amplitude(x, p, c, fac)
    re = pn_real(x, p) + x^4 * evalpoly(sqrt(x), Tuple(c))
    im = x^2 * sqrt(x) * (p.c25i + p.c3i * sqrt(x) + p.c35i * x)
    return fac * x * sqrt(re^2 + im^2)
end

orbital_x(t, ph) = (frequency(t, ph) / 2)^(2 / 3)
merger_basis(t, alpha) = SVector(1, sech(alpha * t), sech(2alpha * t)^(1 / 7), t^2)

function amplitude_model(args, chi1, chi2, qnm, ph)
    eta, S, dchi, delta = args
    (; alpha, alpha2) = qnm
    pn = amplitude_pn(eta, delta, chi1, chi2)
    fac = 2eta * sqrt(16pi / 5)
    values = SVector(amplitude_cp1(args...), amplitude_cp2(args...), amplitude_cp3(args...))
    x = orbital_x.(SVector(-2000.0, -250.0, AMPLITUDE_CUT), Ref(ph))
    mat = hcat(x .^ 4, x .^ 4 .* sqrt.(x), x .^ 5)
    c = lu(mat) \ (values ./ (fac .* x) .- pn_real.(x, Ref(pn)))

    # The inspiral calibration uses the real PN amplitude. Match its complex
    # magnitude and slope at -150 M, then the value at -25 M and the peak.
    t = AMPLITUDE_CUT
    h = 1.0e-3
    left = inspiral_amplitude(orbital_x(t - h, ph), pn, c, fac)
    right = inspiral_amplitude(orbital_x(t + h, ph), pn, c, fac)
    row = merger_basis(t, alpha)
    derivative = SVector(0, -alpha * row[2] * tanh(alpha * t), -2alpha / 7 * row[3] * tanh(2alpha * t), 2t)
    a = hcat(row, merger_basis(-25.0, alpha), merger_basis(0.0, alpha), derivative)
    peak = peak_amplitude(args...)
    b = SVector(inspiral_amplitude(x[3], pn, c, fac), merger_amplitude_cp(args...), peak, (right - left) / (2h))
    merger = lu(transpose(a)) \ b

    c3 = amplitude_c3(eta, S)
    c2 = (alpha2 - alpha) / 2
    limit = -alpha / (2tanh(c3))
    if abs(c2) > abs(limit)
        c2 = limit
    end
    c1 = peak * alpha * cosh(c3)^2 / c2
    c4 = peak - c1 * tanh(c3)
    return (; pn, c, fac, merger, alpha, c1, c2, c3, c4)
end

function amplitude(t, a, ph)
    if t < AMPLITUDE_CUT
        return inspiral_amplitude(orbital_x(t, ph), a.pn, a.c, a.fac)
    elseif t <= 0
        return abs(dot(a.merger, merger_basis(t, a.alpha)))
    end
    return abs(exp(-a.alpha * t) * (a.c1 * tanh(a.c2 * t + a.c3) + a.c4))
end
