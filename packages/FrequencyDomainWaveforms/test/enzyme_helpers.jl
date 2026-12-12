# Exercise the same real objective on native and compiled reverse mode.
const ENZYME_GRID = 0.0:2.0:2048.0

function enzyme_cases(g)
    if g isa IMRPhenomXAS_NRTidalv3
        return (
            [1.5, 1.3, 0.03, 0.02, 400.0, 0.4, 1.3, 300.0, 500.0],
            [1.4, 1.4, 0.0, 0.0, 500.0, 0.6, 1.1, 0.0, 0.0],
        )
    end
    return ([35.0, 26.0, 0.3, 0.2, 400.0, 0.4, 1.3], [30.0, 30.0, 0.0, 0.0, 500.0, 0.6, 1.1])
end

function enzyme_parameters(x, g)
    p = (; mass_1 = x[1], mass_2 = x[2], a_1 = x[3], a_2 = x[4], luminosity_distance = x[5], theta_jn = x[6], phase = x[7])
    return g isa IMRPhenomXAS_NRTidalv3 ? merge(p, (; lambda_1 = x[8], lambda_2 = x[9])) : p
end

function enzyme_outputs(x, g)
    p = enzyme_parameters(x, g)
    a, phi = amplitude_phase_fd(ENZYME_GRID, p, g)
    return g(ENZYME_GRID, p), a, phi
end

function enzyme_inplace(x, g)
    tides = g isa IMRPhenomXAS_NRTidalv3 ? Tides(x[8], x[9]) : NoTides()
    p = CBCParameters(x[1], x[2], x[5], x[6], x[7], AlignedSpins(x[3], x[4]), tides)
    n = length(ENZYME_GRID)
    h = zeros(typeof(complex(x[1])), n, 2)
    a = zeros(eltype(x), n)
    phi = similar(a)
    hphc_fd!(h, ENZYME_GRID, p, g)
    amplitude_phase_fd!(a, phi, ENZYME_GRID, p, g)
    return h, a, phi
end

function enzyme_loss(x, g, outputs)
    h, a, phi = outputs(x, g)
    return 1.0e22 * (real(sum(h)) + sum(a)) + 1.0e-3 * sum(phi)
end

function reverse_gradient(x, g, outputs)
    return Enzyme.gradient(Enzyme.Reverse, enzyme_loss, x, Enzyme.Const(g), Enzyme.Const(outputs))[1]
end
