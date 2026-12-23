# Exercise the same real objective on native and compiled reverse mode.
const ENZYME_GRID = 0.0:2.0:2048.0

function enzyme_cases(g)
    if g isa IMRPhenomXAS_NRTidalv3
        return (
            [1.5, 1.3, 0.03, 0.02, 400.0, 0.4, 1.3, 300.0, 500.0],
            [1.4, 1.4, 0.0, 0.0, 500.0, 0.6, 1.1, 0.0, 0.0],
            [1.6, 1.2, -0.2, 0.05, 300.0, 1.0, 0.5, 0.5, 80.0],
        )
    end
    return (
        [35.0, 26.0, 0.3, 0.2, 400.0, 0.4, 1.3],
        [30.0, 30.0, 0.0, 0.0, 500.0, 0.6, 1.1],
        [60.0, 12.0, -0.4, 0.1, 800.0, 1.2, 0.2],
    )
end

function enzyme_parameters(x, g)
    p = (;
        mass_1 = x[1],
        mass_2 = x[2],
        chi_1 = x[3],
        chi_2 = x[4],
        luminosity_distance = x[5],
        theta_jn = x[6],
        phase = x[7],
    )
    return g isa IMRPhenomXAS_NRTidalv3 ? merge(p, (; lambda_1 = x[8], lambda_2 = x[9])) : p
end

function enzyme_outputs(x, g)
    p = enzyme_parameters(x, g)
    a, phi = amplitude_phase(ENZYME_GRID, p, g)
    return parent(hphc(ENZYME_GRID, p, g)), a, phi
end

# Prepares once, inside the differentiated function, and evaluates twice.
function enzyme_inplace(x, g)
    tides = g isa IMRPhenomXAS_NRTidalv3 ? Tides(x[8], x[9]) : NoTides()
    source = CBCParameters(x[1], x[2], x[5], x[6], x[7], AlignedSpins(x[3], x[4]), tides)
    p = waveform_parameters(g, source)
    n = length(ENZYME_GRID)
    h = zeros(typeof(complex(x[1])), n, 2)
    a = zeros(eltype(x), n)
    phi = similar(a)
    hphc!(h, ENZYME_GRID, p, g)
    amplitude_phase!(a, phi, ENZYME_GRID, p, g)
    return h, a, phi
end

function enzyme_loss(x, g, outputs)
    h, a, phi = outputs(x, g)
    # The imaginary part of `sum(h)` exposes cross-polarization errors.
    return 1.0e22 * (real(sum(h)) + 0.5 * imag(sum(h)) + sum(a)) + 1.0e-3 * sum(phi)
end

function reverse_gradient(x, g, outputs)
    return Enzyme.gradient(
        Enzyme.Reverse,
        enzyme_loss,
        x,
        Enzyme.Const(g),
        Enzyme.Const(outputs),
    )[1]
end

# Direction with distinct entries, so per-component sign errors cannot cancel.
enzyme_direction(x) = collect(range(0.5, 1.5; length = length(x)))

# Solve A x = b with A given by `rows` (flat, row major) and weight the solution.
function solve_loss(rows, b, ::Val{N}) where {N}
    matrix = ntuple(i -> ntuple(j -> rows[(i - 1) * N + j], Val(N)), Val(N))
    solution = FrequencyDomainWaveforms.xas_solve(matrix, ntuple(i -> b[i], Val(N)))
    return sum(ntuple(i -> i * solution[i], Val(N)))
end

function solve_case(N)
    A = [i == j ? 3.0 + i : 0.3 * sin(i + 2j) for i in 1:N, j in 1:N]
    return vec(permutedims(A)), collect(range(1.0, 2.0; length = N))
end
