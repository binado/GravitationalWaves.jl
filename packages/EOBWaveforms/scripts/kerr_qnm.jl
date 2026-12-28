# SPDX-License-Identifier: GPL-3.0-or-later
# Least damped quasinormal modes of a Kerr black hole, from the coupled continued fractions
# of Leaver (1985). The radial one uses the coefficients of Cook and Zalutskiy (2014), as in the Python
# package qnm. From the repository root, this writes `src/qnm_data.jl`:
#
#     julia --project=packages/EOBWaveforms packages/EOBWaveforms/scripts/kerr_qnm.jl

using FastChebInterp: chebpoints
using NonlinearSolve: NewtonRaphson, NonlinearProblem, solve
using SciMLBase: successful_retcode
using StaticArrays: SVector

const SPIN_WEIGHT = -2

# β₀ - α₀ γ₁ / (β₁ - α₁ γ₂ / (β₂ - ...)) down to `depth`, where the arguments are the coefficients of
# polynomials in the index. It vanishes for the minimal solution of the three-term recurrence. The
# fraction is inverted `inversions` times, which has the same roots and singles out higher ones.
function continued_fraction(alpha, beta, gamma, depth, inversions = 0)
    tail = -one(first(beta))
    for n in depth:-1:(inversions + 1)
        tail = evalpoly(n, gamma) / (evalpoly(n, beta) - evalpoly(n, alpha) * tail)
    end
    head = first(beta)
    for n in 1:inversions
        head = evalpoly(n, beta) - evalpoly(n - 1, alpha) * evalpoly(n, gamma) / head
    end
    return head - evalpoly(inversions, alpha) * tail
end

function angular_equation(omega, A, a, l, m)
    s, c = SPIN_WEIGHT, a * omega
    k1, k2 = abs(m - s) / 2, abs(m + s) / 2
    k = k1 + k2
    return continued_fraction(
        (-2 * (2 * k1 + 1), -4 * (k1 + 1), -2),
        (
            k * (k + 1) - 2 * c * (2 * k1 + s + 1) - c^2 - s * (s + 1) - A,
            2 * k + 1 - 4 * c,
            1,
        ),
        (2 * c * (k + s), 2 * c),
        80,
        l - max(abs(m), abs(s)),
    )
end

function radial_equation(omega, A, a, m, depth)
    s, root = SPIN_WEIGHT, sqrt(1 - a^2)
    zeta = im * omega
    xi = -s - im * (2 * omega * (1 + root) - m * a) / (2 * root)
    eta = -im * (2 * omega * (1 - root) - m * a) / (2 * root)
    p = root * zeta
    alpha = 1 + 2 * s + xi + eta - 2 * zeta
    gamma = 1 + s + 2 * eta
    delta = 1 + s + 2 * xi
    sigma = A +
        (a^2 - 8) * omega^2 +
        p * (2 * alpha + gamma - delta) +
        (1 + s - (gamma + delta) / 2) * (s + (gamma + delta) / 2)
    return continued_fraction(
        (delta, delta + 1, 1),
        (alpha * (4 * p - delta) - sigma, 4 * p - 2 * alpha + gamma - delta, -2),
        (alpha * (alpha - gamma + 1) - 2 * alpha + gamma, 2 * alpha - gamma - 1, 1),
        depth,
    )
end

# `u` holds the real and imaginary parts of the frequency times the mass and of the separation constant.
function mode_equations(u, (; a, l, m, depth))
    omega, A = complex(u[1], u[2]), complex(u[3], u[4])
    radial, angular = radial_equation(omega, A, a, m, depth),
        angular_equation(omega, A, a, l, m)
    return SVector(real(radial), imag(radial), real(angular), imag(angular))
end

function solve_mode(guess, a, l, m, depth)
    solution = solve(
        NonlinearProblem{false}(mode_equations, guess, (; a, l, m, depth)),
        NewtonRaphson();
        abstol = 1.0e-12,
        reltol = 1.0e-12,
    )
    successful_retcode(solution) ||
        error("no quasinormal mode at a = $a: $(solution.retcode)")
    return solution.u
end

"""
    kerr_qnm(a; l = 2, m = 2, guess = 0.37 - 0.09im, depth = 2_000)

Frequency times mass of the (l, m, 0) mode at spin `a`, followed from `guess` at zero spin in steps of
`(1 - a)^(1/4)`. Negative spins give the retrograde branch.
"""
function kerr_qnm(a; l = 2, m = 2, guess = 0.37 - 0.09im, depth = 2_000)
    separation = l * (l + 1) - SPIN_WEIGHT * (SPIN_WEIGHT + 1)
    u = SVector(real(guess), imag(guess), separation, 0.0)
    previous = u = solve_mode(u, 0.0, l, m, depth)
    # Starting from the extrapolated last two solutions keeps to the same overtone at high spins.
    for x in range(1, (1 - a)^(1 / 4); length = 60)[2:end]
        previous, u = u, solve_mode(2 * u - previous, 1 - x^4, l, m, depth)
    end
    return complex(u[1], u[2])
end

# Frequencies of the (ℓ, m, 0) modes at zero spin, to start from.
const STATIC_FREQUENCIES = (
    (2, 1) => 0.37 - 0.09im,
    (2, 2) => 0.37 - 0.09im,
    (3, 2) => 0.6 - 0.09im,
    (3, 3) => 0.6 - 0.09im,
    (4, 3) => 0.81 - 0.09im,
    (4, 4) => 0.81 - 0.09im,
    (5, 5) => 1.01 - 0.09im,
)

function write_table(path; spins = (-0.99, 0.9999), degree = 48)
    limits = reverse((1 .- spins).^(1 / 4))
    nodes = 1 .- chebpoints(degree, limits...).^4
    open(path, "w") do io
        println(
            io,
            "# Written by scripts/kerr_qnm.jl. Frequency times mass of the (l,m,0) modes at the Chebyshev",
        )
        println(io, "# points of (1 - a)^(1/4) for spins a between these limits.")
        println(io, "const QNM_SPINS = ", spins)
        for ((l, m), guess) in STATIC_FREQUENCIES
            println(io, "const QNM_$l$(m)0_FREQUENCIES = [")
            for a in nodes
                w = kerr_qnm(a; l, m, guess)
                println(io, "    complex(", real(w), ", ", imag(w), "),")
            end
            println(io, "]")
        end
    end
    return
end

if abspath(PROGRAM_FILE) == @__FILE__
    write_table(joinpath((@__DIR__), "..", "src", "qnm_data.jl"))
end
