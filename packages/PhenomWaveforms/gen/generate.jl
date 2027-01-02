# Derive the coefficients of TaylorT3 and TaylorF2 from the energy, the flux and the amplitude of the (2,2)
# mode, and write them to src/pn_coefficients.jl. Run `just generate-pn`; with `--check`, compare the
# values of the existing file instead.
#
# With dE/dt = -F, every order reduces to q c + dc/dl = R for a polynomial c in a logarithm l, and is
# solved by `solve_order`. The orders with q = 0 have a free constant, which is a reference phase or the
# coalescence time.
include("series.jl")
include("physics.jl")
include("published.jl")

const OUTPUT = joinpath((@__DIR__), "..", "src", "pn_coefficients.jl")

# dx/dt = 64ν/5 x⁵ H(√x) / M, with H = F / E'. The logarithm of E is that of √x, hence the 1/2.
function chirp_rate()
    slope = [
        expand((1 + rational(k, 2)) * ENERGY[k + 1] + derivative(ENERGY[k + 1]) / 2)
        for k in ORDERS
    ]
    return product(FLUX, power(slope, -1))
end

# X = 4x/θ² in θ = τ^(-1/8), from X + θX'/2 = X⁵ H(√x).
function solve_x(H)
    X = series(Dict())
    for k in 1:ORDER
        # The unknown X[k + 1] is still zero here, and enters the right side as 5 X[k + 1].
        rate = compose(H, rational(1, 2), -ln2, power(X, rational(1, 2)))
        known = product(power(X, 5), rate)[k + 1]
        X[k + 1] = solve_order(k - 8, 2 * known)
    end
    return X
end

# The bracket B of Ψ = 3/(128ν) v⁻⁵ B, from d²Ψ/dΩ² = 2 dt/dΩ with Ω = v³ / M. `inverse` is 1/H.
function solve_spa(inverse)
    B = [solve_order(k - 5, solve_order(k - 8, 40 * inverse[k + 1])) for k in ORDERS]
    # A term v⁸ of B alone is a time shift.
    B[9] = expand(B[9] - constant(B[9]))
    return B
end

# The amplitude of the SPA, which is proportional to |H₂₂| x / sqrt(dx/dt), relative to its leading order.
# The imaginary part of H₂₂ starts at 2.5PN, so it changes the modulus only from 5PN on.
solve_spa_amplitude(H) = product(H22_REAL, power(H, -rational(1, 2)))

# The orders up to `order`, with spin terms up to `spin_order`.
function complete(s, order = ORDER, spin_order = SPIN_ORDER)
    return Num[
        k > order ? Num(0) : k <= spin_order ? s[k + 1] : nonspinning(s[k + 1])
        for k in ORDERS
    ]
end
complete_amplitude(s) = complete(s, AMPLITUDE_ORDER, AMPLITUDE_SPIN_ORDER)

function check_equal(name, derived, published; orders = ORDERS, free = ())
    for k in orders
        difference = expand(derived[k + 1] - published[k + 1])
        k in free && (difference = derivative(difference))
        iszero(difference) ||
            error("$name differs from the published one at order $k: $difference")
    end
    return nothing
end

# The terms of c up to second order in the spins.
function quadratic_in_spins(c)
    return expand(sum(
        power_coefficient(power_coefficient(c, S, i), Σ, j) * S^i * Σ^j
        for i in 0:2
        for j in 0:(2 - i)
    ))
end

# A particle around a black hole of spin S: ν = 0, χ₁ = S and no second mass.
test_body(c) = expand(substitute(c, Dict(ν => 0, δ => 1, Σ => -S)))

# The energy per mass of a circular equatorial orbit in Kerr spacetime, relative to -v²/2, where
# v³ = MΩ. With u² = M/r and w = 1 + S u³, v³ = u³/w and the energy is
# 1 + (1 - 2u² + S u³) / sqrt(1 - 3u² + 2S u³).
function kerr_energy()
    # u/v = w^(1/3), solved order by order.
    ratio = series(Dict())
    for _ in ORDERS
        cube = product(power(ratio, 3), series(Dict(3 => S); leading = 0))
        ratio = power(series(Dict()) .+ cube, rational(1, 3))
    end
    # Dividing by -v²/2 takes two orders, so keep the products with v² exact: E - 1 = f² / (...).
    u2, u3 = power(ratio, 2), power(ratio, 3)
    shift(s, n) = Num[k < n ? 0 : s[k - n + 1] for k in ORDERS]
    # With a = -2u² + S u³ and b = -3u² + 2S u³, (1 + a)(1 + b)^(-1/2) - 1, divided by v².
    a = -2 .* u2 .+ S .* shift(u3, 1)
    b = -3 .* u2 .+ 2 .* S .* shift(u3, 1)
    total = a
    power_b = series(Dict()) # bⁿ⁻¹, with its v² powers kept in `shift`
    binomial = rational(1)
    for n in 1:5
        binomial *= (rational(-1, 2) - (n - 1)) / rational(n)
        term = product(power_b, b)
        total = total .+
            binomial .* (shift(term, 2 * (n - 1)) .+ shift(product(term, a), 2n))
        power_b = term
    end
    return expand.(-2 .* total)
end

function derive()
    # Spins: the test-body limit, which has all powers of the spin of the large body.
    spins = 0:SPIN_ORDER
    check_equal("Kerr flux", test_body.(FLUX), PUBLISHED_KERR_FLUX; orders = spins)
    check_equal("Kerr energy", test_body.(ENERGY), kerr_energy(); orders = spins)
    H = chirp_rate()
    X = solve_x(H)
    G = power(X, rational(3, 2))
    inverse = power(H, -1)
    B = solve_spa(inverse)
    check_equal("x(τ)", nonspinning.(X), PUBLISHED_X)
    check_equal("Ψ_SPA", nonspinning.(B), PUBLISHED_SPA)
    # Orbital phase ψ(x) = -x^(-5/2)/(32ν) × bracket, from dψ/dt = x^(3/2)/M. Its terms of order 5 and 8
    # without a logarithm are a phase and, for the paper's spin terms, already included.
    psi_x = [solve_order(k - 5, -5 * inverse[k + 1]) for k in ORDERS]
    check_equal("ψ(x)", nonspinning.(psi_x), PUBLISHED_PSI; free = (5,))
    check_equal(
        "ψ(x) with spins",
        [quadratic_in_spins(c) - nonspinning(c) for c in psi_x],
        PUBLISHED_PSI_SPIN;
        orders = spins,
        free = (5,),
    )
    # The time-domain phase is integrated from G in src/taylort3/model.jl. Here the published one,
    # as a series in θ, confirms G. Its constant at order 5 is the reference phase.
    X0 = nonspinning.(X)
    sqrtx = power(X0, rational(1, 2))
    published = -product(
        power(X0, rational(-5, 2)),
        compose(PUBLISHED_PSI, rational(1, 2), -ln2, sqrtx),
    )
    psi = [5 * solve_order(k - 5, nonspinning(G[k + 1])) for k in ORDERS]
    check_equal("ψ(τ)", psi, published; free = (5,))
    return (;
        G = complete(G),
        B = complete(B),
        H22 = complete_amplitude.((H22_REAL, H22_IMAGINARY)),
        C = complete_amplitude(solve_spa_amplitude(H)),
    )
end

const CONSTANTS = Dict(
    π̂ => big(π),
    γ => big(Base.MathConstants.eulergamma),
    ln2 => log(big(2)),
    ln3 => log(big(3)),
)

# A polynomial in ν, δ, S and Σ whose coefficients are each rounded once to Float64, grouped by the
# powers of the spins.
function numeric(c)
    total = Num(0)
    for i in 0:Symbolics.degree(c, S), j in 0:Symbolics.degree(c, Σ)
        spins = power_coefficient(power_coefficient(c, S, i), Σ, j)
        even = numeric_mass_ratio(power_coefficient(spins, δ, 0))
        odd = numeric_mass_ratio(power_coefficient(spins, δ, 1))
        total += (even + odd * δ) * (S^i * Σ^j)
    end
    return total
end
function numeric_mass_ratio(c)
    return sum(rounded(power_coefficient(c, ν, j)) * ν^j for j in 0:Symbolics.degree(c, ν))
end
rounded(c) = Float64(Symbolics.value(substitute(c, CONSTANTS)))

# The expression inside the function that Symbolics builds, with operators by name.
function body(c)
    built = Base.remove_linenums!(Symbolics.build_function(numeric(c), ν, δ, S, Σ))
    return plain(built.args[2])
end
plain(x) = x
plain(f::Function) = nameof(f)
function plain(e::Expr)
    e.head == :block && return plain(only(filter(!Base.Fix2(isa, LineNumberNode), e.args)))
    e.head == :macrocall && return plain(last(e.args))
    # Base.literal_pow(^, x, Val(n)) is what Julia makes of x^n.
    if e.head == :call && first(e.args) === Base.literal_pow
        return Expr(:call, :^, plain(e.args[3]), last(e.args).args[end])
    end
    return Expr(e.head, plain.(e.args)...)
end

# The functions of one series: `name_terms`, `name_log_terms` and `name_log2_term` without spins, and
# `name_spin_terms` and `name_spin_log_terms` for what the spins add. Logarithms that do not appear in an
# amplitude are left out.
function amplitude_definitions(name, description, s)
    plain = log_coefficients.(nonspinning.(s))
    spin = first.(log_coefficients.(expand.(s .- nonspinning.(s))))
    all(iszero(c[3]) for c in plain) || error("unexpected log² term")
    all(iszero ∘ derivative, s .- nonspinning.(s)) ||
        error("unexpected logarithm with spins")
    logs = getindex.(plain, 2)
    return string(
        "# ",
        description,
        "\n",
        definition("$(name)_terms(ν)", first.(plain)),
        all(iszero, logs) ? "" : definition("$(name)_log_terms(ν)", logs),
        definition("$(name)_spin_terms(ν, δ, S, Σ)", spin),
    )
end

function definitions(name, description, s)
    plain = log_coefficients.(nonspinning.(s))
    spin = log_coefficients.(expand.(s .- nonspinning.(s)))
    all(iszero(c[3]) for c in spin) || error("unexpected log² term with spins")
    all(iszero(plain[k + 1][3]) for k in ORDERS if k != 8) || error("unexpected log² term")
    spins = "(ν, δ, S, Σ)"
    return string(
        "# ",
        description,
        "\n",
        definition("$(name)_terms(ν)", first.(plain)),
        definition("$(name)_log_terms(ν)", getindex.(plain, 2)),
        "$(name)_log2_term(ν) = $(body(plain[9][3]))\n",
        definition("$(name)_spin_terms$spins", first.(spin)),
        definition("$(name)_spin_log_terms$spins", getindex.(spin, 2)),
    )
end

function definition(signature, coefficients)
    lines = ["    $(body(c))," for c in coefficients]
    return string(signature, " = promote(\n", join(lines, "\n"), "\n)\n")
end

const HEADER = """
# Generated by gen/generate.jl from the energy, flux and amplitude in gen/physics.jl. Do not edit: run
# `just generate-pn`.
#
# Coefficients of uᵏ, uᵏ log u and u⁸ log²u, k = 0…9, in series relative to the leading order. The spins
# are S = X₁²χ₁ + X₂²χ₂ and Σ = X₂χ₂ - X₁χ₁ with Xᵢ = mᵢ / M, and δ = X₁ - X₂.

"""

function generate()
    (; G, B, H22, C) = derive()
    return string(
        HEADER,
        definitions("taylort3_frequency", "Frequency of TaylorT3, with u = θ.", G),
        "\n",
        definitions(
            "taylorf2_phase",
            "Phase of TaylorF2 relative to 3/(128ν) v⁻⁵, with u = v.",
            B,
        ),
        "\n",
        amplitude_definitions(
            "h22_real",
            "Real part of H₂₂, the amplitude of the (2,2) mode relative to its leading order, with u = v.",
            first(H22),
        ),
        "\n",
        amplitude_definitions("h22_imaginary", "Imaginary part of H₂₂.", last(H22)),
        "\n",
        amplitude_definitions(
            "taylorf2_amplitude",
            "Amplitude of TaylorF2 relative to its leading order, with u = v.",
            C,
        ),
    )
end

evaluate(m, name, arguments) = Float64[getglobal(m, name)(arguments...)...]

# Compare values, because another version of Symbolics may order the terms differently.
function values_of(code)
    m = Module()
    Base.include_string(m, code)
    values = Vector{Float64}[]
    for model in ("taylort3_frequency", "taylorf2_phase"), ν in (0.03, 0.11, 0.17, 0.25)
        spins = (ν, sqrt(1 - 4ν), 0.37, -0.21)
        for (suffix, arguments) in (
                ("terms", ν),
                ("log_terms", ν),
                ("log2_term", ν),
                ("spin_terms", spins),
                ("spin_log_terms", spins),
            )
            push!(
                values,
                Base.invokelatest(evaluate, m, Symbol(model, "_", suffix), arguments),
            )
        end
        for (name, arguments) in (
                (:h22_real_terms, ν),
                (:h22_real_log_terms, ν),
                (:h22_real_spin_terms, spins),
                (:h22_imaginary_terms, ν),
                (:h22_imaginary_spin_terms, spins),
                (:taylorf2_amplitude_terms, ν),
                (:taylorf2_amplitude_log_terms, ν),
                (:taylorf2_amplitude_spin_terms, spins),
            )
            push!(values, Base.invokelatest(evaluate, m, name, arguments))
        end
    end
    return values
end

function main(args)
    code = generate()
    if args == ["--check"]
        all(isapprox.(values_of(code), values_of(read(OUTPUT, String)); rtol = 1.0e-12)) ||
            error("src/pn_coefficients.jl is out of date: run `just generate-pn`")
        println("src/pn_coefficients.jl is up to date")
    else
        isempty(args) || error("unknown arguments: $args")
        write(OUTPUT, code)
        println("wrote ", normpath(OUTPUT))
    end
    return nothing
end

main(ARGS)
