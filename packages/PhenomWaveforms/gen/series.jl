# Series in a small variable, truncated after order 9 (4.5PN). `s[k + 1]` is the coefficient of order
# `k`: a polynomial in the symbols below, and in `l`, the logarithm of the small variable.
using Symbolics: @variables, Num, Symbolics, substitute

@variables ν π̂ γ ln2 ln3 l
const ORDER = 9
const ORDERS = 0:ORDER

rational(a, b = 1) = big(a) // big(b)
expand(c) = Symbolics.expand(Num(c))
derivative(c) = expand(Symbolics.derivative(c, l))
constant(c) = expand(substitute(c, Dict(l => 0)))

# The series 1 + Σ terms[k] xᵏ.
series(terms) = Num[k == 0 ? 1 : get(terms, k, 0) for k in ORDERS]

function product(a, b)
    return Num[expand(sum(a[j + 1] * b[k - j + 1] for j in 0:k)) for k in ORDERS]
end

# s^p for a series that starts with 1.
function power(s, p)
    small = [Num(0); s[2:end]]
    term = series(Dict())
    total = term
    binomial = rational(1)
    for n in 1:ORDER
        term = product(term, small)
        binomial *= (p - (n - 1)) / rational(n)
        total = expand.(total .+ binomial .* term)
    end
    return total
end

# log(s) for a series that starts with 1.
function logarithm(s)
    small = [Num(0); s[2:end]]
    term = series(Dict())
    total = zeros(Num, length(s))
    for n in 1:ORDER
        term = product(term, small)
        total = expand.(total .- rational((-1)^n, n) .* term)
    end
    return total
end

# Insert y = scale ⋅ x ⋅ s(x) in the series `outer` in y. Its coefficients may be linear in the
# logarithm of y, which is `logscale + l + log(s)`.
function compose(outer, scale, logscale, s)
    logy = logarithm(s)
    logy[1] = logscale + l
    total = zeros(Num, length(s))
    factor = series(Dict()) # s^k
    for k in ORDERS
        slope = derivative(outer[k + 1])
        iszero(derivative(slope)) || error("expected a coefficient linear in the logarithm")
        term = expand.(slope .* logy)
        term[1] = expand(term[1] + constant(outer[k + 1]))
        term = product(factor, term)
        for j in k:ORDER
            total[j + 1] = expand(total[j + 1] + scale^k * term[j - k + 1])
        end
        factor = product(factor, s)
    end
    return total
end

# The polynomial c in l with q c + dc/dl = R. At q = 0 the constant is free, and zero here.
function solve_order(q, R)
    if iszero(q)
        a, b = constant(R), constant(derivative(R))
        iszero(derivative(derivative(R))) || error("expected a linear polynomial in l")
        return expand(a * l + b * l^2 / 2)
    end
    c = Num(0)
    term = expand(R / rational(q))
    while !iszero(term)
        c = expand(c + term)
        term = expand(-derivative(term) / rational(q))
    end
    return c
end

# Coefficients of l⁰, l¹ and l².
function log_coefficients(c)
    return (
        constant(c),
        constant(derivative(c)),
        expand(constant(derivative(derivative(c))) / 2),
    )
end
