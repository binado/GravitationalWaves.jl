using TestItems

# Evaluated afresh in each test item, including mutable fixtures and dummy types.
@testsnippet Common begin
    using Test
    using PhenomWaveforms
end

# The inputs of the post-Newtonian phases, to test them against dE/dt = -F.
# Mass and spin variables of the post-Newtonian series, for unit total mass.
@testsnippet Setup_pn_variables begin
    function pn_source(ν, χ1 = 0.0, χ2 = 0.0)
        δ = sqrt(1 - 4ν)
        return PhenomWaveforms.pn_variables((1 + δ) / 2, (1 - δ) / 2, χ1, χ2)
    end
end

@testsnippet Setup_flux_balance begin
    using Base.MathConstants: eulergamma as γ

    # Energy and flux to 4.5PN order, Eqs. (3) and (4) of arXiv:2304.11185, relative to the leading order.
    energy_terms(x, ν) = (
        1,
        -3 / 4 - ν / 12,
        -27 / 8 + 19 / 8 * ν - ν^2 / 24,
        -675 / 64 + (34445 / 576 - 205 / 96 * π^2) * ν - 155 / 96 * ν^2 - 35 / 5184 * ν^3,
        -3969 / 128 +
            (-123671 / 5760 + 9037 / 1536 * π^2 + 896 / 15 * γ + 448 / 15 * log(16x)) * ν +
            (-498449 / 3456 + 3157 / 576 * π^2) * ν^2 +
            301 / 1728 * ν^3 +
            77 / 31104 * ν^4,
    )
    # -2/(Mν) dE/dx, whose last term includes the derivative of the logarithm.
    function energy_slope(x, ν)
        e = energy_terms(x, ν)
        return sum(k * e[k] * x^(k - 1) for k in eachindex(e)) + 448 / 15 * ν * x^4
    end
    flux(x, ν) = evalpoly(
        sqrt(x),
        (
            1,
            0,
            -1247 / 336 - 35 / 12 * ν,
            4π,
            -44711 / 9072 + 9271 / 504 * ν + 65 / 18 * ν^2,
            (-8191 / 672 - 583 / 24 * ν) * π,
            6643739519 / 69854400 +
                16 / 3 * π^2 -
                1712 / 105 * γ -
                856 / 105 * log(16x) +
                (-134543 / 7776 + 41 / 48 * π^2) * ν -
                94403 / 3024 * ν^2 -
                775 / 324 * ν^3,
            (-16285 / 504 + 214745 / 1728 * ν + 193385 / 3024 * ν^2) * π,
            -323105549467 / 3178375200 +
                232597 / 4410 * γ -
                1369 / 126 * π^2 +
                39931 / 294 * log(2) -
                47385 / 1568 * log(3) +
                232597 / 8820 * log(x) +
                (
                    -1452202403629 / 1466942400 +
                        41478 / 245 * γ -
                        267127 / 4608 * π^2 +
                        479062 / 2205 * log(2) +
                        47385 / 392 * log(3) +
                        20739 / 245 * log(x)
                ) *
                    ν +
                (1607125 / 6804 - 3157 / 384 * π^2) * ν^2 +
                6875 / 504 * ν^3 +
                5 / 6 * ν^4,
            (
                265978667519 / 745113600 -
                    6848 / 105 * γ -
                    3424 / 105 * log(16x) +
                    (2062241 / 22176 + 41 / 12 * π^2) * ν -
                    133112905 / 290304 * ν^2 -
                    3719141 / 38016 * ν^3
            ) *
                π,
        ),
    )
end
