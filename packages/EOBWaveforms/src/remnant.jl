# SPDX-License-Identifier: GPL-3.0-or-later
# Derived from pySEOBNR 0.3.7 (nr_utils.py, from LALInference); see ../NOTICE.md.

# Kerr ISCO radius. The closed form loses all digits of its derivative near zero spin, where the
# Taylor series is exact to rounding.
function isco_radius(a)
    abs(a) < 1.0e-4 && return 6 - 4 * sqrt(2 / 3) * a - 7 / 18 * a^2
    z1 = 1 + cbrt(1 - a^2) * (cbrt(1 + a) + cbrt(1 - a))
    z2 = sqrt(3 * a^2 + z1^2)
    return 3 + z2 - sign(a) * sqrt((3 - z1) * (3 + z1 + 2 * z2))
end

# Coefficients kᵢⱼ of νⁱ aʲ in the "M3J4" fit of Hofmann, Barausse and Rezzolla (2016).
const HBR_K = @SMatrix [
    -5.97723 3.39221 4.48865 -5.77101 -13.0459
    35.1278 -72.9336 -86.0036 93.7371 200.975
    -146.822 387.184 447.009 -467.383 -884.339
    223.911 -648.502 -697.177 753.738 1166.89
]

function final_spin(H::AlignedHamiltonian)
    nu = H.nu
    atot = H.X_1^2 * H.chi_1 + H.X_2^2 * H.chi_2
    aeff = atot + 0.474046 * nu * (H.chi_1 + H.chi_2)
    r = isco_radius(aeff)
    e = sqrt(1 - 2 / (3 * r))
    l = 2 / (3 * sqrt(3)) * (1 + 2 * sqrt(3 * r - 2))
    k = dot(SVector(1, nu, nu^2, nu^3), HBR_K * SVector(1, aeff, aeff^2, aeff^3, aeff^4))
    return atot + nu * abs(l - 2 * atot * (e - 1) + nu * k)
end

# Final mass over total mass, from the "v2" fit of Jiménez-Forteza et al. (2016).
function final_mass(H::AlignedHamiltonian)
    (; X_1, X_2, chi_1, chi_2, nu) = H
    S = (chi_1 * X_1^2 + chi_2 * X_2^2) / (X_1^2 + X_2^2)
    dchi, delta = chi_1 - chi_2, X_1 - X_2
    nonspinning = evalpoly(
        nu,
        (0, 1 - 2 * sqrt(2) / 3, 0.5609904135313374, -0.84667563764404, 3.145145224278187),
    )
    numerator = 1 +
        0.346 *
            -0.2091189048177395 *
            S *
            mass_ratio_factor(nu, 1.8083565298668276, 15.738082204419655) +
        0.211 * -0.19709136361080587 * S^2 * mass_ratio_factor(nu, 4.271313308472851, 0.0) +
        0.128 *
            -0.1588185739358418 *
            S^3 *
            mass_ratio_factor(nu, 31.08987570280556, -243.6299258830685)
    denominator = 1 +
        -0.212 *
            2.9852925538232014 *
            S *
            mass_ratio_factor(nu, 1.5673498395263061, -0.5808669012986468)
    unequal = -0.09803730445895877 * delta * nu^2 * (1 - 3.2283713377939134 * nu) * dchi -
        0.01978238971523653 * S * delta * nu * (1 - 4.91667749015812 * nu) * dchi +
        0.01118530335431078 * nu^3 * dchi^2
    return 1 - (nonspinning * numerator / denominator + unequal)
end

mass_ratio_factor(nu, f0, f1) = f0 + f1 * nu + (16 - 16 * f0 - 4 * f1) * nu^2
