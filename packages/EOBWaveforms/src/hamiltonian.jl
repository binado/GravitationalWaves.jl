# SPDX-License-Identifier: GPL-3.0-or-later
# Derived from pySEOBNR 0.3.7; see ../NOTICE.md.

"""
    AlignedBinary(m1, m2, chi1, chi2)

Mass fractions, dimensionless spins along the orbital angular momentum and symmetric mass ratio of a
binary. The fits and the multipole coefficients depend on these only.
"""
struct AlignedBinary{T <: Real}
    X_1::T
    X_2::T
    chi_1::T
    chi_2::T
    nu::T
end

function AlignedBinary(m1, m2, chi1, chi2)
    X_1, X_2, chi_1, chi_2 = promote(m1 / (m1 + m2), m2 / (m1 + m2), chi1, chi2)
    return AlignedBinary(X_1, X_2, chi_1, chi_2, X_1 * X_2)
end

"""
    AlignedHamiltonian(binary::AlignedBinary)

Calibrated SEOBNRv5 Hamiltonian of an aligned-spin binary. Calling it with `(r, pr, L)` gives the
energy divided by the reduced mass, in units where the total mass is one. `pr` is the momentum
conjugate to the tortoise coordinate. The orbital phase is cyclic and does not appear.
"""
struct AlignedHamiltonian{T <: Real}
    X_1::T
    X_2::T
    chi_1::T
    chi_2::T
    nu::T
    a6::T
    dSO::T
end

function AlignedHamiltonian(binary::AlignedBinary)
    (; X_1, X_2, chi_1, chi_2, nu) = binary
    ap, am = X_1 * chi_1 + X_2 * chi_2, X_1 * chi_1 - X_2 * chi_2
    return AlignedHamiltonian(X_1, X_2, chi_1, chi_2, nu, a6_NS(nu), dSO(nu, ap, am))
end

map_reals(f, H::AlignedHamiltonian) = AlignedHamiltonian(map_reals(f, field_values(H))...)

# Fits to numerical relativity: the spin-orbit coefficient of the Hamiltonian.
function dSO(nu, ap, am)
    return -7.71251231383957 * am^3 -
        17.2294679794015 * am^2 * ap -
        238.430383378296 * am^2 * nu +
        69.5461667822545 * am^2 -
        10.5225438990315 * am * ap^2 +
        362.767393298729 * am * ap * nu -
        85.8036338010274 * am * ap -
        1254.66845939312 * am * nu^2 +
        472.431937787377 * am * nu -
        39.742317057316 * am -
        7.58458103577458 * ap^3 -
        42.7601129678844 * ap^2 * nu +
        18.1783435552183 * ap^2 -
        201.905934468847 * ap * nu^2 -
        90.5790079104259 * ap * nu +
        49.6299175121658 * ap +
        478.546231305475 * nu^3 +
        679.521769948995 * nu^2 -
        177.334831768076 * nu -
        37.6897780220529
end

# Its nonspinning fifth-order coefficient.
a6_NS(nu) = evalpoly(nu, (41.7877875, -3021.93382, 33414.4394, -169019.14, 329523.262))

# The attachment delay: spinning and nonspinning parts.
function NR_deltaT(nu, ap, am)
    fit = 8.39238879807543 * am^2 * ap -
        16.9056858928167 * am^2 * nu +
        7.23410583477034 * am^2 +
        6.38975598319936 * am * ap^2 +
        179.569824846781 * am * ap * nu -
        40.6063653476775 * am * ap +
        144.253395844761 * am * nu^2 -
        90.1929138487509 * am * nu +
        14.2203101910927 * am -
        6.78913884987037 * ap^4 +
        5.39962303470497 * ap^3 -
        132.224950777226 * ap^2 * nu +
        49.8016443361381 * ap^2 +
        384.201018794943 * ap * nu^2 -
        141.253181790353 * ap * nu +
        17.5710132409988 * ap
    return nu^(-1 / 5) * fit
end

function NR_deltaT_NS(nu)
    return nu^(-1 / 5 + 10.0513217 * nu) *
        evalpoly(nu, (-59.62318, -1056.87385, -9793.17619, 55565.2392))
end

# Time from the attachment of the merger-ringdown to the crossing of the remnant's ISCO.
function attachment_delay(b::AlignedBinary)
    ap = b.X_1 * b.chi_1 + b.X_2 * b.chi_2
    am = b.X_1 * b.chi_1 - b.X_2 * b.chi_2
    return NR_deltaT_NS(b.nu) + NR_deltaT(b.nu, ap, am)
end

# Resummed potentials of the nonspinning metric, and the tortoise factor xi.
function metric(H::AlignedHamiltonian, r)
    (; X_1, X_2, chi_1, chi_2) = H
    ap2 = (chi_1 * X_1 + chi_2 * X_2)^2
    Dbpm = potential_Dbpm(H.nu, r)
    Apm = potential_Apm(H.nu, H.a6, r)
    xi = sqrt(Dbpm) * r^2 * (Apm + ap2 / r^2) / (ap2 + r^2)
    return (; Dbpm, Apm, xi)
end

# Padé approximant whose numerator and denominator are polynomials in `r` and `log(r)`.
function potential_Dbpm(nu, r)
    nu2, nu3, lr = nu^2, nu^3, log(r)
    linear = 14700 * nu + 42911

    numerator_0 = 6730497718123.02 * nu3 +
        133772083200 * nu2 * r^2 +
        1822680546449.21 * nu2 * r +
        80059249540278.2 * nu2 +
        2589101062873.81 * nu * r^2 +
        10611661054566.2 * nu * r -
        12049908701745.2 * nu +
        5107745331375.71 * r^2 -
        326837426.241486 * r * linear -
        39476764256925.6 * r +
        275059053208689.0
    numerator_1 = 5041721180160 * nu2 +
        25392914995744.3 * nu +
        879923036160 * r^2 +
        283115520 * r * linear -
        104186110149937.0
    numerator = r * (numerator_0 + numerator_1 * lr + 5787938193408 * lr^2)

    d0 = 14515200 * nu3 -
        42636451.6032331 * nu2 -
        7680 * nu * 890888.810272497 +
        4331361844.61149 * nu +
        1002013764.01019
    d1 = 5927865218923.02 * nu3 +
        70778880 * nu2 * 2561145.80918574 -
        138141470005001.0 * nu2 -
        4718592 * nu * 86207832.4415642 +
        450172889755120.0 * nu +
        86618264430493.3 * (1 - 0.496948781616935 * nu)^2 +
        188440788778196.0
    d2 = -197773496.793534 * nu2 -
        7680 * nu * 405152.309729121 +
        2481453539.84635 * nu +
        5805304367.87913
    d3 = -138240 * nu2 - 2675575.66847905 * nu - 5278341.3229329
    denominator_0 = 55296 * nu * d0 + r * d1 - 9216 * r^2 * d2 - 967680 * r^3 * d3
    denominator_1 = -1698693120 * nu * (11592 * nu + 69847) +
        879923036160 * r^3 +
        283115520 * r^2 * linear +
        49152 * r * (102574080 * nu2 + 409207698.136075 * nu - 2119671837.36038)
    denominator = denominator_0 + denominator_1 * lr + 5787938193408 * r * lr^2
    return numerator / denominator
end

function potential_Apm(nu, a6, r)
    nu2, lr = nu^2, log(r)
    geometric = r^4 + 2 * r^3 + 4 * r^2 + 8 * r + 16

    numerator_0 = -5416406.59541186 * nu2 +
        28 * nu * (1920 * a6 + 733955.307463037) -
        7 * r * (-185763.092693281 * nu2 + 938918.400156317 * nu - 245760) -
        3440640
    numerator_1 = 2048 * nu * (756 * nu + 336 * r + 407)
    numerator = 7680 * r^4 * (numerator_0 + numerator_1 * lr)

    # Coefficients of the powers of nu, apart from the logarithms.
    quartic = 13218.7851094412 * r +
        8529.39255472061 * r^2 +
        4264.6962773603 * r^3 -
        6852.34813868015 * r^4 -
        33722.4297811176
    d1 = 7680 * a6 * geometric +
        128 * r * quartic +
        113485.217444961 * r * (geometric - 2 * r^4) +
        148.04406601634 * r * evalpoly(r, (36400, 7704, 3852, 1926, 349))
    d2 = -39321600 * a6 * (3 * r + 59) +
        745857848.115604 * a6 +
        276057889687.011 +
        122635399361.987 * r +
        2064783811.32587 * r^2 -
        6178501407.53758 * r^3 -
        3089250703.76879 * r^4 +
        1426660551.8844 * r^5
    d3 = -17833256.898555 * r^2 - 163683964.822551 * r - 1188987459.03162
    denominator_0 = 13212057600 * r^5 +
        53760 * nu * d1 +
        7 * nu2 * d2 +
        1120 * nu^3 * d3 +
        241555486248.807 * nu^4
    e = 13447680 -
        38842241.4769507 * nu -
        1882456.23663972 * nu2 +
        240 * r * (-3024 * nu2 - 7466.27061066206 * nu + 17264) +
        1920 * r^2 * (588 * nu + 1079) +
        960 * r^3 * (756 * nu + 1079) +
        480 * r^4 * (756 * nu + 1079) +
        161280 * r^5
    denominator_1 = 32768 * nu * e
    denominator = denominator_0 + denominator_1 * lr + 67645734912 * nu2 * lr^2
    return numerator / denominator
end

(H::AlignedHamiltonian)(u::SVector{3}) = H(u...)
function (H::AlignedHamiltonian)(r, prst, L)
    (; X_1, X_2, chi_1, chi_2, nu, dSO) = H
    (; Dbpm, Apm, xi) = metric(H, r)
    nu2, r2, r3, r4, L2 = nu^2, r^2, r^3, r^4, L^2
    delta = X_1 - X_2
    ap, am = chi_1 * X_1 + chi_2 * X_2, chi_1 * X_1 - chi_2 * X_2
    ap2, am2, apamd = ap^2, am^2, ap * am * delta

    # Even in the spins.
    A_4 = 0.125 * am2 * (4 * nu + 1) + 1.125 * ap2 - 1.25 * apamd
    A_5 = 0.046875 * am2 * (28 * nu2 - 27 * nu - 3) -
        0.390625 * ap2 * (7 * nu + 9) -
        1.21875 * apamd * (2 * nu - 3)
    A = (Apm + ap2 / r2 + A_4 / r4 + A_5 / r^5) / (ap2 * (1 + 2 / r) / r2 + 1)
    B_3 = 0.1875 * am2 * (4 * nu - 1) + ap2 * (3 * nu + 2.8125) - 2.625 * apamd
    B_4 = 0.015625 * am2 * (4 * nu2 + 115 * nu - 37) -
        0.015625 * ap2 * (1171 * nu + 861) +
        0.03125 * apamd * (26 * nu + 449)
    Bnp = Apm * Dbpm + ap2 / r2 + B_3 / r3 + B_4 / r4 - 1
    Bnpa = -r * (r + 2) / (ap2 * r * (r + 2) + r4)
    Q_3 = -0.46875 * am2 * (4 * nu2 - 5 * nu + 1) -
        0.15625 * ap2 * (32 * nu2 - 33 * nu - 5) +
        0.3125 * apamd * (18 * nu - 1)
    Q = noncircular_potential(nu, r, prst) + Q_3 * (prst / xi)^4 / r3
    Heven = sqrt(A * (1 + L2 / r2 + Bnpa * L2 * ap2 / r2 + (1 + Bnp) * prst^2 / xi^2 + Q))

    # Odd in the spins: gyro-gravitomagnetic factors, cubic terms and the calibration.
    gam = 0.25 +
        (0.34375 * nu + 0.09375) / r +
        L2 / r2 * (0.46875 - 0.28125 * nu) +
        (0.536458333333333 * nu2 - 0.03125 * nu + 0.078125) / r2 +
        L2 / r3 * (-0.798177083333333 * nu2 - 0.2734375 * nu - 0.23046875) +
        L^4 / r4 * (0.29296875 * nu2 - 0.3515625 * nu - 0.41015625)
    gap = 1.75 +
        (0.71875 * nu - 0.09375) / r -
        L2 / r2 * (1.40625 * nu + 0.46875) +
        (0.567708333333333 * nu2 - 5.53125 * nu - 0.078125) / r2 +
        L2 / r3 * (-2.07161458333333 * nu2 - 2.0859375 * nu + 0.23046875) +
        L^4 / r4 * (1.34765625 * nu2 + 0.5859375 * nu + 0.41015625)
    cubic = ap * (0.25 * apamd - 0.25 * ap2) / r2
    calibration = nu * dSO * ap / r3
    Hodd = L *
        (gap * ap + gam * delta * am + cubic + calibration) /
        (2 * (ap2 + r2) + r * (ap2 + r2 - 2 * r))
    return sqrt(1 + 2 * nu * (Heven + Hodd - 1)) / nu
end

# Nonspinning terms beyond the second power of the radial momentum.
function noncircular_potential(nu, r, prst)
    nu2, nu3, nu4, lr = nu^2, nu^3, nu^4, log(r)
    # Coefficients of prstⁿ / rᵏ.
    q4_2 = -6 * nu2 + 8 * nu
    q4_3 = 10 * nu3 - 131 * nu2 + 92.7110442849544 * nu
    q4_4 = 602.318540416564 * nu3 +
        nu2 * (118.4 * lr - 1796.13660498019) +
        nu * (452.542166996693 - 51.6952380952381 * lr)
    q6_2 = 6 * nu3 - 5.4 * nu2 - 2.78300763695006 * nu
    q6_3 = -14 * nu4 + 188 * nu3 - 89.5298327361234 * nu2 - 33.9782122170436 * nu
    q8_2 = -6 * nu4 +
        3.42857142857143 * nu3 +
        3.33842023648322 * nu2 +
        1.38977750996128 * nu
    p4 = q4_2 / r^2 + q4_3 / r^3 + q4_4 / r^4 + 147.443752990146 * nu / r^4.5
    p6 = q6_2 / r^2 + q6_3 / r^3 - 11.3175085791863 * nu / r^3.5
    p8 = 0.121954868780449 * nu / r + q8_2 / r^2 + 1.48275342024365 * nu / r^2.5
    return p4 * prst^4 + p6 * prst^6 + p8 * prst^8
end
