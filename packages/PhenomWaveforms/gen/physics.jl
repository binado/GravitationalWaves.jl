# The energy and flux of a circular binary with aligned spins, relative to their leading orders, as
# series in √x. Here l = log √x. These are the only physics in the generated coefficients.

# Eqs. (3) and (4) of Blanchet, Faye, Henry, Larrouturou & Trestini, PRL 131, 121402 (2023),
# arXiv:2304.11185: no spins, to 4.5PN.
const ENERGY_NONSPINNING = series(Dict(
    2 => -rational(3, 4) - rational(1, 12) * ν,
    4 => -rational(27, 8) + rational(19, 8) * ν - rational(1, 24) * ν^2,
    6 =>
        -rational(675, 64) +
            (rational(34445, 576) - rational(205, 96) * π̂^2) * ν -
            rational(155, 96) * ν^2 -
            rational(35, 5184) * ν^3,
    8 =>
        -rational(3969, 128) +
            (
                -rational(123671, 5760) +
                    rational(9037, 1536) * π̂^2 +
                    rational(896, 15) * γ +
                    rational(448, 15) * (4ln2 + 2l)
            ) *
                ν +
            (-rational(498449, 3456) + rational(3157, 576) * π̂^2) * ν^2 +
            rational(301, 1728) * ν^3 +
            rational(77, 31104) * ν^4,
))
const FLUX_NONSPINNING = series(Dict(
    2 => -rational(1247, 336) - rational(35, 12) * ν,
    3 => rational(4) * π̂,
    4 => -rational(44711, 9072) + rational(9271, 504) * ν + rational(65, 18) * ν^2,
    5 => (-rational(8191, 672) - rational(583, 24) * ν) * π̂,
    6 =>
        rational(6643739519, 69854400) +
            rational(16, 3) * π̂^2 -
            rational(1712, 105) * γ -
            rational(856, 105) * (4ln2 + 2l) +
            (-rational(134543, 7776) + rational(41, 48) * π̂^2) * ν -
            rational(94403, 3024) * ν^2 -
            rational(775, 324) * ν^3,
    7 =>
        (
            -rational(16285, 504) +
                rational(214745, 1728) * ν +
                rational(193385, 3024) * ν^2
        ) *
            π̂,
    8 =>
        -rational(323105549467, 3178375200) +
            rational(232597, 4410) * γ -
            rational(1369, 126) * π̂^2 +
            rational(39931, 294) * ln2 -
            rational(47385, 1568) * ln3 +
            rational(232597, 8820) * (2l) +
            (
                -rational(1452202403629, 1466942400) +
                    rational(41478, 245) * γ -
                    rational(267127, 4608) * π̂^2 +
                    rational(479062, 2205) * ln2 +
                    rational(47385, 392) * ln3 +
                    rational(20739, 245) * (2l)
            ) *
                ν +
            (rational(1607125, 6804) - rational(3157, 384) * π̂^2) * ν^2 +
            rational(6875, 504) * ν^3 +
            rational(5, 6) * ν^4,
    9 =>
        (
            rational(265978667519, 745113600) -
                rational(6848, 105) * γ -
                rational(3424, 105) * (4ln2 + 2l) +
                (rational(2062241, 22176) + rational(41, 12) * π̂^2) * ν -
                rational(133112905, 290304) * ν^2 -
                rational(3719141, 38016) * ν^3
        ) *
            π̂,
))

# Linear and quadratic terms in the spins, to 4PN: Cho, Porto & Yang, PRD 106, L101501 (2022),
# arXiv:2201.05138. With Xᵢ = mᵢ / M, the spins are S = X₁²χ₁ + X₂²χ₂ and Σ = X₂χ₂ - X₁χ₁, and
# δ = X₁ - X₂. The sum and difference of the quadrupole constants are those of black holes.
#
# Cubic terms at 3.5PN and quartic ones at 4PN, for black holes: Siemonsen, Steinhoff & Vines, PRD 97,
# 124046 (2018), arXiv:1712.08603, with a₀ = A and a₋ = -Σ. The cubic ones are those of Marsat, CQG 32,
# 085008 (2015), arXiv:1411.4118.
#
# The flux through the horizons is not included. The spin-orbit flux at 4.5PN is not known.
const κp = 2
const κm = 0
const A = 2S + δ * Σ
const ENERGY_SPIN = series(
    Dict(
        3 => rational(14, 3) * S + 2 * δ * Σ,
        4 =>
            (-2 - κp) * S^2 +
                (κm + δ * (-2 - κp)) * S * Σ +
                (2 * ν + rational(1, 2) * δ * κm + (-rational(1, 2) + ν) * κp) * Σ^2,
        5 => (11 - rational(61, 9) * ν) * S + (3 - rational(10, 3) * ν) * δ * Σ,
        6 =>
            (
                rational(50, 9) +
                    rational(5, 3) * ν -
                    rational(5, 3) * δ * κm +
                    (-rational(25, 6) + rational(5, 6) * ν) * κp
            ) *
                S^2 +
                (
                    (rational(5, 2) + rational(35, 6) * ν) * κm +
                        δ *
                            (
                                rational(25, 3) +
                                    rational(5, 3) * ν +
                                    (-rational(5, 2) + rational(5, 6) * ν) * κp
                            )
                ) *
                    S *
                    Σ +
                (
                    5 -
                        10 * ν -
                        rational(5, 3) * ν^2 +
                        (rational(5, 4) + rational(5, 4) * ν) * δ * κm +
                        (-rational(5, 4) + rational(5, 4) * ν - rational(5, 6) * ν^2) * κp
                ) *
                    Σ^2,
        7 =>
            (rational(135, 4) - rational(367, 4) * ν + rational(29, 12) * ν^2) * S +
                (rational(27, 4) - 39 * ν + rational(5, 4) * ν^2) * δ * Σ -
                A^2 * (A + δ * Σ),
        8 =>
            (
                rational(67, 12) +
                    rational(6445, 108) * ν -
                    rational(7, 36) * ν^2 +
                    (-rational(31, 4) + rational(35, 18) * ν) * δ * κm +
                    (-rational(125, 8) + rational(1025, 72) * ν - rational(7, 72) * ν^2) *
                        κp
            ) *
                S^2 +
                (
                    (rational(63, 8) + rational(449, 24) * ν - rational(553, 72) * ν^2) *
                        κm +
                        δ *
                            (
                                rational(49, 4) +
                                    rational(1649, 36) * ν -
                                    rational(7, 36) * ν^2 +
                                    (
                                        -rational(63, 8) +
                                            rational(295, 24) * ν -
                                            rational(7, 72) * ν^2
                                    ) *
                                        κp
                            )
                ) *
                    S *
                    Σ +
                (
                    rational(21, 2) -
                        rational(119, 12) * ν -
                        rational(135, 4) * ν^2 +
                        rational(7, 36) * ν^3 +
                        (rational(63, 16) + rational(77, 48) * ν - rational(91, 48) * ν^2) *
                            δ *
                            κm +
                        (
                            -rational(63, 16) +
                                rational(301, 48) * ν -
                                rational(499, 48) * ν^2 +
                                rational(7, 72) * ν^3
                        ) *
                            κp
                ) *
                    Σ^2,
    );
    leading = 0,
)
const FLUX_SPIN = series(
    Dict(
        3 => -4 * S - rational(5, 4) * δ * Σ,
        4 =>
            (4 + 2 * κp) * S^2 +
                (-2 * κm + δ * (4 + 2 * κp)) * S * Σ +
                (rational(1, 16) - 4 * ν - δ * κm + κp * (1 - 2 * ν)) * Σ^2,
        5 =>
            (-rational(9, 2) + rational(272, 9) * ν) * S +
                δ * (-rational(13, 16) + rational(43, 4) * ν) * Σ,
        6 =>
            -16 * π̂ * S -
                rational(31, 6) * π̂ * δ * Σ +
                (
                    -rational(5239, 504) -
                        rational(43, 2) * ν +
                        rational(41, 16) * δ * κm +
                        κp * (-rational(271, 112) - rational(43, 4) * ν)
                ) *
                    S^2 +
                (
                    δ *
                        (
                            -rational(817, 56) +
                                κp * (-rational(279, 56) - rational(43, 4) * ν) -
                                rational(43, 2) * ν
                        ) +
                        κm * (rational(279, 56) + rational(1, 2) * ν)
                ) *
                    S *
                    Σ +
                (
                    -rational(25, 8) +
                        rational(344, 21) * ν +
                        rational(43, 2) * ν^2 +
                        δ * κm * (rational(279, 112) + rational(45, 16) * ν) +
                        κp *
                            (
                                -rational(279, 112) +
                                    rational(243, 112) * ν +
                                    rational(43, 4) * ν^2
                            )
                ) *
                    Σ^2,
        7 =>
            (rational(476645, 6804) + rational(6172, 189) * ν - rational(2810, 27) * ν^2) *
                S +
                δ *
                    (
                        rational(9535, 336) +
                            rational(1849, 126) * ν -
                            rational(1501, 36) * ν^2
                    ) *
                    Σ +
                (16 * π̂ + 8 * π̂ * κp) * S^2 +
                (-8 * π̂ * κm + δ * (16 * π̂ + 8 * π̂ * κp)) * S * Σ +
                (
                    rational(1, 8) * π̂ -
                        4 * π̂ * δ * κm -
                        16 * π̂ * ν +
                        κp * (4 * π̂ - 8 * π̂ * ν)
                ) *
                    Σ^2 -
                rational(1, 24) * (16 * A^3 + 2 * A * Σ^2 - 52 * δ * A^2 * Σ - δ * Σ^3),
        8 =>
            (-rational(3485, 96) * π̂ + rational(13879, 72) * π̂ * ν) * S +
                δ * (-rational(7163, 672) * π̂ + rational(130583, 2016) * π̂ * ν) * Σ +
                (
                    -rational(4289, 648) -
                        rational(295, 21) * ν +
                        54 * ν^2 +
                        δ * κm * (rational(935, 336) - rational(2153, 144) * ν) +
                        κp * (-rational(124577, 9072) + rational(3265, 126) * ν + 27 * ν^2)
                ) *
                    S^2 +
                (
                    κm *
                        (
                            rational(74911, 4536) -
                                rational(52411, 1008) * ν +
                                rational(1181, 36) * ν^2
                        ) +
                        δ *
                            (
                                -rational(160621, 9072) +
                                    rational(9977, 252) * ν +
                                    54 * ν^2 +
                                    κp *
                                        (
                                            -rational(74911, 4536) +
                                                rational(41191, 1008) * ν +
                                                27 * ν^2
                                        )
                            )
                ) *
                    S *
                    Σ +
                (
                    rational(1633, 336) +
                        rational(465071, 18144) * ν -
                        rational(74033, 1008) * ν^2 -
                        54 * ν^3 +
                        δ *
                            κm *
                            (
                                rational(74911, 9072) -
                                    rational(46801, 2016) * ν +
                                    rational(209, 144) * ν^2
                            ) +
                        κp *
                            (
                                -rational(74911, 9072) +
                                    rational(102979, 2592) * ν -
                                    rational(7109, 168) * ν^2 -
                                    27 * ν^3
                            )
                ) *
                    Σ^2 +
                rational(1, 16) * A^2 * (16 * A^2 + Σ^2),
    );
    leading = 0,
)

const SPIN_ORDER = 8
const ENERGY = ENERGY_NONSPINNING .+ ENERGY_SPIN
const FLUX = FLUX_NONSPINNING .+ FLUX_SPIN
