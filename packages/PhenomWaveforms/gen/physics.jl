# Eqs. (3) and (4) of Blanchet, Faye, Henry, Larrouturou & Trestini, PRL 131, 121402 (2023),
# arXiv:2304.11185: the energy and flux of a nonspinning circular binary, relative to their leading
# orders, as series in √x. Here l = log √x.
const ENERGY = series(Dict(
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
const FLUX = series(Dict(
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
