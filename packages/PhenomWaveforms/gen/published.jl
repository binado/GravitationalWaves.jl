# Published results, which the derived series must reproduce exactly. The first three are printed in
# arXiv:2304.11185, for no spins.

# Eq. (6): 4x/θ² in θ = τ^(-1/8), with l = log θ.
const PUBLISHED_X = series(Dict(
    2 => rational(743, 4032) + rational(11, 48) * ν,
    3 => -rational(1, 5) * π̂,
    4 => rational(19583, 254016) + rational(24401, 193536) * ν + rational(31, 288) * ν^2,
    5 => (-rational(11891, 53760) + rational(109, 1920) * ν) * π̂,
    6 =>
        -rational(10052469856691, 6008596070400) +
            rational(1, 6) * π̂^2 +
            rational(107, 420) * γ -
            rational(107, 3360) * (-8l - 8ln2) +
            (rational(3147553127, 780337152) - rational(451, 3072) * π̂^2) * ν -
            rational(15211, 442368) * ν^2 +
            rational(25565, 331776) * ν^3,
    7 =>
        (
            -rational(113868647, 433520640) -
                rational(31821, 143360) * ν +
                rational(294941, 3870720) * ν^2
        ) *
            π̂,
    8 =>
        (
            -rational(2518977598355703073, 3779358859513036800) +
                rational(9203, 215040) * γ +
                rational(9049, 258048) * π̂^2 +
                rational(14873, 1128960) * ln2 +
                rational(47385, 1605632) * ln3 -
                rational(9203, 3440640) * (-8l) +
                (
                    rational(718143266031997, 576825222758400) +
                        rational(244493, 1128960) * γ -
                        rational(65577, 1835008) * π̂^2 +
                        rational(15761, 47040) * ln2 -
                        rational(47385, 401408) * ln3 -
                        rational(244493, 18063360) * (-8l)
                ) *
                    ν +
                (-rational(1502014727, 8323596288) + rational(2255, 393216) * π̂^2) * ν^2 -
                rational(258479, 33030144) * ν^3 +
                rational(1195, 262144) * ν^4
        ) *
            (-8l),
    9 =>
        (
            -rational(9965202491753717, 5768252227584000) +
                rational(107, 600) * γ +
                rational(23, 600) * π̂^2 -
                rational(107, 4800) * (-8l - 8ln2) +
                (rational(8248609881163, 2746786775040) - rational(3157, 30720) * π̂^2) *
                    ν -
                rational(3590973803, 20808990720) * ν^2 -
                rational(520159, 1634992128) * ν^3
        ) *
            π̂,
))

# Eq. (8): the bracket of ψ(x) in √x, with l = log √x.
const PUBLISHED_PSI = series(Dict(
    2 => rational(3715, 1008) + rational(55, 12) * ν,
    3 => -rational(10) * π̂,
    4 =>
        rational(15293365, 1016064) + rational(27145, 1008) * ν + rational(3085, 144) * ν^2,
    5 => (rational(38645, 1344) - rational(65, 16) * ν) * π̂ * (2l),
    6 =>
        rational(12348611926451, 18776862720) -
            rational(160, 3) * π̂^2 -
            rational(1712, 21) * γ -
            rational(856, 21) * (4ln2 + 2l) +
            (-rational(15737765635, 12192768) + rational(2255, 48) * π̂^2) * ν +
            rational(76055, 6912) * ν^2 -
            rational(127825, 5184) * ν^3,
    7 =>
        (
            rational(77096675, 2032128) +
                rational(378515, 12096) * ν -
                rational(74045, 6048) * ν^2
        ) *
            π̂,
    8 =>
        rational(2550713843998885153, 2214468081745920) -
            rational(9203, 126) * γ -
            rational(45245, 756) * π̂^2 -
            rational(252755, 2646) * ln2 -
            rational(78975, 1568) * ln3 -
            rational(9203, 252) * (2l) +
            (
                -rational(680712846248317, 337983528960) -
                    rational(488986, 1323) * γ +
                    rational(109295, 1792) * π̂^2 -
                    rational(1245514, 1323) * ln2 +
                    rational(78975, 392) * ln3 -
                    rational(244493, 1323) * (2l)
            ) *
                ν +
            (rational(7510073635, 24385536) - rational(11275, 1152) * π̂^2) * ν^2 +
            rational(1292395, 96768) * ν^3 -
            rational(5975, 768) * ν^4,
    9 =>
        (
            -rational(93098188434443, 150214901760) +
                rational(1712, 21) * γ +
                rational(80, 3) * π̂^2 +
                rational(856, 21) * (4ln2 + 2l) +
                (rational(1492917260735, 1072963584) - rational(2255, 48) * π̂^2) * ν -
                rational(45293335, 1016064) * ν^2 -
                rational(10323755, 1596672) * ν^3
        ) *
            π̂,
))

# Eq. (9): the bracket of Ψ_SPA in v, with l = log v.
const PUBLISHED_SPA = series(Dict(
    2 => rational(3715, 756) + rational(55, 9) * ν,
    3 => -rational(16) * π̂,
    4 => rational(15293365, 508032) + rational(27145, 504) * ν + rational(3085, 72) * ν^2,
    5 => (rational(38645, 252) - rational(65, 3) * ν) * π̂ * l,
    6 =>
        rational(11583231236531, 4694215680) -
            rational(640, 3) * π̂^2 -
            rational(6848, 21) * γ -
            rational(6848, 21) * (2ln2 + l) +
            (-rational(15737765635, 3048192) + rational(2255, 12) * π̂^2) * ν +
            rational(76055, 1728) * ν^2 -
            rational(127825, 1296) * ν^3,
    7 =>
        (
            rational(77096675, 254016) +
                rational(378515, 1512) * ν -
                rational(74045, 756) * ν^2
        ) *
            π̂,
    8 =>
        (
            -rational(2550713843998885153, 276808510218240) +
                rational(90490, 189) * π̂^2 +
                rational(36812, 63) * γ +
                rational(1011020, 1323) * ln2 +
                rational(78975, 196) * ln3 +
                rational(18406, 63) * l +
                (
                    rational(680712846248317, 42247941120) -
                        rational(109295, 224) * π̂^2 +
                        rational(3911888, 1323) * γ +
                        rational(9964112, 1323) * ln2 -
                        rational(78975, 49) * ln3 +
                        rational(1955944, 1323) * l
                ) *
                    ν +
                (-rational(7510073635, 3048192) + rational(11275, 144) * π̂^2) * ν^2 -
                rational(1292395, 12096) * ν^3 +
                rational(5975, 96) * ν^4
        ) *
            l,
    9 =>
        (
            rational(105344279473163, 18776862720) -
                rational(640, 3) * π̂^2 -
                rational(13696, 21) * γ -
                rational(13696, 21) * (2ln2 + l) +
                (-rational(1492917260735, 134120448) + rational(2255, 6) * π̂^2) * ν +
                rational(45293335, 127008) * ν^2 +
                rational(10323755, 199584) * ν^3
        ) *
            π̂,
))

# arXiv:2201.05138: linear and quadratic spin terms of the bracket of ψ(x), with l = log √x.
const PUBLISHED_PSI_SPIN = series(
    Dict(
        3 => rational(235, 6) * S + rational(125, 8) * δ * Σ,
        4 =>
            (-50 - 25 * κp) * S^2 +
                (25 * κm + δ * (-50 - 25 * κp)) * S * Σ +
                (
                    -rational(5, 16) +
                        50 * ν +
                        rational(25, 2) * δ * κm +
                        (-rational(25, 2) + 25 * ν) * κp
                ) *
                    Σ^2,
        5 =>
            2l *
                (
                    (-rational(554345, 2016) - rational(55, 8) * ν) * S +
                        (-rational(41745, 448) + rational(15, 8) * ν) * δ * Σ
                ),
        6 =>
            rational(940, 3) * π̂ * S +
                rational(745, 6) * π̂ * δ * Σ +
                (
                    -rational(31075, 126) +
                        60 * ν +
                        rational(2215, 48) * δ * κm +
                        (rational(15635, 84) + 30 * ν) * κp
                ) *
                    S^2 +
                (
                    (-rational(47035, 336) - rational(2575, 12) * ν) * κm +
                        δ *
                            (
                                -rational(9775, 42) +
                                    60 * ν +
                                    (rational(47035, 336) + 30 * ν) * κp
                            )
                ) *
                    S *
                    Σ +
                (
                    -rational(410825, 2688) +
                        rational(23535, 112) * ν -
                        60 * ν^2 +
                        (-rational(47035, 672) - rational(2935, 48) * ν) * δ * κm +
                        (rational(47035, 672) - rational(4415, 56) * ν - 30 * ν^2) * κp
                ) *
                    Σ^2,
        7 =>
            (
                -rational(8980424995, 6096384) +
                    rational(6586595, 6048) * ν -
                    rational(305, 288) * ν^2
            ) *
                S +
                (
                    -rational(170978035, 387072) +
                        rational(2876425, 5376) * ν +
                        rational(4735, 1152) * ν^2
                ) *
                    δ *
                    Σ +
                (-100 * π̂ - 50 * π̂ * κp) * S^2 +
                (50 * π̂ * κm + δ * (-100 * π̂ - 50 * π̂ * κp)) * S * Σ +
                (
                    -rational(15, 16) * π̂ +
                        100 * ν * π̂ +
                        25 * π̂ * δ * κm +
                        (-25 * π̂ + 50 * ν * π̂) * κp
                ) *
                    Σ^2,
        8 =>
            (rational(2388425, 3024) * π̂ - rational(9925, 36) * π̂ * ν) * S +
                δ * (rational(3237995, 12096) * π̂ - rational(258245, 2016) * π̂ * ν) * Σ +
                (
                    -rational(83427805, 72576) -
                        rational(19720, 63) * ν +
                        rational(475, 24) * ν^2 +
                        (rational(3284125, 24192) + rational(1115, 72) * ν) * δ * κm +
                        (
                            rational(55124675, 145152) -
                                rational(32825, 756) * ν +
                                rational(475, 48) * ν^2
                        ) *
                            κp
                ) *
                    S^2 +
                (
                    (
                        -rational(35419925, 145152) -
                            rational(975955, 2016) * ν -
                            rational(10345, 144) * ν^2
                    ) *
                        κm +
                        δ *
                            (
                                -rational(66536845, 72576) -
                                    rational(109535, 378) * ν +
                                    rational(475, 24) * ν^2 +
                                    (
                                        rational(35419925, 145152) -
                                            rational(89065, 1512) * ν +
                                            rational(475, 48) * ν^2
                                    ) *
                                        κp
                            )
                ) *
                    S *
                    Σ +
                (
                    -rational(17815050265, 48771072) +
                        rational(26426305, 41472) * ν +
                        rational(12570535, 48384) * ν^2 -
                        rational(475, 24) * ν^3 +
                        (
                            -rational(35419925, 290304) -
                                rational(2571605, 24192) * ν -
                                rational(5885, 288) * ν^2
                        ) *
                            δ *
                            κm +
                        (
                            rational(35419925, 290304) -
                                rational(19990295, 145152) * ν +
                                rational(479845, 6048) * ν^2 -
                                rational(475, 48) * ν^3
                        ) *
                            κp
                ) *
                    Σ^2,
    );
    leading = 0,
)

# Flux from a particle on a circular equatorial orbit around a Kerr black hole of spin q, in v with
# l = log v: Tagoshi, Shibata, Tanaka & Sasaki, PRD 54, 1439 (1996), arXiv:gr-qc/9603028. It comes
# from black hole perturbation theory, and contains all powers of q. Here S = q.
const PUBLISHED_KERR_FLUX = series(Dict(
    2 => -rational(1247, 336),
    3 => 4π̂ - rational(11, 4) * S,
    4 => -rational(44711, 9072) + rational(33, 16) * S^2,
    5 => -rational(8191, 672) * π̂ - rational(59, 16) * S,
    6 =>
        rational(6643739519, 69854400) -
            rational(1712, 105) * γ +
            rational(16, 3) * π̂^2 -
            rational(65, 6) * π̂ * S +
            rational(611, 504) * S^2 -
            rational(3424, 105) * ln2 -
            rational(1712, 105) * l,
    7 =>
        -rational(16285, 504) * π̂ +
            rational(162035, 3888) * S +
            rational(65, 8) * π̂ * S^2 -
            rational(71, 24) * S^3,
    8 =>
        -rational(323105549467, 3178375200) +
            rational(232597, 4410) * γ -
            rational(1369, 126) * π̂^2 -
            rational(359, 14) * π̂ * S +
            rational(22667, 4536) * S^2 +
            rational(17, 16) * S^4 +
            rational(39931, 294) * ln2 -
            rational(47385, 1568) * ln3 +
            rational(232597, 4410) * l,
))
