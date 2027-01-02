# Results printed in arXiv:2304.11185, which the derived series must reproduce exactly.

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
