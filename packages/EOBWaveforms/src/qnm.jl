# The frequency is steep in the spin a near a = 1 and smooth in (1 - a)^(1/4). Negative spins are the
# retrograde branch, which continues the prograde one.
function qnm_interpolant(frequencies)
    return chebinterp(
        frequencies,
        (1 - last(QNM_SPINS))^(1 / 4),
        (1 - first(QNM_SPINS))^(1 / 4),
    )
end

const QNM_210 = qnm_interpolant(QNM_210_FREQUENCIES)
const QNM_220 = qnm_interpolant(QNM_220_FREQUENCIES)
const QNM_330 = qnm_interpolant(QNM_330_FREQUENCIES)
const QNM_320 = qnm_interpolant(QNM_320_FREQUENCIES)
const QNM_430 = qnm_interpolant(QNM_430_FREQUENCIES)
const QNM_440 = qnm_interpolant(QNM_440_FREQUENCIES)
const QNM_550 = qnm_interpolant(QNM_550_FREQUENCIES)

qnm_table(::Val{(2, 1)}) = QNM_210
qnm_table(::Val{(2, 2)}) = QNM_220
qnm_table(::Val{(3, 3)}) = QNM_330
qnm_table(::Val{(3, 2)}) = QNM_320
qnm_table(::Val{(4, 3)}) = QNM_430
qnm_table(::Val{(4, 4)}) = QNM_440
qnm_table(::Val{(5, 5)}) = QNM_550

# Complex frequency of the least damped (ℓ, m) mode times the remnant mass.
function qnm_frequency(a, mode::Val)
    first(QNM_SPINS) < a < last(QNM_SPINS) ||
        throw(ArgumentError("remnant spin $a is outside the tabulated range $QNM_SPINS"))
    return qnm_table(mode)(sqrt(sqrt(1 - a)))
end
