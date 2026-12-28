# The frequency is steep in the spin a near a = 1 and smooth in (1 - a)^(1/4). Negative spins are the
# retrograde branch, which continues the prograde one.
function qnm_interpolant(frequencies)
    return chebinterp(
        frequencies,
        (1 - last(QNM_SPINS))^(1 / 4),
        (1 - first(QNM_SPINS))^(1 / 4),
    )
end

const QNM_220 = qnm_interpolant(QNM_220_FREQUENCIES)
const QNM_330 = qnm_interpolant(QNM_330_FREQUENCIES)
const QNM_440 = qnm_interpolant(QNM_440_FREQUENCIES)

qnm_table(::Val{(2, 2)}) = QNM_220
qnm_table(::Val{(3, 3)}) = QNM_330
qnm_table(::Val{(4, 4)}) = QNM_440

# Complex frequency of the least damped (ℓ, m) mode times the remnant mass.
function qnm_frequency(a, mode::Val)
    first(QNM_SPINS) < a < last(QNM_SPINS) ||
        throw(ArgumentError("remnant spin $a is outside the tabulated range $QNM_SPINS"))
    return qnm_table(mode)(sqrt(sqrt(1 - a)))
end
