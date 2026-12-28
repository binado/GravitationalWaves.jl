# The frequency is steep in the spin a near a = 1 and smooth in (1 - a)^(1/4). Negative spins are the
# retrograde branch, which continues the prograde one.
const QNM_220 = chebinterp(
    QNM_220_FREQUENCIES,
    (1 - last(QNM_SPINS))^(1 / 4),
    (1 - first(QNM_SPINS))^(1 / 4),
)

# Complex frequency of the least damped (ℓ, m) mode times the remnant mass.
function qnm_frequency(a, ::Val{(2, 2)})
    first(QNM_SPINS) < a < last(QNM_SPINS) ||
        throw(ArgumentError("remnant spin $a is outside the tabulated range $QNM_SPINS"))
    return QNM_220(sqrt(sqrt(1 - a)))
end
