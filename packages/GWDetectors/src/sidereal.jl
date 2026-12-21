# IERS Bulletin C positive leap seconds. Each entry is the UTC effective date
# of the transition: the first civil day after an inserted 23:59:60 second.
const LEAP_TRANSITIONS = (
    (1981, 7, 1),
    (1982, 7, 1),
    (1983, 7, 1),
    (1985, 7, 1),
    (1988, 1, 1),
    (1990, 1, 1),
    (1991, 1, 1),
    (1992, 7, 1),
    (1993, 7, 1),
    (1994, 7, 1),
    (1996, 1, 1),
    (1997, 7, 1),
    (1999, 1, 1),
    (2006, 1, 1),
    (2009, 1, 1),
    (2012, 7, 1),
    (2015, 7, 1),
    (2017, 1, 1),
)

# Days from 1970-01-01 to a proleptic Gregorian date.
function _days_from_civil(year, month, day)
    y = month <= 2 ? year - 1 : year
    era = fld(y, 400)
    yoe = y - era * 400
    doy = fld(153 * (month + (month > 2 ? -3 : 9)) + 2, 5) + day - 1
    doe = yoe * 365 + fld(yoe, 4) - fld(yoe, 100) + doy
    return era * 146097 + doe - 719468
end

# GPS seconds of the inserted 23:59:60 UTC second. At the effective date
# midnight GPS-UTC changes from index - 1 to index seconds; one GPS second
# earlier is the inserted leap second: nominal UTC seconds since the GPS epoch
# (1980-01-06 00:00:00 UTC) plus the prior offset. There are 18 entries, so
# GPS-UTC is fixed at 18 s after the final 2017-01-01 transition.
const LEAP_SECONDS = let
    gps_epoch = _days_from_civil(1980, 1, 6)
    Tuple(
        (_days_from_civil(year, month, day) - gps_epoch) * 86400 + (index - 1)
        for (index, (year, month, day)) in enumerate(LEAP_TRANSITIONS)
    )
end

"""
    greenwich_mean_sidereal_time(gps_time)

Unwrapped Greenwich mean sidereal angle in radians relative to J2000. GPS
input is in seconds, including fractions. Supports GPS epochs from 0 through
2147483647 inclusive. GPS−UTC follows the IERS Bulletin C transitions through
2017-01-01 and is assumed to remain 18 seconds thereafter. UT1−UTC is fixed to
zero and no equation of equinoxes is applied.

Whole and fractional seconds are kept separate. Derivatives are meaningful away
from integer-second rounding boundaries and leap transitions. Input is assumed
finite and real, in the supported epoch range; argument values are not validated.
"""
function greenwich_mean_sidereal_time(gps_time)
    # Promote narrower storage types to double precision while preserving dual
    # and traced scalar types.
    gps = gps_time + 0.0
    whole = floor(gps)
    fraction = gps - whole
    # Strict > gives the duplicated civil second: at the inserted 23:59:60
    # (GPS second equal to a transition epoch), the new offset is not yet
    # applied, so 23:59:60 and the following 00:00:00 share the civil epoch.
    offset = zero(whole)
    for leap in LEAP_SECONDS
        offset += ifelse(whole > leap, one(whole), zero(whole))
    end
    utc = whole - offset
    day = floor(utc / 86400)
    seconds = utc - day * 86400
    # JD_UT1 - 2451545 = (day - 7300.5) + seconds/86400 + fraction/86400,
    # because the GPS epoch 1980-01-06 00:00:00 UTC is JD 2444244.5. Split
    # whole and fractional seconds to avoid losing the fraction in a large JD.
    t = (day - 7300.5) / 36525 + seconds / (86400 * 36525) + fraction / (86400 * 36525)
    # IAU 1982 mean sidereal time in seconds of time, converted at 86400 s per
    # full turn.
    gmst_seconds = 67310.54841 +
        (3155760000.0 + 8640184.812866) * t +
        0.093104 * t^2 -
        6.2e-6 * t^3
    return gmst_seconds * Float64(π) / 43200
end
