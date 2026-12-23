# SI constants, computed from their public definitions in extended precision and rounded once.
#
# - Nominal solar mass parameter G M_sun = 1.3271244e20 m³ s⁻²: IAU 2015 Resolution B3
#   (arXiv:1510.07674).
# - Newtonian constant G = 6.67430e-11 m³ kg⁻¹ s⁻²: CODATA 2018.
# - Speed of light c = 299792458 m s⁻¹: exact by definition of the metre.
# - Parsec, 648000/π au: IAU 2015 Resolution B2 (arXiv:1510.06262), with the exact
#   au = 149597870700 m of IAU 2012 Resolution B2.

# Solar mass in kg.
const MSUN_SI = Float64(big"1.3271244e20" / big"6.67430e-11")
# Parsec in m.
const PC_SI = Float64(648000 * big"149597870700" / big(π))
# G M_sun / c³ in s.
const MTSUN_SI = Float64(big"1.3271244e20" / big"299792458"^3)
# G M_sun / c² in m.
const MRSUN_SI = Float64(big"1.3271244e20" / big"299792458"^2)
