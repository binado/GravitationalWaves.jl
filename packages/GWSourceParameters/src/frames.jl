# Spin-frame conversions.
#
# Provenance: `transform_precessing_initial_conditions` was derived from published definitions,
# as set out below, and written without consulting the LALSimulation source or the
# implementation it replaced. LAL is only a numerical test oracle.
#
# Derivation (G = c = 1, unit vectors L̂ along the orbital angular momentum, Ĵ along the total
# angular momentum and N̂ along the line of sight):
#
# 1. Angles, from Table E1 of Romero-Shaw et al. (arXiv:2006.00714). `tilt_i` is the angle
#    between spin i and L̂, `phi_12` the azimuth of spin 2 minus that of spin 1 about L̂,
#    `theta_jn` the angle between Ĵ and N̂, and `phi_jl` the azimuth of L̂ about Ĵ. The table
#    does not give the origin of `phi_jl`. It was fixed by comparing numbers with LAL: N̂ is at
#    azimuth π/2 about Ĵ.
#
# 2. Orbital angular momentum, from Kidder (gr-qc/9506022). For total mass M, reduced mass μ
#    and symmetric mass ratio η, his nonspinning 1PN expression is
#        L = μ |x × v| [1 + (1 - 3η) v²/2 + (3 + η) M/r].
#    His 1PN equations of motion give ω² = (M/r³) [1 - (3 - η) M/r] for a circular orbit. With
#    v₀ = (M ω)^(1/3) and ω = π f_ref this inverts to M/r = v₀² [1 + (1 - η/3) v₀²], so
#        μ r² ω = (μ M / v₀) [1 - (2 - 2η/3) v₀²],
#    and, as v² = M/r = v₀² at leading order inside the bracket,
#        L = (μ M / v₀) [1 + (3/2 + η/6) v₀²].
#
# 3. Total angular momentum. In axes with L̂ along z and spin 1 at azimuth 0, the spins
#    S_i = a_i m_i² have azimuths 0 and `phi_12`, and J = L + S₁ + S₂. This gives the azimuth
#    ψ of J about L̂ and the angle β between Ĵ and L̂.
#
# 4. Line of sight. In axes with Ĵ along z,
#        N̂ = (0, sin θ_JN, cos θ_JN),  L̂ = (sin β cos ϕ_JL, sin β sin ϕ_JL, cos β).
#    The components of N̂ along L̂, along the part e₁ = (Ĵ - cos β L̂) / sin β of Ĵ normal to
#    L̂, and along e₂ = L̂ × e₁ = (sin ϕ_JL, -cos ϕ_JL, 0) are
#        N̂·L̂  = cos θ_JN cos β + sin θ_JN sin β sin ϕ_JL
#        N̂·e₁ = cos θ_JN sin β - sin θ_JN cos β sin ϕ_JL
#        N̂·e₂ = -sin θ_JN cos ϕ_JL.
#    The first is cos(iota). The other two give the azimuth λ of N̂ about L̂, measured from Ĵ.
#
# 5. Output frame. N̂ is at azimuth ψ + λ from spin 1 and must end up at π/2 - phase, so
#    spin 1 is at azimuth π/2 - phase - ψ - λ and spin 2 is `phi_12` ahead of it.

"""
    is_aligned(a, tilt)

Whether a spin of magnitude `a` and angle `tilt` to the orbital angular momentum is aligned
or anti-aligned (or zero). Compares with the rounded double, not the `Irrational`, because
bilby tests `tilt in [0, np.pi]`.

The tests are strict `<` comparisons against `floatmin` rather than `==`. For real numbers they
agree with exact equality, but dual numbers break `==` ties with their partials, which would send
a differentiated aligned input down the singular precessing path.
"""
function is_aligned(a::Number, tilt::Number)
    tiny = floatmin(Float64)
    return (abs(a) < tiny) | (abs(tilt) < tiny) | (abs(tilt - Float64(π)) < tiny)
end

"""
    aligned_spins_to_lal_frame(theta_jn, a_1, tilt_1, a_2, tilt_2) -> (; iota, s1x, s1y, s1z, s2x, s2y, s2z)

LAL-frame components for spins that are (anti-)aligned with L: the inclination is `theta_jn`
and only the z components are non-zero.
"""
function aligned_spins_to_lal_frame(
    theta_jn::Number,
    a_1::Number,
    tilt_1::Number,
    a_2::Number,
    tilt_2::Number,
)
    s1z = a_1 * cos(tilt_1)
    s2z = a_2 * cos(tilt_2)
    z = zero(s1z + s2z)
    return (; iota = theta_jn, s1x = z, s1y = z, s1z, s2x = z, s2y = z, s2z)
end

"""
    _azimuth(x, y)

Azimuth of the vector `(x, y)`, or zero with zero derivatives when the vector vanishes. The
comparisons are strict for the reason given in [`is_aligned`](@ref).
"""
function _azimuth(x::Number, y::Number)
    tiny = floatmin(Float64)
    vanishes = (abs(x) < tiny) & (abs(y) < tiny)
    return atan(ifelse(vanishes, zero(y), y), ifelse(vanishes, one(x), x))
end

"""
    transform_precessing_initial_conditions(theta_jn, phi_jl, tilt_1, tilt_2, phi_12, a_1, a_2,
                                            mass_1, mass_2, f_ref, phase)
        -> (; iota, s1x, s1y, s1z, s2x, s2y, s2z)

Inclination and Cartesian spins of a precessing binary from its angles relative to the total
angular momentum. The results agree with LAL's
`XLALSimInspiralTransformPrecessingNewInitialConditions`. Masses are in solar masses and
`f_ref` is the GW reference frequency in Hz; angles are in radians. The returned spins are
dimensionless components in the LAL source frame, where L̂ is the z axis and the line of sight
N̂ has inclination `iota` and azimuth `π/2 - phase`.

The orbital angular momentum is the nonspinning 1PN expression at `v₀ = (π M f_ref)^(1/3)`.
When N̂ is (anti-)parallel to L̂ its azimuth is undefined; the direction of Ĵ is used then.
"""
function transform_precessing_initial_conditions(
    theta_jn::Number,
    phi_jl::Number,
    tilt_1::Number,
    tilt_2::Number,
    phi_12::Number,
    a_1::Number,
    a_2::Number,
    mass_1::Number,
    mass_2::Number,
    f_ref::Number,
    phase::Number,
)
    sin_tilt_1, cos_tilt_1 = sincos(tilt_1)
    sin_tilt_2, cos_tilt_2 = sincos(tilt_2)
    sin_phi_12, cos_phi_12 = sincos(phi_12)
    sin_theta_jn, cos_theta_jn = sincos(theta_jn)
    sin_phi_jl, cos_phi_jl = sincos(phi_jl)

    # Angular momenta in units of M² (steps 2 and 3).
    mass = mass_1 + mass_2
    eta = mass_1 * mass_2 / mass^2
    v0 = cbrt(π * mass * MTSUN_SI * f_ref)
    orbital = eta / v0 * (1 + (3 / 2 + eta / 6) * v0^2)
    spin_1 = a_1 * (mass_1 / mass)^2
    spin_2 = a_2 * (mass_2 / mass)^2
    jx = spin_1 * sin_tilt_1 + spin_2 * sin_tilt_2 * cos_phi_12
    jy = spin_2 * sin_tilt_2 * sin_phi_12
    jz = orbital + spin_1 * cos_tilt_1 + spin_2 * cos_tilt_2

    # Norms of planar vectors are projections onto their own azimuth, which unlike `hypot`
    # keeps derivatives finite when the vector vanishes.
    azimuth_j = _azimuth(jx, jy)
    j = sqrt(jx^2 + jy^2 + jz^2)
    sin_beta = (jx * cos(azimuth_j) + jy * sin(azimuth_j)) / j
    cos_beta = jz / j

    # Line of sight relative to L̂ (step 4).
    n_l = cos_theta_jn * cos_beta + sin_theta_jn * sin_beta * sin_phi_jl
    n_1 = cos_theta_jn * sin_beta - sin_theta_jn * cos_beta * sin_phi_jl
    n_2 = -sin_theta_jn * cos_phi_jl
    azimuth_n = _azimuth(n_1, n_2)
    iota = atan(n_1 * cos(azimuth_n) + n_2 * sin(azimuth_n), n_l)

    # Spins in the output frame (step 5).
    azimuth_1 = π / 2 - phase - azimuth_j - azimuth_n
    sin_azimuth_1, cos_azimuth_1 = sincos(azimuth_1)
    sin_azimuth_2, cos_azimuth_2 = sincos(azimuth_1 + phi_12)
    components = promote(
        iota,
        a_1 * sin_tilt_1 * cos_azimuth_1,
        a_1 * sin_tilt_1 * sin_azimuth_1,
        a_1 * cos_tilt_1,
        a_2 * sin_tilt_2 * cos_azimuth_2,
        a_2 * sin_tilt_2 * sin_azimuth_2,
        a_2 * cos_tilt_2,
    )
    return NamedTuple{(:iota, :s1x, :s1y, :s1z, :s2x, :s2y, :s2z)}(components)
end

"""
    spins_to_lal_frame(p::NamedTuple, f_ref) -> (; iota, s1x, s1y, s1z, s2x, s2y, s2z)

bilby's `bilby_to_lalsimulation_spins` for a parameter `NamedTuple` with detector-frame
`mass_1`, `mass_2` (solar masses), `theta_jn`, `phase`, and optional (default 0) `a_1`, `a_2`,
`tilt_1`, `tilt_2`, `phi_12`, `phi_jl`. Aligned spins select the exact aligned result; otherwise
[`transform_precessing_initial_conditions`](@ref) is used.
"""
function spins_to_lal_frame(p::NamedTuple, f_ref::Number)
    a_1, a_2 = get(p, :a_1, 0.0), get(p, :a_2, 0.0)
    tilt_1, tilt_2 = get(p, :tilt_1, 0.0), get(p, :tilt_2, 0.0)
    aligned = is_aligned(a_1, tilt_1) & is_aligned(a_2, tilt_2)
    aligned_result = aligned_spins_to_lal_frame(p.theta_jn, a_1, tilt_1, a_2, tilt_2)
    # Eager numeric selection evaluates both paths. Substitute the nonsingular
    # precessing regression configuration before evaluating the inactive path.
    inputs = (
        p.theta_jn,
        get(p, :phi_jl, 0.0),
        tilt_1,
        tilt_2,
        get(p, :phi_12, 0.0),
        a_1,
        a_2,
        p.mass_1,
        p.mass_2,
        f_ref,
        p.phase,
    )
    safe = (0.4, 2.5, 0.7, 1.9, 1.1, 0.6, 0.4, 36.0, 29.0, 50.0, 1.3)
    selected = map(
        (x, fallback) -> ifelse(aligned, oftype(float(x), fallback), x),
        inputs,
        safe,
    )
    precessing_result = transform_precessing_initial_conditions(selected...)
    return map(Base.Fix1(_select_promoted, aligned), aligned_result, precessing_result)
end

# Promote both branches first so that `ifelse` is type stable when only one is a dual number.
_select_promoted(condition::Bool, a, b) = ifelse(condition, promote(a, b)...)
