# Spin-frame conversions.
#
# Provenance: `transform_precessing_initial_conditions` was derived from published definitions,
# as set out below, by an AI model that did not open the LALSimulation source or the previous
# implementation while writing it. Its training data may include LALSimulation. The conventions
# that the sources do not give were fixed by comparing numbers: the output of the previous
# implementation, run as a black box, and of LAL.
#
# Derivation (G = c = 1, unit vectors L̂ along the orbital angular momentum, Ĵ along the total
# angular momentum and N̂ along the line of sight):
#
# 1. Angles, from Table E1 of Romero-Shaw et al. (arXiv:2006.00714), in the symbols of the
#    `Symbolic` convention:
#      - θᵢ (`tilt_i`) is the angle between spin i and L̂;
#      - ϕ₁₂ (`phi_12`) is the azimuth of spin 2 minus that of spin 1 about L̂;
#      - θ_JN (`theta_jn`) is the angle between Ĵ and N̂;
#      - ϕ_JL (`phi_jl`) is the azimuth of L̂ about Ĵ.
#    The table gives neither the sense of the two differences nor the origin of ϕ_JL. The senses
#    above, and N̂ at azimuth π/2 about Ĵ, are conventions fixed numerically.
#
# 2. Orbital angular momentum, from Kidder (gr-qc/9506022). For total mass M, reduced mass μ
#    and symmetric mass ratio η, his nonspinning 1PN expression is
#        L = μ |x × v| [1 + (1 - 3η) v²/2 + (3 + η) M/r]                      (Eq. 2.9b).
#    His 1PN equations of motion (nonspinning part of Eq. 4.5) give ω² = (M/r³) [1 - (3 - η) M/r] for a circular orbit. With
#    v₀ = (M ω)^(1/3), M in seconds, and ω = π f_ref, half the GW angular frequency, this inverts to M/r = v₀² [1 + (1 - η/3) v₀²], so
#        μ r² ω = (μ M / v₀) [1 - (2 - 2η/3) v₀²],
#    and, as v² = M/r = v₀² at leading order inside the bracket,
#        L = (μ M / v₀) [1 + (3/2 + η/6) v₀²].
#
# 3. Total angular momentum. In the orbital axes, with L̂ along z and spin 1 at azimuth 0, the
#    spins 𝐒ᵢ = mᵢ² 𝛘ᵢ, with |𝛘ᵢ| = aᵢ, have azimuths 0 and ϕ₁₂, and 𝐉 = 𝐋 + 𝐒₁ + 𝐒₂. Call β and
#    ψ the polar angle and azimuth of 𝐉 (Eq. 2.8) in these axes.
#
# 4. Line of sight. In axes with Ĵ along z, N̂ has polar angle θ_JN and azimuth π/2, and L̂ has
#    polar angle β and azimuth ϕ_JL. The orbital axes follow from two requirements:
#      - R_y(β) R_z(π - ϕ_JL) takes L̂ to z: the first rotation brings L̂ to azimuth π, the
#        second tips it by β onto z. It takes Ĵ to polar angle β and azimuth 0.
#      - R_z(ψ) then takes Ĵ to its azimuth ψ, leaving L̂ on z.
#    So N̂ has orbital components R_z(ψ) R_y(β) R_z(π - ϕ_JL) N̂_J.
#
# 5. Output frame. It shares the z axis with the orbital axes and has N̂ at azimuth π/2 - ϕ_c,
#    where ϕ_c is `phase`, another convention fixed numerically. With α the azimuth of N̂ in the orbital axes, all vectors turn by
#    R_z(π/2 - ϕ_c - α), and ι is the polar angle of N̂.
#
# 6. When N̂ is (anti-)parallel to L̂, α is undefined. It is then taken as the limit from larger
#    θ_JN if parallel, and from smaller θ_JN if anti-parallel: the azimuth of ±∂N̂/∂θ_JN.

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
    _azimuth(𝐯)

Azimuth of `𝐯`, or zero with zero derivatives when `𝐯` is along z. The comparisons are strict for
the reason given in [`is_aligned`](@ref).
"""
function _azimuth(𝐯::SVector{3})
    x, y, _ = 𝐯
    tiny = floatmin(Float64)
    vanishes = (abs(x) < tiny) & (abs(y) < tiny)
    return atan(ifelse(vanishes, zero(y), y), ifelse(vanishes, one(x), x))
end

"""
    _polar_angle(𝐯)

Angle between `𝐯` and the z axis. The transverse norm is a projection onto the azimuth of `𝐯`,
which unlike `hypot` keeps derivatives finite when `𝐯` is along z.
"""
function _polar_angle(𝐯::SVector{3})
    x, y, z = 𝐯
    sinϕ, cosϕ = sincos(_azimuth(𝐯))
    return atan(x * cosϕ + y * sinϕ, z)
end

"""
    _line_of_sight_angles(N̂, ∂N̂) -> (ι, α)

Polar angle and azimuth of the unit vector `N̂`. Within rounding of the z axis the azimuth of `N̂`
is noise, so `α` is that of `∂N̂`, the direction in which `N̂` moves as `theta_jn` grows, reversed
near the negative z axis (step 6). `ι` is measured along `α`, so that its derivative with respect
to `theta_jn` stays correct there; it can leave `[0, π]` by rounding.
"""
function _line_of_sight_angles(N̂::SVector{3}, ∂N̂::SVector{3})
    x, y, z = N̂
    # N̂ comes out of three rotations, so "along z" means within a few ulps of 1.
    tol = 16 * eps(one(x))
    along_z = (abs(x) < tol) & (abs(y) < tol)
    α = _azimuth(ifelse.(along_z, sign(z) .* ∂N̂, N̂))
    sinα, cosα = sincos(α)
    ρ = x * cosα + y * sinα
    # Not `atan(ρ, z)`: rounding can make ρ slightly negative, which would give ι ≈ -π at z < 0.
    ι = ifelse(z > 0, atan(ρ, z), oftype(ρ + z, π) - atan(ρ, -z))
    return ι, α
end

"""
    _direction(θ, ϕ)

Unit vector with polar angle `θ` and azimuth `ϕ`.
"""
function _direction(θ::Number, ϕ::Number)
    sinθ, cosθ = sincos(θ)
    sinϕ, cosϕ = sincos(ϕ)
    return SVector(sinθ * cosϕ, sinθ * sinϕ, cosθ)
end

"""
    _Ry(θ)

Rotation of vectors by `θ` about the y axis, taking z towards x.
"""
function _Ry(θ::Number)
    s, c = sincos(θ)
    return @SMatrix [c 0 s; 0 1 0; -s 0 c]
end

"""
    _Rz(ϕ)

Rotation of vectors by `ϕ` about the z axis, taking x towards y.
"""
function _Rz(ϕ::Number)
    s, c = sincos(ϕ)
    return @SMatrix [c -s 0; s c 0; 0 0 1]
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
`mass_1`, `mass_2` and `f_ref` must be positive and finite, or an `ArgumentError` is thrown.

When N̂ is (anti-)parallel to L̂ its azimuth is undefined. The result is then the limit from
larger `theta_jn` if parallel, and from smaller `theta_jn` if anti-parallel.

Where Ĵ is parallel to L̂ (aligned or zero spins) the transform is not differentiable in the spin
magnitudes and tilts: the derivatives are finite, but those with respect to `a_2` and `tilt_2`
need not equal a one-sided derivative. [`spins_to_lal_frame`](@ref) takes the aligned path for
exactly aligned spins.
"""
function transform_precessing_initial_conditions(
    θ_JN::Number,
    ϕ_JL::Number,
    θ₁::Number,
    θ₂::Number,
    ϕ₁₂::Number,
    a₁::Number,
    a₂::Number,
    m₁::Number,
    m₂::Number,
    f_ref::Number,
    ϕ_c::Number,
)
    _require_positive("mass_1", m₁)
    _require_positive("mass_2", m₂)
    _require_positive("f_ref", f_ref)

    # Dimensionless spins in the orbital axes.
    𝛘₁ = a₁ * _direction(θ₁, zero(ϕ₁₂))
    𝛘₂ = a₂ * _direction(θ₂, ϕ₁₂)

    # Total angular momentum in units of M² (steps 2 and 3).
    M = m₁ + m₂
    η = m₁ * m₂ / M^2
    v₀ = cbrt(π * M * MTSUN_SI * f_ref)
    𝐋 = SVector(0, 0, η / v₀ * (1 + (3 / 2 + η / 6) * v₀^2))
    𝐉 = 𝐋 + (m₁ / M)^2 * 𝛘₁ + (m₂ / M)^2 * 𝛘₂
    β, ψ = _polar_angle(𝐉), _azimuth(𝐉)

    # π in the type of the inputs: π / 2 alone would limit BigFloat inputs to Float64 precision.
    π_T = oftype(ψ + ϕ_JL + ϕ_c, π)

    # Line of sight, turned from the axes of 𝐉 to the orbital axes (step 4).
    Q = _Rz(ψ) * _Ry(β) * _Rz(π_T - ϕ_JL)
    N̂ = Q * _direction(θ_JN, π_T / 2)
    ∂N̂ = Q * _direction(θ_JN + π_T / 2, π_T / 2)
    ι, α = _line_of_sight_angles(N̂, ∂N̂)

    # Turn about L̂ until the line of sight is at azimuth π/2 - ϕ_c (step 5).
    R = _Rz(π_T / 2 - ϕ_c - α)
    components = promote(ι, (R * 𝛘₁)..., (R * 𝛘₂)...)
    return NamedTuple{(:iota, :s1x, :s1y, :s1z, :s2x, :s2y, :s2z)}(components)
end

"""
    spins_to_lal_frame(p::NamedTuple, f_ref) -> (; iota, s1x, s1y, s1z, s2x, s2y, s2z)

bilby's `bilby_to_lalsimulation_spins` for a parameter `NamedTuple` with detector-frame
`mass_1`, `mass_2` (solar masses), `theta_jn`, `phase`, and optional (default 0) `a_1`, `a_2`,
`tilt_1`, `tilt_2`, `phi_12`, `phi_jl`. Aligned spins select the exact aligned result; otherwise
[`transform_precessing_initial_conditions`](@ref) is used.

When both spins are aligned or zero, the derivatives of `iota` and of the in-plane components
with respect to the tilts, and to a zero magnitude, are zero, unlike the one-sided derivatives.
No joint gradient exists there.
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
