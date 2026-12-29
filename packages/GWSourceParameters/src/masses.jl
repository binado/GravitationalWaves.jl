# Mass conversions ported from bilby/gw/conversion.py (MIT, see LICENSE.bilby). Operation
# order and exponent literals mirror the Python source so results agree bit for bit where libm
# does. Python's `**` always calls `pow`, whereas Julia lowers `x^3` to `x*x*x`, so powers above
# 2 use float literals (`3.0`, `5.0`) where bilby writes `** 3`, `** 5`.

"""
    chirp_mass(m₁, m₂)

Chirp mass `(m₁m₂)^(3/5) / (m₁+m₂)^(1/5)`.
"""
chirp_mass(m₁::Number, m₂::Number) = (m₁ * m₂)^0.6 / (m₁ + m₂)^0.2

"""
    total_mass(m₁, m₂)
"""
total_mass(m₁::Number, m₂::Number) = m₁ + m₂

"""
    mass_ratio(m₁, m₂)

`m₂ / m₁`. Not reordered: it is ≤ 1 only when `m₁ ≥ m₂`.
"""
mass_ratio(m₁::Number, m₂::Number) = m₂ / m₁

"""Primary-to-secondary mass ratio Q = m₁/m₂ ≥ 1 for ordered masses."""
inverse_mass_ratio(m₁::Number, m₂::Number) = m₁ / m₂

"""
    symmetric_mass_ratio(m₁, m₂)

`m₁m₂ / (m₁+m₂)²`, clamped to its maximum 1/4 as bilby does to absorb rounding.
"""
symmetric_mass_ratio(m₁::Number, m₂::Number) = min((m₁ * m₂) / (m₁ + m₂)^2, 1 / 4)

"""
    reduced_mass(m₁, m₂)
"""
reduced_mass(m₁::Number, m₂::Number) = m₁ * m₂ / (m₁ + m₂)

"""
    masses_from_total(M, q) -> (m₁, m₂)

Note the argument order is the reverse of bilby's signature, which is keyword-called.
"""
function masses_from_total(M::Number, q::Number)
    m₁ = M / (1 + q)
    m₂ = m₁ * q
    return m₁, m₂
end

"""
    total_from_chirp(ℳ, q)
"""
function total_from_chirp(ℳ::Number, q::Number)
    return ℳ * (1 + q)^1.2 / q^0.6
end

"""
    masses_from_chirp(ℳ, q) -> (m₁, m₂)
"""
function masses_from_chirp(ℳ::Number, q::Number)
    total = total_from_chirp(ℳ, q)
    return masses_from_total(total, q)
end

"""
    symmetric_from_chirp(ℳ, M)
"""
function symmetric_from_chirp(ℳ::Number, M::Number)
    return (ℳ / M)^(5 / 3)
end

"""
    ratio_from_symmetric(η)

Root with `q ≤ 1`. NaN for `η > 1/4`, as in bilby.
"""
function ratio_from_symmetric(η::Number)
    temp = 1 / η / 2 - 1
    return temp - (temp^2 - 1)^0.5
end

"""
    ratio_from_m1(m₁, ℳ)

Solve `ℳ = m₁ q^(3/5) / (1+q)^(1/5)` for `q` (closed-form cubic root).
"""
function ratio_from_m1(m₁::Number, ℳ::Number)
    temp = (ℳ / m₁)^5.0
    root = 3^0.5 * (27 * temp^2 - 4 * temp^3.0)^0.5 + 9 * temp
    return (2 / 3 / root)^(1 / 3) * temp + (root / (2 * 3^2))^(1 / 3)
end

"""
    ratio_from_m2(m₂, ℳ)

Same solve with `m₂`, which yields `1/q` because the chirp mass is symmetric.
"""
function ratio_from_m2(m₂::Number, ℳ::Number)
    return 1 / ratio_from_m1(m₂, ℳ)
end

"""
    detector_mass(m_source, z)

`m_source * (1 + z)`.
"""
detector_mass(m_source::Number, z::Number) = m_source * (1 + z)

"""
    source_mass(m_detector, z)

`m_detector / (1 + z)`.
"""
source_mass(m_detector::Number, z::Number) = m_detector / (1 + z)
