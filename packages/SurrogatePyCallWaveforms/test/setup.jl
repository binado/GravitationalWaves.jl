# fatou-ignore-file unused-import: imports serve @testitem scopes via the Common snippet
using TestItems

# Evaluated afresh in each test item, including mutable fixtures and dummy types.
@testsnippet Common begin
    using Test
    using PyCall
    import AbstractWaveforms
    import SurrogateWaveforms
    using SurrogatePyCallWaveforms: waveform_parameters
    using AbstractWaveformsTests: test_modes_td_contract
    using SurrogatePyCallWaveforms

    # Only checks that PyCall can import gwsurrogate; model data is resolved later. When this is false
    # the `ModelFixture` warns (errors with CI=true) and the `if READY` bodies record `@test_skip`.
    function python_ready()
        return try
            pyimport("gwsurrogate.surrogate")
            true
        catch err
            err isa InterruptException && rethrow()
            false
        end
    end
end

# Independent Cartesian references: this conversion shares no code with `GWSourceParameters`.
@testsnippet CartesianReference begin
    using GWSourceParameters: CBCParameters
    using LinearAlgebra: cross, dot, normalize

    # G Msun / c^3 of LAL, in seconds, for the angular momentum that defines bilby's angles.
    const LAL_MTSUN = 4.925490947641267e-6

    # Bilby parameters of a Cartesian binary at the reference frequency `f_ref` (Hz), from the
    # definition of the angles: J is the 1PN orbital angular momentum plus the spins.
    function bilby_parameters(c, f_ref)
        m1 = c.total_mass * c.mass_ratio / (1 + c.mass_ratio)
        m2 = c.total_mass / (1 + c.mass_ratio)
        base = (; mass_1 = m1, mass_2 = m2, c.luminosity_distance, phase = c.phi_ref)
        a, b = collect(c.spin_1), collect(c.spin_2)
        if iszero(a[1:2]) && iszero(b[1:2])
            return (; base..., theta_jn = c.inclination, chi_1 = a[3], chi_2 = b[3])
        end
        eta = m1 * m2 / (m1 + m2)^2
        v = cbrt(π * LAL_MTSUN * (m1 + m2) * f_ref)
        L = [0, 0, m1 * m2 / v * (1 + (3 / 2 + eta / 6) * v^2)]
        J = normalize(L + m1^2 * a + m2^2 * b)
        azimuth = π / 2 - c.phi_ref
        N = [
            sin(c.inclination) * cos(azimuth),
            sin(c.inclination) * sin(azimuth),
            cos(c.inclination),
        ]
        x = normalize(N - dot(N, J) * J)
        y = cross(J, x)
        a_1, a_2 = sqrt(dot(a, a)), sqrt(dot(b, b))
        return (;
            base...,
            theta_jn = acos(dot(J, N)),
            a_1,
            a_2,
            tilt_1 = acos(a[3] / a_1),
            tilt_2 = acos(b[3] / a_2),
            phi_12 = mod(atan(b[2], b[1]) - atan(a[2], a[1]), 2π),
            phi_jl = mod(atan(y[3], x[3]) + π / 2, 2π),
        )
    end
end
