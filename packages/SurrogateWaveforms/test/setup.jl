# fatou-ignore-file unused-import: imports serve @testitem scopes via the snippets
using TestItems

# Evaluated afresh in each test item, including mutable fixtures and dummy types.
@testsnippet Common begin
    using Test
    using SurrogateWaveforms

    const FIXTURE_DIR = joinpath((@__DIR__), "..", "..", "..", "reference", "surrogates")
    const MODEL_PARAMS = (
        NRSur7dq4 = SurrogateWaveforms.NRSur7dq4Params(),
        NRSur7dq4v2 = SurrogateWaveforms.NRSur7dq4v2Params(),
    )
end

# References that share no conversion code with the package: Cartesian binaries as in
# `AbstractWaveformsTests.surrogate_parameters` (q = m1/m2, spins in the LAL source frame), scaled
# and evaluated directly with the dimensionless kernel.
@testsnippet CartesianReference begin
    using AbstractWaveforms
    using AbstractWaveformsTests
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

    # Modes (s, strain) of a Cartesian binary, with the gwtools constants.
    function cartesian_modes(c, g; dt)
        seconds = 4.925491025543576e-6 * c.total_mass
        metres = 299792458.0 * seconds
        r = SurrogateWaveforms.inertial_modes(
            g.surrogate,
            c.mass_ratio,
            c.spin_1,
            c.spin_2;
            ℓmax = g.ℓmax,
            f_ref = g.fref * seconds,
            f_low = g.fmin * seconds,
            dt = dt / seconds,
        )
        distance = c.luminosity_distance * 1.0e6 * 3.085677581491367e16
        return (; t = r.t .* seconds, modes = r.modes .* (metres / distance))
    end
end

# Agreement with gwsurrogate. Its integrator makes larger errors than the one here, so waveforms are
# compared by their mismatch in third-generation noise instead of sample by sample. Nothing is
# maximized: a shift in time or phase counts as a difference.
@testsnippet DetectorMismatch begin
    using AbstractWaveforms: planck_window
    using AbstractWaveformsTests: detector_whitening, mismatch
    using FFTW: rfft
    using GWNoise: InterpolatedPSD

    const MAX_MISMATCH = 1.0e-4

    # `h` has one column per polarization, on a uniform time grid of step `dt` (s).
    function test_mismatch(actual, expected, dt)
        n = size(expected, 1)
        window = planck_window(n, dt; start_width = 0.1 * n * dt, end_width = 0.005)
        f = range(0.0; step = inv(n * dt), length = n ÷ 2 + 1)
        a, b = rfft(window .* actual, 1), rfft(window .* expected, 1)
        @testset "$name" for name in (:ET_COBA_15km, :cosmic_explorer_strain)
            curve = InterpolatedPSD(name; interpolation = :loglog)
            W = detector_whitening(f, curve; fmin = 5.0, fmax = 2048.0)
            @test mismatch(a, b, W, f; maximize = :none) <= MAX_MISMATCH
        end
    end

    # The same for dimensionless modes, each at its own times, for a binary of 100 solar masses.
    function test_mode_mismatch((t, modes), (t_expected, expected), ℓmax)
        seconds = 100 * SurrogateWaveforms.MSUN_IN_SECONDS
        first_time = max(t[1], t_expected[1])
        last_time = min(t[end], t_expected[end])
        times = range(first_time, last_time; step = 1 / 4096 / seconds)
        polarizations = map(((t, modes), (t_expected, expected))) do (t, modes)
            h = SurrogateWaveforms.mode_sum(
                SurrogateWaveforms.spline_columns(collect(times), t, modes),
                ℓmax,
                0.7,
                0.3,
            )
            [real.(h) -imag.(h)]
        end
        return test_mismatch(polarizations..., 1 / 4096)
    end
end
