using TestItems

@testsnippet Setup_acceptance_reference begin
    using Test
    using FFTW
    using AbstractWaveforms: planck_window
    import SurrogateWaveforms
    import SurrogatePyCallWaveforms
    using AbstractWaveformsTests

    # The native surrogates against upstream gwsurrogate (through PyCall) as the reference generator.
    # Local only: needs the pinned Python environment and the model data, see
    # packages/SurrogatePyCallWaveforms/README.md and `just test-reference-surrogates`.
    const F_REF = 25.0
    # Rows inside the surrogates' calibrated range (mass ratio <= 4, stellar-mass BBH).
    const IDS = (
        "bbh_equal",
        "bbh_unequal",
        "bbh_aligned",
        "bbh_antialigned",
        "bbh_precessing",
    )
    # The integrators differ, so modes agree to the error of upstream's and not to rounding.
    const MODE_RTOL = 0.05
    # Peak-relative times: the inspiral's last 0.1 s, merger and a short ringdown.
    const TIMES = range(-0.1, 0.01; step = 1 / 2048)
    const WINDOW = planck_window(
        length(TIMES),
        step(TIMES);
        start_width = 0.02,
        end_width = 0.005,
    )
end

@testitem "SurrogateWaveforms against gwsurrogate" tags = [
    :integration,
    :reference,
    :python,
    :slow,
] setup = [Setup_acceptance_reference, CartesianReference] begin
    for (model, ℓmax) in ((:NRSur7dq4, 4), (:NRSur7dq4v2, 5))
        @testset "$model" begin
            surrogate = SurrogateWaveforms.PrecessingSurrogate(model)
            native = SurrogateWaveforms.PrecessingGenerator(surrogate; ℓmax, fref = F_REF)
            reference = SurrogatePyCallWaveforms.PyCallGenerator(
                model;
                path = SurrogateWaveforms.data_path(model),
                ℓmax,
                fref = F_REF,
            )

            # Signed modes, on the model grid, a fixed time step and explicit times.
            cases = applicable_cases(native, reference; ids = IDS)
            labels = Tuple((l, m) for l in 2:ℓmax for m in (-l):l)
            for (id, case) in cases
                cartesian = AbstractWaveformsTests.surrogate_parameters(case)
                source = CBCParameters(bilby_parameters(cartesian, F_REF))
                @testset "prepared components: $id" for p in (
                        SurrogateWaveforms.waveform_parameters(native, source),
                        SurrogatePyCallWaveforms.waveform_parameters(reference, source),
                    )
                    @test p.mass_ratio ≈ cartesian.mass_ratio
                    @test p.inclination ≈ cartesian.inclination
                    @test collect(p.spin_1) ≈ collect(cartesian.spin_1) atol = 1.0e-14
                    @test collect(p.spin_2) ≈ collect(cartesian.spin_2) atol = 1.0e-14
                end
                @testset "modes: $id" begin
                    for evaluate in (
                            g -> spherical_modes(source, g),
                            g -> spherical_modes(source, g; dt = 1 / 2048),
                            g -> spherical_modes(TIMES, source, g),
                        )
                        expected = evaluate(reference)
                        actual = evaluate(native)
                        @test actual.t ≈ expected.t
                        @test actual.mode_indices == expected.mode_indices == labels
                        # Upstream's C++ spline mis-evaluates isolated points in the last coorbital
                        # interval; shape and finiteness are still checked for every sample.
                        tscale = cartesian.total_mass * SurrogateWaveforms.MSUN_IN_SECONDS
                        keep = expected.t .<= surrogate.coorbital.t[end - 1] * tscale
                        @test any(keep)
                        AbstractWaveformsTests.check_pointwise(
                            actual.modes[keep, :],
                            expected.modes[keep, :];
                            rtol = MODE_RTOL,
                        )
                    end
                end
            end

            # Beyond the trained range the port must extrapolate close to upstream.
            @testset "extrapolation" begin
                path = SurrogateWaveforms.data_path(model)
                opts = (; ℓmax, fref = F_REF, extrapolate = true)
                wide = (
                    SurrogateWaveforms.PrecessingGenerator(surrogate; opts...),
                    SurrogatePyCallWaveforms.PyCallGenerator(model; path, opts...),
                )
                source = CBCParameters((;
                    mass_1 = 75.0,
                    mass_2 = 15.0,
                    a_1 = 0.9,
                    a_2 = 0.85,
                    tilt_1 = 0.9,
                    tilt_2 = 2.0,
                    phi_12 = 0.7,
                    phi_jl = 1.1,
                    luminosity_distance = 500.0,
                    theta_jn = 0.6,
                    phase = 0.4,
                ))
                actual, expected = map(g -> spherical_modes(TIMES, source, g), wide)
                AbstractWaveformsTests.check_pointwise(
                    actual.modes,
                    expected.modes;
                    rtol = MODE_RTOL,
                )
            end

            # Windowed polarizations compared through the physical rfft.
            test_reference(
                native,
                reference,
                cases;
                grid = TIMES,
                parameters = case -> CBCParameters(bilby_parameters(
                    AbstractWaveformsTests.surrogate_parameters(case),
                    F_REF,
                )),
                prepare = h -> WINDOW .* h,
                max_mismatch = 2.0e-4,
            )
        end
    end
end
