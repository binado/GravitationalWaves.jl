using TestItems

@testsnippet Setup_parameters begin
    using AbstractWaveforms: hphc, hphc!, mode_angles, polarizations, polarizations!
    using GWSourceParameters: PrecessingSpins

    # Adapters around stand-ins for the models: preparation needs neither gwsurrogate nor data.
    const MODEL = pyimport("unittest.mock").MagicMock()
    generator(f_ref; extrapolate = false) = PyCallGenerator(
        MODEL,
        "NRSur7dq4",
        2,
        f_ref,
        0.0,
        extrapolate,
    )
    const GENERATOR = generator(25.0)
    const AT_START = generator(0.0)
    const ALIGNED = (;
        mass_1 = 40.0,
        mass_2 = 20.0,
        chi_1 = 0.4,
        chi_2 = -0.3,
        luminosity_distance = 500.0,
        theta_jn = 0.6,
        phase = 0.4,
    )
    const PRECESSING = (;
        mass_1 = 40.0,
        mass_2 = 20.0,
        a_1 = 0.6,
        a_2 = 0.5,
        tilt_1 = 0.9,
        tilt_2 = 2.0,
        phi_12 = 0.7,
        phi_jl = 1.1,
        luminosity_distance = 500.0,
        theta_jn = 0.6,
        phase = 0.4,
    )
    # lalsimulation 6.2.1, SimInspiralTransformPrecessingNewInitialConditions, at 25 Hz.
    const LAL_FRAME = (;
        inclination = 0.3992168384980816,
        spin_1 = [-0.44603497405390746, -0.14815255301710403, 0.37296598096239864],
        spin_2 = [-0.237680562754261, -0.38757373839924886, -0.20807341827357123],
    )
end

@testitem "prepared components" setup = [Common, CartesianReference, Setup_parameters] begin
    @testset "aligned" begin
        p = waveform_parameters(AT_START, ALIGNED).values
        @test p.total_mass == 60
        @test p.mass_ratio == 2
        @test p.spin_1 === (0.0, 0.0, 0.4)
        @test p.spin_2 === (0.0, 0.0, -0.3)
        @test p.inclination == ALIGNED.theta_jn
        @test p.phi_ref == ALIGNED.phase
        # Magnitudes and tilts of 0 or π describe the same spins.
        spins = PrecessingSpins(0.4, 0.3, 0.0, π, 0.7, 1.1)
        source = CBCParameters(CBCParameters(ALIGNED); spins)
        for g in (AT_START, GENERATOR)
            @test waveform_parameters(g, source).values == p
        end
    end

    @testset "precessing" begin
        p = waveform_parameters(GENERATOR, PRECESSING).values
        @test p.mass_ratio == 2
        @test p.inclination ≈ LAL_FRAME.inclination atol = 1.0e-12
        @test collect(p.spin_1) ≈ LAL_FRAME.spin_1 atol = 1.0e-12
        @test collect(p.spin_2) ≈ LAL_FRAME.spin_2 atol = 1.0e-12
    end

    @testset "input forms" begin
        for params in (ALIGNED, PRECESSING)
            source = CBCParameters(params)
            prepared = waveform_parameters(GENERATOR, params)
            @test waveform_parameters(GENERATOR, source) == prepared
            @test waveform_parameters(GENERATOR, prepared) === prepared
            @test_throws ArgumentError waveform_parameters(generator(30.0), prepared)
            joint = merge(params, (; ra = 1.2, dec = 0.4))
            @test waveform_parameters(GENERATOR, joint) == prepared
            for p in (params, source, prepared)
                @test mode_angles(p, GENERATOR) ==
                    (prepared.values.inclination, π / 2 - params.phase)
            end
        end
    end
end

@testitem "upstream arguments" setup = [Common, CartesianReference, Setup_parameters] begin
    MODEL.return_value = (
        [0.0, 1.0],
        Dict((2, m) => ComplexF64[1, 2im] for m in -2:2),
        nothing,
    )
    tscale = 60 * 4.925491025543576e-6
    for p in (
            PRECESSING,
            CBCParameters(PRECESSING),
            waveform_parameters(GENERATOR, PRECESSING),
        )
        r = spherical_modes(p, GENERATOR; dt = 1 / 2048)
        # PyCall converts the recorded call to a tuple of arguments and keywords.
        (q, spin_1, spin_2), kwargs = MODEL.call_args
        @test q == 2
        @test spin_1 ≈ LAL_FRAME.spin_1 atol = 1.0e-12
        @test spin_2 ≈ LAL_FRAME.spin_2 atol = 1.0e-12
        @test kwargs["f_ref"] ≈ 25 * tscale
        @test kwargs["f_low"] == 0
        @test kwargs["dt"] ≈ 1 / 2048 / tscale
        # The initial frame is upstream's default.
        @test kwargs["precessing_opts"] == Dict("init_orbphase" => 0.0)
        @test r.t ≈ [0, tscale]
        @test r.modes[:, 1] ≈
            [1, 2im] .* (tscale * 299792458.0 / (500.0e6 * 3.085677581491367e16))
    end
end

@testitem "trained range" setup = [Common, CartesianReference, Setup_parameters] begin
    extrapolating = generator(25.0; extrapolate = true)
    ratio(params, q) = merge(params, (; mass_1 = 10.0 * q, mass_2 = 10.0))
    accepted = (
        ratio(ALIGNED, 4),
        merge(ALIGNED, (; chi_1 = 0.8, chi_2 = -0.8)),
        merge(PRECESSING, (; a_1 = 0.8, a_2 = 0.8)),
    )
    untrained = (
        ratio(ALIGNED, 5),
        ratio(PRECESSING, 6),
        merge(ALIGNED, (; chi_1 = 0.9)),
        merge(ALIGNED, (; chi_2 = -0.9)),
        merge(PRECESSING, (; a_1 = 0.9)),
        merge(PRECESSING, (; a_2 = 1.0)),
    )
    for params in accepted
        @test waveform_parameters(GENERATOR, params).values ==
            waveform_parameters(extrapolating, params).values
    end
    for params in untrained, p in (params, CBCParameters(params))
        @test_throws ArgumentError waveform_parameters(GENERATOR, p)
        @test_throws "extrapolate = true" waveform_parameters(GENERATOR, p)
        @test waveform_parameters(extrapolating, p).generator === extrapolating
    end
    for g in (GENERATOR, extrapolating), params in (ALIGNED, PRECESSING)
        @test_throws ArgumentError waveform_parameters(g, ratio(params, 7))
        @test_throws "extrapolation limit" waveform_parameters(g, ratio(params, 7))
    end
end

@testitem "rejected parameters" setup = [Common, CartesianReference, Setup_parameters] begin
    t = range(-0.1; step = 1 / 2048, length = 16)
    native = SurrogateWaveforms.PrecessingGenerator(
        SurrogateWaveforms.PrecessingSurrogate(:NRSur7dq4);
        reference_frequency = 25.0,
    )
    entries(g) = (
        p -> waveform_parameters(g, p),
        p -> mode_angles(p, g),
        p -> spherical_modes(p, g),
        p -> spherical_modes(t, p, g),
        p -> polarizations(t, p, g),
        p -> polarizations!(zeros(length(t), 2), t, p, g),
        p -> hphc(p, g; dt = 1 / 2048),
        p -> hphc(t, p, g),
        p -> hphc!(zeros(length(t), 2), t, p, g),
    )
    legacy = (;
        spin_1 = (0.0, 0.0, 0.4),
        spin_2 = (0.0, 0.0, -0.3),
        inclination = 0.6,
        phi_ref = 0.4,
        init_quat = (1.0, 0.0, 0.0, 0.0),
        init_orbphase = 0.0,
    )
    @testset "$name" for name in keys(legacy)
        params = merge(ALIGNED, NamedTuple{(name,)}((legacy[name],)))
        for g in (GENERATOR, native), entry in entries(g)
            @test_throws ArgumentError entry(params)
            @test_throws string(name) entry(params)
        end
    end

    @testset "precession without a reference frequency" begin
        for p in (PRECESSING, CBCParameters(PRECESSING))
            @test_throws ArgumentError waveform_parameters(AT_START, p)
            @test_throws "reference_frequency" spherical_modes(p, AT_START)
        end
    end

    @testset "tides and eccentricity" begin
        for extra in ((; lambda_1 = 100.0), (; eccentricity = 0.1))
            @test_throws ArgumentError waveform_parameters(GENERATOR, merge(ALIGNED, extra))
        end
        plain = waveform_parameters(GENERATOR, ALIGNED)
        for extra in ((; lambda_1 = 0.0, lambda_2 = 0.0), (; eccentricity = 0.0))
            @test waveform_parameters(GENERATOR, merge(ALIGNED, extra)) == plain
        end
    end

    @test_throws MethodError waveform_parameters(GENERATOR, [1.0, 2.0])
end
