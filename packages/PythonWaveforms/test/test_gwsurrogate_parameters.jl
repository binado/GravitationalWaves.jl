using TestItems

@testsnippet Setup_parameters begin
    using AbstractWaveforms: hphc, hphc!, mode_angles, polarizations, polarizations!
    using GWSourceParameters: PrecessingSpins
    using PythonCall: Py, pyconvert, pydict, pyimport, pylist
    using PythonWaveforms: waveform_parameters
    using SurrogateWaveforms: SurrogateWaveforms

    # Adapters around stand-ins for the models: preparation needs neither gwsurrogate nor data.
    const MODEL = pyimport("unittest.mock").MagicMock()
    generator(f_ref; extrapolate = false) = PyGWSurrogateGenerator(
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

@testitem "prepared components" tags = [:gwsurrogate] setup = [
    Common,
    CartesianReference,
    Setup_parameters,
] begin
    @testset "aligned" begin
        p = waveform_parameters(AT_START, ALIGNED)
        @test p.total_mass == 60
        @test p.mass_ratio == 2
        @test p.spin_1 === (0.0, 0.0, 0.4)
        @test p.spin_2 === (0.0, 0.0, -0.3)
        @test p.inclination == ALIGNED.theta_jn
        @test p.ϕref == ALIGNED.phase
        # Magnitudes and tilts of 0 or π describe the same spins.
        spins = PrecessingSpins(0.4, 0.3, 0.0, π, 0.7, 1.1)
        source = CBCParameters(CBCParameters(ALIGNED); spins)
        for g in (AT_START, GENERATOR)
            @test waveform_parameters(g, source) == p
        end
    end

    @testset "precessing" begin
        p = waveform_parameters(GENERATOR, PRECESSING)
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
            joint = merge(params, (; ra = 1.2, dec = 0.4))
            @test waveform_parameters(GENERATOR, joint) == prepared
            for p in (params, source)
                @test mode_angles(p, GENERATOR) ==
                    (prepared.inclination, π / 2 - params.phase)
            end
        end
    end
end

@testitem "upstream arguments" tags = [:gwsurrogate] setup = [
    Common,
    CartesianReference,
    Setup_parameters,
] begin
    MODEL.return_value = Py((
        pylist([0.0, 1.0]),
        pydict((2, m) => pylist(ComplexF64[1, 2im]) for m in -2:2),
        nothing,
    ))
    tscale = 60 * 4.925491025543576e-6
    for p in (PRECESSING, CBCParameters(PRECESSING))
        r = spherical_modes(p, GENERATOR; dt = 1 / 2048)
        arguments, keywords = MODEL.call_args
        kwargs = pyconvert(Dict{String, Any}, keywords)
        @test pyconvert(Float64, arguments[0]) == 2
        @test pyconvert(Vector{Float64}, arguments[1]) ≈ LAL_FRAME.spin_1 atol = 1.0e-12
        @test pyconvert(Vector{Float64}, arguments[2]) ≈ LAL_FRAME.spin_2 atol = 1.0e-12
        @test kwargs["f_ref"] ≈ 25 * tscale
        @test kwargs["f_low"] == 0
        @test kwargs["dt"] ≈ 1 / 2048 / tscale
        @test isnothing(kwargs["times"])
        # The initial frame is upstream's default.
        @test pyconvert(Dict{String, Float64}, keywords["precessing_opts"]) ==
            Dict("init_orbphase" => 0.0)
        @test r.t ≈ [0, tscale]
        @test r.modes[:, 1] ≈
            [1, 2im] .* (tscale * 299792458.0 / (500.0e6 * 3.085677581491367e16))
    end
end

@testitem "trained range" tags = [:gwsurrogate] setup = [
    Common,
    CartesianReference,
    Setup_parameters,
] begin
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
        @test waveform_parameters(GENERATOR, params) ==
            waveform_parameters(extrapolating, params)
    end
    for params in untrained, p in (params, CBCParameters(params))
        @test_throws ArgumentError waveform_parameters(GENERATOR, p)
        @test_throws "extrapolate = true" waveform_parameters(GENERATOR, p)
        @test waveform_parameters(extrapolating, p).mass_ratio >= 1
    end
    for g in (GENERATOR, extrapolating), params in (ALIGNED, PRECESSING)
        @test_throws ArgumentError waveform_parameters(g, ratio(params, 7))
        @test_throws "extrapolation limit" waveform_parameters(g, ratio(params, 7))
    end
end

@testitem "rejected parameters" tags = [:gwsurrogate] setup = [
    Common,
    CartesianReference,
    Setup_parameters,
] begin
    t = range(-0.1; step = 1 / 2048, length = 16)
    native = SurrogateWaveforms.PrecessingGenerator(
        SurrogateWaveforms.PrecessingSurrogate(:NRSur7dq4);
        fref = 25.0,
    )
    entries(g) = (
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
            @test_throws "fref" spherical_modes(p, AT_START)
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
