# fatou-ignore-file unused-import: imports serve @testitem scopes via the Setup snippet
using TestItems

@testsnippet Setup_parameters begin
    using AbstractWaveforms: mode_angles, polarizations, polarizations!
    using FFTW
    using ForwardDiff
    using GWSourceParameters: PrecessingSpins

    const SURROGATE = SurrogateWaveforms.PrecessingSurrogate(:NRSur7dq4)
    const GENERATOR = SurrogateWaveforms.PrecessingGenerator(
        SURROGATE;
        reference_frequency = 25.0,
    )
    const AT_START = SurrogateWaveforms.PrecessingGenerator(
        SURROGATE;
        reference_frequency = 0.0,
    )
    const DT = 1 / 2048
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
    near(x, y; tol) = maximum(abs, x .- y) <= tol * maximum(abs, y)
end

@testitem "prepared components" setup = [Common, CartesianReference, Setup_parameters] begin
    @testset "aligned" begin
        p = (@inferred waveform_parameters(AT_START, ALIGNED)).values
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
        p = (@inferred waveform_parameters(GENERATOR, PRECESSING)).values
        @test p.mass_ratio == 2
        # lalsimulation 6.2.1, SimInspiralTransformPrecessingNewInitialConditions.
        iota = 0.3992168384980816
        spin_1 = (-0.44603497405390746, -0.14815255301710403, 0.37296598096239864)
        spin_2 = (-0.237680562754261, -0.38757373839924886, -0.20807341827357123)
        @test p.inclination ≈ iota atol = 1.0e-12
        @test collect(p.spin_1) ≈ collect(spin_1) atol = 1.0e-12
        @test collect(p.spin_2) ≈ collect(spin_2) atol = 1.0e-12
        # The fixture conversion used below inverts the same LAL values.
        cartesian = (;
            total_mass = 60.0,
            mass_ratio = 2.0,
            spin_1,
            spin_2,
            luminosity_distance = 500.0,
            inclination = iota,
            phi_ref = PRECESSING.phase,
        )
        fixture = bilby_parameters(cartesian, 25.0)
        for name in keys(PRECESSING)
            @test fixture[name] ≈ PRECESSING[name] atol = 1.0e-11
        end
    end

    @testset "mode angles" begin
        for params in (ALIGNED, PRECESSING)
            prepared = waveform_parameters(GENERATOR, params)
            angles = (prepared.values.inclination, π / 2 - params.phase)
            for p in (params, CBCParameters(params), prepared)
                @test mode_angles(p, GENERATOR) == angles
            end
        end
    end
end

@testitem "modes against Cartesian references" setup = [
    Common,
    CartesianReference,
    Setup_parameters,
] begin
    cases = default_cases()
    # Every case has unequal masses, so a reversed ratio fails here.
    @testset "$id, reference_frequency = $(g.reference_frequency)" for (id, g) in (
            ("bbh_unequal", GENERATOR),
            ("bbh_aligned", GENERATOR),
            ("bbh_aligned", AT_START),
            ("bbh_antialigned", GENERATOR),
            ("bbh_antialigned", AT_START),
            ("bbh_precessing", GENERATOR),
        )
        cartesian = AbstractWaveformsTests.surrogate_parameters(cases[id])
        params = bilby_parameters(cartesian, g.reference_frequency)
        p = waveform_parameters(g, params).values
        @test p.mass_ratio ≈ cartesian.mass_ratio
        @test p.mass_ratio > 1
        @test p.inclination ≈ cartesian.inclination
        @test collect(p.spin_1) ≈ collect(cartesian.spin_1) atol = 1.0e-14
        @test collect(p.spin_2) ≈ collect(cartesian.spin_2) atol = 1.0e-14
        modes = SurrogateWaveforms.spherical_modes(params, g; dt = DT)
        expected = cartesian_modes(cartesian, g; dt = DT)
        @test near(modes.t, expected.t; tol = 1.0e-12)
        @test near(modes.modes, expected.modes; tol = 1.0e-10)
    end
end

@testitem "viewing angles" setup = [Common, CartesianReference, Setup_parameters] begin
    modes(p) = SurrogateWaveforms.spherical_modes(p, GENERATOR; dt = DT).modes
    for (name, value) in ((:theta_jn, 1.2), (:phase, 1.0))
        change = NamedTuple{(name,)}((value,))
        @test modes(merge(ALIGNED, change)) == modes(ALIGNED)
        @test !near(modes(merge(PRECESSING, change)), modes(PRECESSING); tol = 1.0e-3)
    end
end

@testitem "rejected parameters" setup = [Common, CartesianReference, Setup_parameters] begin
    t = range(-0.1; step = DT, length = 16)
    f = 0.0:0.5:256.0
    w = FourierTransformed(GENERATOR)
    series = hphc(t, ALIGNED, GENERATOR)
    spectrum = hphc(f, ALIGNED, w; time_samples = 4096)
    entries = (
        p -> waveform_parameters(GENERATOR, p),
        p -> waveform_parameters(w, p),
        p -> mode_angles(p, GENERATOR),
        p -> SurrogateWaveforms.spherical_modes(p, GENERATOR),
        p -> SurrogateWaveforms.spherical_modes(p, GENERATOR; dt = DT),
        p -> SurrogateWaveforms.spherical_modes(t, p, GENERATOR),
        p -> polarizations(t, p, GENERATOR),
        p -> polarizations!(zeros(length(t), 2), t, p, GENERATOR),
        p -> hphc(p, GENERATOR; dt = DT),
        p -> hphc(t, p, GENERATOR),
        p -> hphc!(zeros(length(t), 2), t, p, GENERATOR),
        p -> hphc!(similar(series), p, GENERATOR),
        p -> hphc(f, p, w; time_samples = 4096),
        p -> hphc!(zeros(ComplexF64, length(f), 2), f, p, w; time_samples = 4096),
        p -> hphc!(similar(spectrum), p, w),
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
        for entry in entries
            @test_throws ArgumentError entry(params)
            @test_throws string(name) entry(params)
        end
    end

    @testset "precession without a reference frequency" begin
        for p in (PRECESSING, CBCParameters(PRECESSING))
            @test_throws ArgumentError waveform_parameters(AT_START, p)
            @test_throws "reference_frequency" SurrogateWaveforms.spherical_modes(
                p,
                AT_START;
                dt = DT,
            )
        end
    end

    @testset "tides and eccentricity" begin
        for extra in ((; lambda_1 = 100.0), (; eccentricity = 0.1))
            @test_throws ArgumentError waveform_parameters(GENERATOR, merge(ALIGNED, extra))
        end
        plain = waveform_parameters(GENERATOR, ALIGNED)
        for extra in ((; lambda_1 = 0.0, lambda_2 = 0.0), (; eccentricity = 0.0))
            p = waveform_parameters(GENERATOR, merge(ALIGNED, extra))
            @test p.values == plain.values
        end
    end

    @testset "joint samples and unsupported types" begin
        p = waveform_parameters(GENERATOR, merge(ALIGNED, (; ra = 1.2, dec = 0.4)))
        @test p.values == waveform_parameters(GENERATOR, ALIGNED).values
        @test_throws MethodError waveform_parameters(GENERATOR, [1.0, 2.0])
    end
end

@testitem "named constructors" setup = [Common, CartesianReference, Setup_parameters] begin
    using AbstractWaveforms: approximant, minimum_frequency, reference_frequency
    models = ((:NRSur7dq4, NRSur7dq4, 4), (:NRSur7dq4v2, NRSur7dq4v2, 5))
    @testset "$name" for (name, constructor, ell_max) in models
        g = constructor(; reference_frequency = 25.0)
        @test g isa constructor
        @test approximant(g) == String(name)
        @test (g.ell_max, g.reference_frequency, g.minimum_frequency, g.extrapolate) ==
            (ell_max, 25.0, 0.0, false)
        path = SurrogateWaveforms.data_path(name)
        custom = constructor(;
            path,
            reference_frequency = 30.0,
            minimum_frequency = 28.0,
            ell_max = 2,
            extrapolate = true,
        )
        @test (custom.ell_max, custom.extrapolate) == (2, true)
        @test (reference_frequency(custom), minimum_frequency(custom)) == (30.0, 28.0)
        shared = SurrogateWaveforms.PrecessingGenerator(
            SurrogateWaveforms.PrecessingSurrogate(name);
            reference_frequency = 25.0,
        )
        @test hphc(ALIGNED, g; dt = DT) == hphc(ALIGNED, shared; dt = DT)
        @test_throws UndefKeywordError constructor()
    end
    # The data of one model must not be read with the fit parameters of the other.
    v1, v2 = SurrogateWaveforms.data_path.((:NRSur7dq4, :NRSur7dq4v2))
    @test_throws "NRSur7dq4v2" NRSur7dq4v2(; path = v1, reference_frequency = 25.0)
    @test_throws ArgumentError NRSur7dq4(; path = v2, reference_frequency = 25.0)
end

@testitem "trained range" setup = [Common, CartesianReference, Setup_parameters] begin
    extrapolating = SurrogateWaveforms.PrecessingGenerator(
        SURROGATE;
        reference_frequency = 25.0,
        extrapolate = true,
    )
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

    t = range(-0.1; step = DT, length = 32)
    @test_throws "extrapolate = true" hphc(t, first(untrained), GENERATOR)
    @test all(isfinite, parent(hphc(t, first(untrained), extrapolating)))
    # Derivatives exist on the edge of the trained range.
    loss(x) = 1.0e42 *
        sum(
            abs2,
            parent(hphc(
                t,
                merge(ALIGNED, (; mass_1 = x[1], mass_2 = 15.0, chi_1 = x[2])),
                GENERATOR,
            )),
        )
    @test all(isfinite, ForwardDiff.gradient(loss, [60.0, 0.8]))
end

@testitem "shared contracts" setup = [Common, CartesianReference, Setup_parameters] begin
    for params in (ALIGNED, PRECESSING)
        source = CBCParameters(params)
        other = SurrogateWaveforms.PrecessingGenerator(
            SURROGATE;
            reference_frequency = 30.0,
        )
        test_modes_td_contract(GENERATOR; params, source, other, dt = DT)
        test_modes_td_contract(
            GENERATOR;
            params,
            source,
            other,
            times = range(-0.2; step = DT, length = 64),
        )
        test_fourier_transformed_contract(
            FourierTransformed(GENERATOR; taper = (0.1, 0.005));
            params,
            source,
            other = FourierTransformed(other; taper = (0.1, 0.005)),
            grid = 0.0:0.5:512.0,
            time_samples = 4096,
        )
    end
end

@testitem "derivatives at zero spin" setup = [
    Common,
    CartesianReference,
    Setup_parameters,
] begin
    t = range(-0.1; step = DT, length = 32)
    loss(params, g) = 1.0e21 * sum(abs2, 1.0e21 .* parent(hphc(t, params, g)))
    equal = merge(ALIGNED, (; mass_1 = 30.0, mass_2 = 30.0))
    aligned(x) = loss(merge(equal, (; mass_1 = x[1], chi_1 = x[2], chi_2 = x[3])), AT_START)
    @test all(isfinite, ForwardDiff.gradient(aligned, [30.0, 0.0, 0.0]))
    precessing(x) = loss(merge(PRECESSING, (; a_1 = x[1], tilt_1 = x[2])), GENERATOR)
    @test all(isfinite, ForwardDiff.gradient(precessing, [0.0, 0.9]))
end
