using TestItems

@testsnippet Setup_conversion begin
    using AbstractWaveformsTests

    using GWSourceParameters
    using Random
end

@testitem "conversion" setup = [Common, Setup_conversion] begin
    LW = LALWaveforms
    base = (
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
    )
    spinning = merge(
        base,
        (a_1 = 0.0, a_2 = 0.0, tilt_1 = 0.0, tilt_2 = 0.0, phi_12 = 0.0, phi_jl = 0.0),
    )

    @testset "aligned branch is exact" begin
        p = merge(spinning, (a_1 = 0.3, a_2 = 0.2, tilt_2 = Float64(π)))
        s = LW.bilby_to_lalsimulation_spins(p, 50.0)
        @test s.iota == 0.4
        @test (s.s1x, s.s1y, s.s2x, s.s2y) == (0.0, 0.0, 0.0, 0.0)
        @test s.s1z == 0.3
        @test s.s2z == 0.2 * cos(Float64(π)) == -0.2
    end

    @testset "zero spin magnitude counts as aligned" begin
        p = merge(spinning, (a_2 = 0.5, tilt_1 = 1.0))
        @test LW.bilby_to_lalsimulation_spins(p, 50.0).s1z == 0.0
    end

    @testset "LAL branch agrees with aligned for non-precessing input" begin
        p = merge(spinning, (a_1 = 0.3, a_2 = 0.2, tilt_2 = Float64(π)))
        a = LW.bilby_to_lalsimulation_spins(p, 50.0)
        b = LW.transform_precessing(p, 50.0)
        for k in keys(a)
            @test getproperty(a, k) ≈ getproperty(b, k) atol = 1.0e-12
        end
    end

    @testset "precessing input goes through LAL" begin
        p = merge(
            base,
            (a_1 = 0.6, a_2 = 0.4, tilt_1 = 0.7, tilt_2 = 1.9, phi_12 = 1.1, phi_jl = 2.5),
        )
        s = LW.bilby_to_lalsimulation_spins(p, 50.0)
        @test hypot(s.s1x, s.s1y, s.s1z) ≈ 0.6
        @test hypot(s.s2x, s.s2y, s.s2z) ≈ 0.4
    end

    @testset "pure-Julia port agrees with LAL" begin
        rng = Random.Xoshiro(20260416)
        worst = 0.0
        for _ in 1:500
            p = (
                mass_1 = 5 + 70rand(rng),
                mass_2 = 1 + 20rand(rng),
                luminosity_distance = 100.0,
                theta_jn = π * rand(rng),
                phase = 2π * rand(rng),
                a_1 = rand(rng),
                a_2 = rand(rng),
                tilt_1 = π * rand(rng),
                tilt_2 = π * rand(rng),
                phi_12 = 2π * rand(rng),
                phi_jl = 2π * rand(rng),
            )
            f_ref = 10 + 90rand(rng)
            lal = LW.transform_precessing(p, f_ref)
            port = GWSourceParameters.spins_to_lal_frame(p, f_ref)
            worst = max(worst, maximum(abs, collect(values(lal)) .- collect(values(port))))
        end
        @test worst < 1.0e-12
    end
end

@testsnippet Setup_preparation begin
    using GWSourceParameters

    const foreign_calls = Ref(0)
    # Stands in for the waveform and spin-frame functions; it ignores their arguments.
    function count_foreign_call()
        foreign_calls[] += 1
        return Cint(-1)
    end

    const BASE = (
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
    )
    const PRECESSING = (
        a_1 = 0.6,
        a_2 = 0.4,
        tilt_1 = 0.7,
        tilt_2 = 1.9,
        phi_12 = 1.1,
        phi_jl = 2.5,
    )
    numbers(p) = [
        getfield(p, name)
        for name in fieldnames(typeof(p))
        if name !== :generator
    ]
end

@testitem "waveform_parameters" setup = [Common, Setup_preparation] begin
    LW = LALWaveforms
    aligned = LALWaveformGenerator("IMRPhenomD")
    precessing = LALWaveformGenerator("IMRPhenomXPHM"; reference_frequency = 30.0)

    @testset "LAL arguments" begin
        source = merge(
            BASE,
            PRECESSING,
            (eccentricity = 0.1, lambda_1 = 400.0, lambda_2 = 300.0),
        )
        p = @inferred waveform_parameters(precessing, CBCParameters(source))
        @test all(x -> x isa Float64, numbers(p))
        @test isconcretetype(typeof(p)) && !ismutabletype(typeof(p))
        @test p.mass_1 == 36.0 * GWSourceParameters.MSUN_SI
        @test p.mass_2 == 29.0 * GWSourceParameters.MSUN_SI
        @test p.luminosity_distance == 500.0 * 1.0e6 * GWSourceParameters.PC_SI
        @test (p.phase, p.eccentricity) == (1.3, 0.1)
        @test (p.lambda_1, p.lambda_2) == (400.0, 300.0)
        frame = GWSourceParameters.spins_to_lal_frame(source, 30.0)
        for name in keys(frame)
            @test getfield(p, name) ≈ frame[name] atol = 1.0e-12
        end
        # The spin frame depends on the reference frequency of the generator.
        other = LALWaveformGenerator("IMRPhenomXPHM"; reference_frequency = 60.0)
        @test waveform_parameters(other, source).iota != p.iota

        plain = waveform_parameters(aligned, BASE)
        @test all(iszero, (plain.eccentricity, plain.lambda_1, plain.lambda_2))
        @test plain.iota == 0.4
    end

    @testset "input forms" begin
        for extra in ((;), PRECESSING, (eccentricity = 0.1,), (lambda_1 = 1.0,))
            θ = merge(BASE, extra)
            p = waveform_parameters(precessing, θ)
            @test waveform_parameters(precessing, CBCParameters(θ)) === p
            # Keys that do not describe the source are ignored.
            @test waveform_parameters(precessing, merge(θ, (ra = 1.2, dec = 0.4))) === p
            @test waveform_parameters(precessing, p) === p
        end
        magnitudes = merge(BASE, (a_1 = 0.3, a_2 = 0.2, tilt_2 = Float64(π)))
        signed = merge(BASE, (chi_1 = 0.3, chi_2 = -0.2))
        @test waveform_parameters(aligned, signed) ===
            waveform_parameters(aligned, magnitudes)
        # Narrow spin types keep the exact anti-aligned tilt, so the aligned branch is taken.
        narrow = CBCParameters(36.0, 29.0, 500.0, 0.4, 1.3, AlignedSpins(0.3f0, -0.2f0))
        p = waveform_parameters(aligned, narrow)
        @test (p.s1z, p.s2z) == (Float64(0.3f0), Float64(-0.2f0))

        masses = (chirp_mass = chirp_mass(36.0, 29.0), mass_ratio = mass_ratio(36.0, 29.0))
        converted = waveform_parameters(
            aligned,
            merge(Base.structdiff(BASE, (mass_1 = 0, mass_2 = 0)), masses),
        )
        reference = waveform_parameters(aligned, BASE)
        @test converted.mass_1 ≈ reference.mass_1 && converted.mass_2 ≈ reference.mass_2
        @test waveform_parameters(aligned, merge(BASE, masses)) === reference
    end

    @testset "errors" begin
        @test_throws ArgumentError waveform_parameters(aligned, (mass_1 = 1.0,))
        @test_throws ArgumentError waveform_parameters(
            aligned,
            Base.structdiff(BASE, (phase = 0,)),
        )
        @test_throws InconsistentParametersError waveform_parameters(
            aligned,
            merge(BASE, (chirp_mass = 1.0,)),
        )
        @test_throws MethodError waveform_parameters(aligned, collect(values(BASE)))
    end

    @testset "another generator" begin
        for D in (FrequencyDomain, TimeDomain)
            g = LALWaveformGenerator{D}("IMRPhenomD")
            p = waveform_parameters(g, BASE)
            for other in (
                    LALWaveformGenerator{D}("IMRPhenomD"; reference_frequency = 30.0),
                    LALWaveformGenerator{D}("IMRPhenomXAS"),
                    LALWaveformGenerator{D}("IMRPhenomD"; pn_phase_order = 4),
                    LALWaveformGenerator{D === TimeDomain ? FrequencyDomain : TimeDomain}(
                        "IMRPhenomD",
                    ),
                )
                @test_throws ArgumentError waveform_parameters(other, p)
            end
        end
        fd = LALWaveformGenerator("IMRPhenomD")
        td = LALWaveformGenerator("IMRPhenomT")
        p = waveform_parameters(fd, BASE)
        @test_throws ArgumentError hphc(p, td; dt = 1 / 4096)
        @test_throws ArgumentError hphc(0:0.25:256, waveform_parameters(td, BASE), fd)
    end

    @testset "spin support" begin
        for D in (FrequencyDomain, TimeDomain)
            spinless = LALWaveformGenerator{D}("TaylorT4")
            g = LALWaveformGenerator{D}("IMRPhenomD")
            @test spin_support(spinless) === :none && spin_support(g) === :aligned
            for spins in ((chi_1 = 0.1,), (chi_2 = -0.1,), (a_2 = 0.1,), PRECESSING)
                @test_throws ArgumentError waveform_parameters(spinless, merge(BASE, spins))
            end
            for spins in (PRECESSING, (a_1 = 0.1, tilt_1 = 0.5), (a_2 = 0.1, tilt_2 = 3.0))
                @test_throws ArgumentError waveform_parameters(g, merge(BASE, spins))
            end
            # A tilt without magnitude is no spin.
            for h in (spinless, g)
                p = waveform_parameters(h, merge(BASE, (tilt_1 = 0.5, tilt_2 = 0.5)))
                @test all(iszero, (p.s1x, p.s1y, p.s1z, p.s2x, p.s2y, p.s2z))
            end
        end
    end

    @testset "tides and eccentricity reach LAL" begin
        for (name, D) in (("IMRPhenomD", FrequencyDomain), ("IMRPhenomT", TimeDomain))
            g = LALWaveformGenerator{D}(name)
            p = waveform_parameters(g, merge(BASE, (lambda_1 = 10.0,)))
            err = try
                D === TimeDomain ? hphc(p, g; dt = 1 / 4096) : hphc(0:0.25:256, p, g)
                nothing
            catch e
                e
            end
            @test err isa LALError
            @test err.errno == 22
            q = waveform_parameters(g, merge(BASE, (eccentricity = 0.1,)))
            @test q.eccentricity == 0.1
        end
    end

    @testset "invalid sources never enter LAL" begin
        fns = LW.lal()
        fake = @cfunction(count_foreign_call, Cint, ())
        replaced = (
            :XLALSimInspiralChooseFDWaveform,
            :XLALSimInspiralFD,
            :XLALSimInspiralChooseTDWaveform,
            :XLALSimInspiralTD,
            :XLALSimInspiralTransformPrecessingNewInitialConditions,
        )
        f = 0:0.25:256
        dt = 1 / 4096
        generators = [
            LALWaveformGenerator{D}(name)
            for D in (FrequencyDomain, TimeDomain)
            for name in ("IMRPhenomXPHM", "IMRPhenomT")
        ]
        try
            LW.STATE[] = LW.LALFunctions((
                name in replaced ? fake : getfield(fns, name)
                for name in fieldnames(LW.LALFunctions)
            )...)
            for g in generators
                evaluate(p) = domain(g) == TimeDomain ? hphc(p, g; dt) : hphc(f, p, g)
                spins = spin_support(g) === :precessing ? PRECESSING : (;)
                foreign_calls[] = 0
                for value in (-1.0, 0.0, Inf, -Inf, NaN), key in (:mass_1, :mass_2)
                    bad = merge(BASE, spins, NamedTuple{(key,)}((value,)))
                    @test_throws ArgumentError evaluate(bad)
                    @test_throws ArgumentError waveform_parameters(g, bad)
                end
                # Valid sources that overflow as Float64 SI values.
                for bad in (
                        (mass_1 = big"1e1000",),
                        (mass_1 = 1.0e300,),
                        (luminosity_distance = big"1e1000",),
                    )
                    source = CBCParameters(merge(BASE, spins, bad))
                    @test_throws ArgumentError evaluate(source)
                    @test_throws ArgumentError waveform_parameters(g, source)
                end
                @test foreign_calls[] == 0
                # The replacement functions are the ones a valid source reaches.
                @test_throws LALError evaluate(merge(BASE, spins))
                @test foreign_calls[] == 1
            end
        finally
            LW.STATE[] = fns
        end
    end
end
