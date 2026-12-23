using TestItems

@testsnippet Setup_parameters begin
    using ForwardDiff

    const F = range(0, 512; step = 0.25)
    const BBH = (
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
        a_1 = 0.3,
        a_2 = 0.1,
        tilt_1 = 0.0,
        tilt_2 = Float64(π),
    )
    const BNS = (
        mass_1 = 1.5,
        mass_2 = 1.3,
        luminosity_distance = 100.0,
        theta_jn = 0.4,
        phase = 1.3,
        lambda_1 = 400.0,
        lambda_2 = 300.0,
    )
    generators() = (
        TaylorF2(; minimum_frequency = 20.0),
        IMRPhenomD(; minimum_frequency = 20.0),
        IMRPhenomXAS(; minimum_frequency = 20.0),
        IMRPhenomXAS_NRTidalv3(; minimum_frequency = 20.0),
    )
end

@testitem "input forms agree" setup = [Common, Setup_parameters] begin
    import AbstractWaveforms: polarizations, polarizations!

    source = CBCParameters(BBH)
    aligned = CBCParameters(source; spins = AlignedSpins(source.spins))
    # A joint sample keeps its detector keys.
    joint = merge(BBH, (; ra = 1.2, dec = 0.4))
    cases = Any[(g, joint, (source, aligned)) for g in generators()]
    tidal = IMRPhenomXAS_NRTidalv3(; minimum_frequency = 20.0)
    push!(cases, (tidal, BNS, (CBCParameters(BNS),)))
    for (g, named, sources) in cases
        prepared = @inferred waveform_parameters(g, named)
        @test isconcretetype(typeof(prepared)) && !ismutabletype(typeof(prepared))
        @test all(s -> waveform_parameters(g, s) === prepared, sources)
        @test (@inferred waveform_parameters(g, prepared)) === prepared
        h = polarizations(F, named, g)
        a = amplitude_phase(F, named, g)
        for p in (named, sources..., prepared)
            @test (@inferred polarizations(F, p, g)) == h
            @test (@inferred polarizations!(fill!(similar(h), NaN), F, p, g)) == h
            @test (@inferred amplitude_phase(F, p, g)) == a
            buffers = (fill(NaN, length(F)), fill(NaN, length(F)))
            @test (@inferred amplitude_phase!(buffers..., F, p, g)) == a
        end
    end
end

@testitem "exact narrowing and rejected physics" setup = [Common, Setup_parameters] begin
    # Zero values of the components a model drops are accepted, and nonzero ones throw.
    function rejects(g, bad)
        for p in (bad, CBCParameters(bad))
            @test_throws ArgumentError waveform_parameters(g, p)
            @test_throws ArgumentError hphc(F, p, g)
            @test_throws ArgumentError hphc!(zeros(ComplexF64, length(F), 2), F, p, g)
            @test_throws ArgumentError amplitude_phase(F, p, g)
            @test_throws ArgumentError amplitude_phase!(
                zeros(length(F)),
                zeros(length(F)),
                F,
                p,
                g,
            )
        end
        return nothing
    end
    signed = merge(
        Base.structdiff(BBH, (; a_1 = 0, a_2 = 0, tilt_1 = 0, tilt_2 = 0)),
        (; chi_1 = 0.3, chi_2 = -0.1),
    )
    zeros_only = merge(BBH, (; eccentricity = 0.0, lambda_1 = 0.0, lambda_2 = 0.0))
    for g in generators()
        expected = hphc(F, signed, g)
        for p in (BBH, zeros_only)
            @test hphc(F, p, g) == expected
            @test hphc(F, CBCParameters(p), g) == expected
        end
        rejects(g, merge(BBH, (; tilt_1 = 0.7)))
        rejects(g, merge(BBH, (; eccentricity = 0.1)))
    end
    for g in generators()[1:3], tides in ((; lambda_1 = 1.0), (; lambda_2 = 1.0))
        rejects(g, merge(BBH, tides))
    end
end

@testitem "cutoff and grid checks" setup = [Common, Setup_parameters] begin
    # Every form fails before it writes.
    function rejects(f, params, g)
        for p in (params, CBCParameters(params), waveform_parameters(g, params))
            @test_throws ArgumentError hphc(f, p, g)
            h = fill(complex(NaN, NaN), length(f), 2)
            @test_throws ArgumentError hphc!(h, f, p, g)
            @test all(isnan, h)
            g isa Union{IMRPhenomXP, IMRPhenomXPHM} && continue
            @test_throws ArgumentError amplitude_phase(f, p, g)
            amplitude, phase = fill(NaN, length(f)), fill(NaN, length(f))
            @test_throws ArgumentError amplitude_phase!(amplitude, phase, f, p, g)
            @test all(isnan, amplitude) && all(isnan, phase)
        end
        return nothing
    end
    # The intrinsic cutoffs of a binary this heavy lie below the 20 Hz starting frequency.
    heavy = merge(BBH, (; mass_1 = 5000.0, mass_2 = 5000.0))
    taylorf2, phenoms... = generators()
    @test any(!iszero, hphc(F, heavy, taylorf2))
    for g in phenoms
        rejects(F, heavy, g)
        # A grid between the cutoff and the configured maximum misses the band.
        p = waveform_parameters(g, merge(BBH, (; mass_1 = 180.0, mass_2 = 120.0)))
        @test all(iszero, hphc(300.0:1.0:400.0, p, g))
    end
    for model in (
            TaylorF2,
            IMRPhenomD,
            IMRPhenomXAS,
            IMRPhenomXAS_NRTidalv3,
            IMRPhenomXP,
            IMRPhenomXPHM,
        )
        g = model(; minimum_frequency = 20.0, maximum_frequency = 512.0)
        rejects(0.0:1.0:10.0, BBH, g)
        rejects(0.0:1.0:20.0, BBH, g)
    end
    for g in generators()
        rejects(range(-1.0; step = 1.0, length = 100), BBH, g)
        rejects(range(0.0; step = 1.0, length = 1), BBH, g)
        # The grid ends below, then at, the starting frequency.
        rejects(0.0:1.0:10.0, BBH, g)
        rejects(0.0:1.0:20.0, BBH, g)
    end
end

@testitem "ForwardDiff at parameter bounds" setup = [Common, Setup_parameters] begin
    # Partials break comparison ties, in either direction, and must not reject a valid source.
    names = (:mass_1, :mass_2, :chi_1, :chi_2, :lambda_1, :lambda_2)
    fixed = (; luminosity_distance = 500.0, theta_jn = 0.4, phase = 1.3)
    for g in generators()
        n = supports_tides(g) ? 6 : 4
        function power(x)
            p = merge(NamedTuple{names[1:n]}(Tuple(x)), fixed)
            return 1.0e44 * sum(abs2, hphc(F, p, g))
        end
        for x in ([30.0, 30.0, 0.0, 0.0, 0.0, 0.0], [1000.0, 1.0, 0.0, 0.0, 0.0, 0.0])
            for sign in (1, -1)
                @test all(
                    isfinite,
                    ForwardDiff.gradient(y -> power(sign .* y), sign .* x[1:n]),
                )
            end
        end
    end
end

@testitem "Precessing ForwardDiff at parameter bounds" setup = [
    Common,
    Setup_parameters,
] begin
    fixed = (; luminosity_distance = 500.0, theta_jn = 0.4, phase = 1.3)
    aligned = (:mass_1, :mass_2, :chi_1, :chi_2)
    precessing = (:mass_1, :mass_2, :a_1, :a_2, :tilt_1, :tilt_2)
    for g in (IMRPhenomXP(), IMRPhenomXPHM())
        for (names, x) in (
                (aligned, [30.0, 30.0, 0.0, 0.0]),
                (aligned, [36.0, 29.0, 0.3, -0.2]),
                (aligned, [1000.0, 1.0, 0.0, 0.0]),
                (precessing, [30.0, 30.0, 0.0, 0.0, 0.0, 0.0]),
                (precessing, [30.0, 30.0, 0.0, 0.0, 0.7, 1.9]),
                (precessing, [36.0, 29.0, 0.3, 0.2, 0.0, Float64(π)]),
                (precessing, [30.0, 30.0, 0.3, 0.2, 0.7, 1.9]),
            )
            function power(y)
                p = merge(NamedTuple{names}(Tuple(y)), fixed)
                return 1.0e44 * sum(abs2, hphc(F, p, g))
            end
            # Partials of either sign must not reject a valid source.
            for sign in (1, -1)
                @test all(isfinite, ForwardDiff.gradient(y -> power(sign .* y), sign .* x))
            end
        end
    end
end

@testitem "CBCParameters ForwardDiff" setup = [Common, Setup_parameters] begin
    g = IMRPhenomD(; minimum_frequency = 20.0)
    function typed_power(x)
        p = CBCParameters(;
            chirp_mass = x[1],
            mass_ratio = x[2],
            chi_1 = x[3],
            chi_2 = 0.1,
            luminosity_distance = 500.0,
            theta_jn = 0.4,
            phase = 1.3,
        )
        return sum(abs2, hphc(F, p, g))
    end
    function named_power(x)
        p = (;
            chirp_mass = x[1],
            mass_ratio = x[2],
            a_1 = x[3],
            a_2 = 0.1,
            luminosity_distance = 500.0,
            theta_jn = 0.4,
            phase = 1.3,
        )
        return sum(abs2, hphc(F, p, g))
    end
    x = [28.0, 0.8, 0.3]
    @test ForwardDiff.gradient(typed_power, x) ≈ ForwardDiff.gradient(named_power, x)
end
