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

@testitem "CBCParameters match NamedTuple inputs" setup = [Common, Setup_parameters] begin
    precessing = CBCParameters(BBH)
    aligned = CBCParameters(precessing; spins = AlignedSpins(precessing.spins))
    for g in generators()
        @test validate_parameters(F, aligned, g) === nothing
        h = hphc(F, aligned, g)
        @test hphc!(similar(h), aligned, g) == h == hphc(F, BBH, g)
        a = amplitude_phase_fd(F, aligned, g)
        @test amplitude_phase_fd!(similar(a.amplitude), similar(a.phase), F, aligned, g) ==
            a ==
            amplitude_phase_fd(F, BBH, g)
        @inferred hphc(F, aligned, g)
        @inferred hphc!(similar(h), aligned, g)
        @inferred amplitude_phase_fd!(similar(a.amplitude), similar(a.phase), F, aligned, g)
    end

    g = IMRPhenomXAS_NRTidalv3(; minimum_frequency = 20.0)
    tidal = CBCParameters(BNS)
    @test validate_parameters(F, tidal, g) === nothing
    h = hphc(F, tidal, g)
    @test hphc!(similar(h), tidal, g) == h == hphc(F, BNS, g)
    a = amplitude_phase_fd(F, tidal, g)
    @test amplitude_phase_fd!(similar(a.amplitude), similar(a.phase), F, tidal, g) ==
        a ==
        amplitude_phase_fd(F, BNS, g)
    # NoTides is the zero-deformability limit.
    bbh = CBCParameters(merge(BNS, (lambda_1 = 0.0, lambda_2 = 0.0)))
    @test hphc(F, CBCParameters(bbh; tides = NoTides()), g) == hphc(F, bbh, g)
end

@testitem "CBCParameters reject unsupported physics" setup = [
    Common,
    Setup_parameters,
] begin
    precessing = CBCParameters(BBH)
    eccentric = CBCParameters(merge(BBH, (eccentricity = 0.0,)))
    tidal = CBCParameters(BNS)
    for g in generators()
        @test_throws MethodError hphc(F, precessing, g)
        @test_throws MethodError hphc!(zeros(ComplexF64, length(F), 2), F, precessing, g)
        @test_throws MethodError amplitude_phase_fd!(
            zeros(length(F)),
            zeros(length(F)),
            F,
            precessing,
            g,
        )
        @test_throws ArgumentError validate_parameters(F, precessing, g)
        @test_throws ArgumentError validate_parameters(F, eccentric, g)
    end
    for g in generators()[1:3]
        @test_throws MethodError hphc(F, tidal, g)
        @test_throws MethodError hphc!(zeros(ComplexF64, length(F), 2), F, tidal, g)
        @test_throws MethodError amplitude_phase_fd!(
            zeros(length(F)),
            zeros(length(F)),
            F,
            tidal,
            g,
        )
        @test_throws ArgumentError validate_parameters(F, tidal, g)
    end
    negative = CBCParameters(merge(BNS, (lambda_1 = -1.0,)))
    @test_throws ArgumentError validate_parameters(
        F,
        negative,
        IMRPhenomXAS_NRTidalv3(; minimum_frequency = 20.0),
    )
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
