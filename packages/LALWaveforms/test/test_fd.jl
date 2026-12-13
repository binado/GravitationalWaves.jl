using TestItems

@testsnippet Setup_fd begin
    using AbstractWaveformsTests
end

@testitem "fd" setup = [Common, Setup_fd] begin
    LW = LALWaveforms
    f = range(0, 1024; step = 0.25)
    p = (mass_1 = 36.0, mass_2 = 29.0, luminosity_distance = 500.0, theta_jn = 0.4, phase = 1.3)

    @testset "struct layout" begin
        @test sizeof(LW.LIGOTimeGPS) == 8
        @test sizeof(LW.LALUnit) == 30
        @test fieldoffset(LW.COMPLEX16Sequence, 2) == 8
        @test sizeof(LW.COMPLEX16FrequencySeries) == 128
        offs = ntuple(i -> fieldoffset(LW.COMPLEX16FrequencySeries, i), 6)
        @test offs == (0, 64, 72, 80, 88, 120)
    end

    @testset "shape and masking" begin
        s = LALWaveformGenerator("IMRPhenomD"; minimum_frequency = 30.0, maximum_frequency = 500.0)
        h = s(f, p)
        @test h == hphc_fd(f, p, s)
        band = FrequencySeries(h[161:801, :]; frequencies = f[161:801], start_time = 0, channels = (:plus, :cross))
        @test validate_parameters(frequencies(band), p, s) === nothing
        @test parent(s(band, p)) == parent(band)
        @test h[:, 1] isa Vector{ComplexF64} && h[:, 2] isa Vector{ComplexF64}
        @test length(h[:, 1]) == length(h[:, 2]) == length(f)
        out = (f .< 30.0) .| (f .> 500.0)
        @test all(iszero, h[:, 1][out]) && all(iszero, h[:, 2][out])
        @test any(!iszero, h[:, 1][.!out])
    end

    @testset "default maximum frequency is the end of the grid" begin
        h = hphc_fd(f, p, LALWaveformGenerator(:IMRPhenomD))
        h2 = hphc_fd(f, p, LALWaveformGenerator(:IMRPhenomD; maximum_frequency = last(f)))
        @test h[:, 1] == h2[:, 1] && h[:, 2] == h2[:, 2]
    end

    @testset "errors" begin
        @test_throws LALError LALWaveformGenerator("NotAnApproximant")
        s = LALWaveformGenerator("IMRPhenomD")
        @test_throws ArgumentError hphc_fd(f, merge(p, (spin = 1.0,)), s)
        @test_throws ArgumentError hphc_fd(f, (mass_1 = 1.0,), s)
        @test_throws ArgumentError hphc_fd(range(1.1, 1024; step = 0.25), p, s)
        @test_throws ArgumentError hphc_fd(range(0, 1024; step = -0.25), p, s)
        @test_throws LALError hphc_fd(f, merge(p, (mass_2 = -1.0,)), s)
        @test validate_parameters(f, p, s) === nothing
        @test_throws ArgumentError validate_parameters(f, merge(p, (spin = 1.0,)), s)
        @test_throws ArgumentError validate_parameters(range(1.1, 1024; step = 0.25), p, s)
        # A failure must not poison the next call.
        @test any(!iszero, hphc_fd(f, p, s)[:, 1])
    end

    @testset "show" begin
        @test sprint(show, LALWaveformGenerator("IMRPhenomD"; maximum_frequency = 300)) ==
            "LALWaveformGenerator(\"IMRPhenomD\"; reference_frequency=50.0, minimum_frequency=20.0, maximum_frequency=300.0)"
    end

    @testset "generator interface" begin
        g = LALWaveformGenerator(; approximant = :IMRPhenomXPHM, reference_frequency = 30)
        @test approximant(g) == "IMRPhenomXPHM"
        @test reference_frequency(g) == 30.0
        @test minimum_frequency(g) == 20.0
        @test maximum_frequency(g) === nothing
        @test supports_mode_array(g) && !is_differentiable(g)
        @test supports_frequency_domain(g) && !supports_time_domain(g)
        @test !supports_tides(g) && !supports_amplitude_phase(g)
        @test spin_support(g) === :precessing
        @test spin_support(LALWaveformGenerator("IMRPhenomD")) === :aligned
        @test spin_support(LALWaveformGenerator("TaylorF2")) === :aligned
        @test spin_support(LALWaveformGenerator("TaylorT4")) === :none
        @test supports_frequency_domain(LALWaveformGenerator("TaylorT4"))
        @test LW.spin_support_symbol(1) === :precessing
        @test LW.spin_support_symbol(4) === :precessing
    end
end
