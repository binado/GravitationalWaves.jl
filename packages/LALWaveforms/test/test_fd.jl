using TestItems

@testsnippet Setup_fd begin
    import AbstractWaveforms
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
        h = hphc(SpectralGrid(f), p, s)
        @test h == LW.hphc_fd(f, p, s)
        band = FrequencySeries(h[161:801, :]; frequencies = f[161:801], start_time = 0, channels = (:plus, :cross))
        @test validate_parameters(frequencies(band), p, s) === nothing
        @test parent(hphc(band, p, s)) == parent(band)
        @test h[:, 1] isa Vector{ComplexF64} && h[:, 2] isa Vector{ComplexF64}
        @test length(h[:, 1]) == length(h[:, 2]) == length(f)
        out = (f .< 30.0) .| (f .> 500.0)
        @test all(iszero, h[:, 1][out]) && all(iszero, h[:, 2][out])
        @test any(!iszero, h[:, 1][.!out])
    end

    @testset "default maximum frequency is the end of the grid" begin
        h = hphc(SpectralGrid(f), p, LALWaveformGenerator(:IMRPhenomD))
        h2 = hphc(SpectralGrid(f), p, LALWaveformGenerator(:IMRPhenomD; maximum_frequency = last(f)))
        @test h[:, 1] == h2[:, 1] && h[:, 2] == h2[:, 2]
    end

    @testset "errors" begin
        @test_throws LALError LALWaveformGenerator("NotAnApproximant")
        s = LALWaveformGenerator("IMRPhenomD")
        grid = SpectralGrid(f)
        @test_throws ArgumentError hphc(grid, merge(p, (spin = 1.0,)), s)
        @test_throws ArgumentError hphc(grid, (mass_1 = 1.0,), s)
        # A band misaligned with LAL's DC-origin grid.
        @test_throws ArgumentError hphc(SpectralGrid(range(1.1, 1024; step = 0.25)), p, s)
        # `SpectralGrid` rejects a negative step itself, so the backend check is reached through the hook.
        @test_throws ArgumentError LW.hphc_fd(range(0, 1024; step = -0.25), p, s)
        @test_throws LALError hphc(grid, merge(p, (mass_2 = -1.0,)), s)
        @test_throws ArgumentError hphc(collect(f), p, s)
        @test_throws ArgumentError hphc(TimeGrid(0.0:0.25:1.0), p, s)
        @test validate_parameters(f, p, s) === nothing
        @test_throws ArgumentError validate_parameters(f, merge(p, (spin = 1.0,)), s)
        @test_throws ArgumentError validate_parameters(range(1.1, 1024; step = 0.25), p, s)
        # A failure must not poison the next call.
        @test any(!iszero, hphc(grid, p, s)[:, 1])
    end

    @testset "mutating fallback" begin
        s = LALWaveformGenerator("IMRPhenomXPHM"; minimum_frequency = 30.0, maximum_frequency = 500.0)
        q = merge(p, (a_1 = 0.4, tilt_1 = 0.7, phi_jl = 0.3))
        grid = SpectralGrid(f)
        # No native in-place kernel: `hphc_fd!` resolves to the generic allocate-and-copy fallback.
        fallback = which(AbstractWaveforms.hphc_fd!, Tuple{AbstractMatrix, AbstractRange{Float64}, Any, AbstractWaveformGenerator})
        @test which(AbstractWaveforms.hphc_fd!, Tuple{Matrix{ComplexF64}, typeof(f), typeof(q), typeof(s)}) === fallback
        expected = hphc(grid, q, s)
        out = fill(complex(NaN, NaN), length(f), 2)
        @test hphc!(out, grid, q, s) === out
        @test out == expected
        fill!(out, complex(NaN, NaN))
        @test AbstractWaveforms.hphc_fd!(out, f, q, s) === out
        @test out == expected
        series = FrequencySeries(fill(complex(NaN, NaN), length(f), 2), grid, (:plus, :cross))
        @test hphc!(series, q, s) === series
        @test parent(series) == expected
        @test_throws DimensionMismatch hphc!(zeros(ComplexF64, length(f), 1), grid, q, s)
        @test_throws DimensionMismatch hphc!(zeros(ComplexF64, length(f) - 1, 2), grid, q, s)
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
