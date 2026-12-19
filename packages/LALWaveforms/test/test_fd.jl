using TestItems

@testsnippet Setup_fd begin
    import AbstractWaveforms
    using AbstractWaveformsTests
end

@testitem "fd" setup = [Common, Setup_fd] begin
    LW = LALWaveforms
    f = range(0, 1024; step = 0.25)
    p = (
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
    )

    @testset "struct layout" begin
        @test sizeof(LW.LIGOTimeGPS) == 8
        @test sizeof(LW.LALUnit) == 30
        @test fieldoffset(LW.COMPLEX16Sequence, 2) == 8
        @test sizeof(LW.COMPLEX16FrequencySeries) == 128
        offs = ntuple(i -> fieldoffset(LW.COMPLEX16FrequencySeries, i), 6)
        @test offs == (0, 64, 72, 80, 88, 120)
    end

    @testset "shape and masking" begin
        s = LALWaveformGenerator(
            "IMRPhenomD";
            minimum_frequency = 30.0,
            maximum_frequency = 500.0,
        )
        h = hphc(f, p, s)
        @test h == LW.hphc(FrequencyDomain, f, p, s)
        band = h[161:801, :]
        @test validate_parameters(frequencies(band), p, s) === nothing
        @test parent(hphc(frequencies(band), p, s)) == parent(band)
        @test h[:, 1] isa FrequencySeries{ComplexF64, 1} &&
            h[:, 2] isa FrequencySeries{ComplexF64, 1}
        @test length(h[:, 1]) == length(h[:, 2]) == length(f)
        out = (f .< 30.0) .| (f .> 500.0)
        @test all(iszero, h[:, 1][out]) && all(iszero, h[:, 2][out])
        @test any(!iszero, h[:, 1][.!out])
    end

    @testset "default maximum frequency is the end of the grid" begin
        h = hphc(f, p, LALWaveformGenerator(:IMRPhenomD))
        h2 = hphc(f, p, LALWaveformGenerator(:IMRPhenomD; maximum_frequency = last(f)))
        @test h[:, 1] == h2[:, 1] && h[:, 2] == h2[:, 2]
    end

    @testset "errors" begin
        @test_throws LALError LALWaveformGenerator("NotAnApproximant")
        s = LALWaveformGenerator("IMRPhenomD")
        @test_throws ArgumentError hphc(f, merge(p, (spin = 1.0,)), s)
        @test_throws ArgumentError hphc(f, (mass_1 = 1.0,), s)
        # A band misaligned with LAL's DC-origin grid.
        @test_throws ArgumentError hphc(range(1.1, 1024; step = 0.25), p, s)
        @test_throws ArgumentError hphc(range(0, 1024; step = -0.25), p, s)
        @test_throws LALError hphc(f, merge(p, (mass_2 = -1.0,)), s)
        @test hphc(collect(f), p, s) == hphc(f, p, s)
        @test_throws ArgumentError hphc([0.0, 0.25, 1.0], p, s)
        @test validate_parameters(f, p, s) === nothing
        @test_throws ArgumentError validate_parameters(f, merge(p, (spin = 1.0,)), s)
        @test_throws ArgumentError validate_parameters(range(1.1, 1024; step = 0.25), p, s)
        # A failure must not poison the next call.
        @test any(!iszero, hphc(f, p, s)[:, 1])
    end

    @testset "mutating fallback" begin
        s = LALWaveformGenerator(
            "IMRPhenomXPHM";
            minimum_frequency = 30.0,
            maximum_frequency = 500.0,
        )
        q = merge(p, (a_1 = 0.4, tilt_1 = 0.7, phi_jl = 0.3))
        # No native in-place kernel: `hphc!` resolves to the generic allocate-and-copy fallback.
        fallback = which(
            AbstractWaveforms.hphc!,
            Tuple{
                AbstractMatrix,
                Type{FrequencyDomain},
                AbstractRange{<:Real},
                Any,
                AbstractWaveformGenerator,
            },
        )
        @test which(
            AbstractWaveforms.hphc!,
            Tuple{
                Matrix{ComplexF64},
                Type{FrequencyDomain},
                typeof(f),
                typeof(q),
                typeof(s),
            },
        ) ===
            fallback
        expected = hphc(f, q, s)
        out = fill(complex(NaN, NaN), length(f), 2)
        @test hphc!(out, f, q, s) === out
        @test out == expected
        fill!(out, complex(NaN, NaN))
        @test AbstractWaveforms.hphc!(out, FrequencyDomain, f, q, s) === out
        @test out == expected
        series = FrequencySeries(fill(complex(NaN, NaN), length(f), 2), f, (:plus, :cross))
        @test hphc!(series, q, s) === series
        @test parent(series) == expected
        @test_throws DimensionMismatch hphc!(zeros(ComplexF64, length(f), 1), f, q, s)
        @test_throws DimensionMismatch hphc!(zeros(ComplexF64, length(f) - 1, 2), f, q, s)
    end

    @testset "non-Float64 frequency ranges" begin
        s = LALWaveformGenerator(
            "IMRPhenomD";
            minimum_frequency = 30.0,
            maximum_frequency = 500.0,
        )
        f32 = 0.0f0:0.25f0:1024.0f0
        @test validate_parameters(f32, p, s) === nothing
        @test validate_parameters(1.0f0:0.1f0:10.0f0, p, s) === nothing
        @test validate_parameters(0:1:1024, p, s) === nothing
        @test validate_parameters(4:2:1024, p, s) === nothing
        @test_throws ArgumentError validate_parameters(
            range(1.1f0, 1024.0f0; step = 0.25f0),
            p,
            s,
        )
        @test_throws ArgumentError validate_parameters(3:2:1025, p, s)
        h32 = hphc(f32, p, s)
        @test eltype(h32) === ComplexF64
        @test eltype(frequencies(h32)) === Float32
        @test parent(h32) == parent(hphc(f, p, s))
        hi = hphc(0:1:1024, p, s)
        @test eltype(hi) === ComplexF64
        @test eltype(frequencies(hi)) === Int
        @test parent(hi) == parent(hphc(0.0:1.0:1024.0, p, s))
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
        @test !is_differentiable(g)
        @test domain(g) == FrequencyDomain
        @test !supports_tides(g)
        @test spin_support(g) === :precessing
        @test spin_support(LALWaveformGenerator("IMRPhenomD")) === :aligned
        @test spin_support(LALWaveformGenerator("TaylorF2")) === :aligned
        @test spin_support(LALWaveformGenerator("TaylorT4")) === :none
        @test domain(LALWaveformGenerator("TaylorT4")) == FrequencyDomain
        @test LW.spin_support_symbol(1) === :precessing
        @test LW.spin_support_symbol(4) === :precessing
    end
end
