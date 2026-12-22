using TestItems

@testitem "downstream module dispatch, inference, and ambiguities" begin
    using Test
    using AbstractWaveforms
    using GWSeries

    module DownstreamFixture
    using AbstractWaveforms
    using GWSeries

    struct DirectFD <: AbstractWaveformGenerator{FrequencyDomain} end
    AbstractWaveforms.approximant(::DirectFD) = "DirectFD"
    AbstractWaveforms.reference_frequency(::DirectFD) = 40.0
    AbstractWaveforms.minimum_frequency(::DirectFD) = 10.0
    AbstractWaveforms.maximum_frequency(::DirectFD) = 100.0
    AbstractWaveforms.spin_support(::DirectFD) = :aligned
    function AbstractWaveforms.polarizations(
        f::AbstractRange{<:Real},
        params::NamedTuple,
        ::DirectFD,
    )
        h = [10.0 <= fi <= 100.0 ? complex(params.a * fi, 1.0) : 0.0im for fi in f]
        return hcat(h, 0.5 .* h)
    end

    mutable struct CountingTD <: AbstractWaveformGenerator{TimeDomain}
        alloc_calls::Int
    end
    CountingTD() = CountingTD(0)
    AbstractWaveforms.approximant(::CountingTD) = "CountingTD"
    AbstractWaveforms.reference_frequency(::CountingTD) = 0.0
    AbstractWaveforms.minimum_frequency(::CountingTD) = 0.0
    AbstractWaveforms.maximum_frequency(::CountingTD) = nothing
    AbstractWaveforms.spin_support(::CountingTD) = :precessing
    function AbstractWaveforms.polarizations(
        t::AbstractVector{<:Real},
        params::NamedTuple,
        g::CountingTD,
    )
        g.alloc_calls += 1
        return hcat(params.a .* cos.(t), params.a .* sin.(t))
    end
    function AbstractWaveforms.hphc(params::NamedTuple, g::CountingTD; dt::Real)
        t = range(-0.5, 0.5; step = dt)
        return TimeSeries(
            AbstractWaveforms.polarizations(t, params, g);
            start_time = first(t),
            sampling_interval = step(t),
            channels = (:plus, :cross),
        )
    end

    mutable struct NativeWriteTD <: AbstractWaveformGenerator{TimeDomain}
        alloc_calls::Int
        inplace_calls::Int
    end
    NativeWriteTD() = NativeWriteTD(0, 0)
    AbstractWaveforms.approximant(::NativeWriteTD) = "NativeWriteTD"
    AbstractWaveforms.reference_frequency(::NativeWriteTD) = 0.0
    AbstractWaveforms.minimum_frequency(::NativeWriteTD) = 0.0
    AbstractWaveforms.maximum_frequency(::NativeWriteTD) = nothing
    AbstractWaveforms.spin_support(::NativeWriteTD) = :aligned
    function AbstractWaveforms.polarizations(
        t::AbstractVector{<:Real},
        params::NamedTuple,
        g::NativeWriteTD,
    )
        g.alloc_calls += 1
        return hcat(params.a .* t, -params.a .* t)
    end
    function AbstractWaveforms.polarizations!(
        out::AbstractMatrix,
        t::AbstractVector{<:Real},
        params::NamedTuple,
        g::NativeWriteTD,
    )
        g.inplace_calls += 1
        out[:, 1] .= params.a .* t
        out[:, 2] .= -params.a .* t
        return out
    end

    struct QuadFD <: AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain} end
    AbstractWaveforms.approximant(::QuadFD) = "QuadFD"
    AbstractWaveforms.reference_frequency(::QuadFD) = 50.0
    AbstractWaveforms.minimum_frequency(::QuadFD) = 20.0
    AbstractWaveforms.maximum_frequency(::QuadFD) = 80.0
    AbstractWaveforms.spin_support(::QuadFD) = :aligned
    function AbstractWaveforms.amplitude_phase(
        f::AbstractRange{<:Real},
        params::NamedTuple,
        ::QuadFD,
    )
        amp = [20.0 <= fi <= 80.0 ? params.a : 0.0 for fi in f]
        phase = [20.0 <= fi <= 80.0 ? 0.1 * fi : 0.0 for fi in f]
        return (; amplitude = amp, phase = phase)
    end

    struct QuadTD <: AlignedSpinQuadrupolarWaveformGenerator{TimeDomain} end
    AbstractWaveforms.approximant(::QuadTD) = "QuadTD"
    AbstractWaveforms.reference_frequency(::QuadTD) = 0.0
    AbstractWaveforms.minimum_frequency(::QuadTD) = 0.0
    AbstractWaveforms.maximum_frequency(::QuadTD) = nothing
    AbstractWaveforms.spin_support(::QuadTD) = :aligned
    function AbstractWaveforms.polarizations(
        t::AbstractVector{<:Real},
        params::NamedTuple,
        ::QuadTD,
    )
        return hcat(params.a .* exp.(-t.^2), 0.5 .* params.a .* exp.(-t.^2))
    end

    # Time-domain quadrupole that only defines amplitude_phase: must not inherit FD assembly.
    struct IncompleteQuadTD <: AlignedSpinQuadrupolarWaveformGenerator{TimeDomain} end
    AbstractWaveforms.approximant(::IncompleteQuadTD) = "IncompleteQuadTD"
    AbstractWaveforms.reference_frequency(::IncompleteQuadTD) = 0.0
    AbstractWaveforms.minimum_frequency(::IncompleteQuadTD) = 0.0
    AbstractWaveforms.maximum_frequency(::IncompleteQuadTD) = nothing
    AbstractWaveforms.spin_support(::IncompleteQuadTD) = :aligned
    function AbstractWaveforms.amplitude_phase(
        f::AbstractRange{<:Real},
        params::NamedTuple,
        ::IncompleteQuadTD,
    )
        return (; amplitude = ones(length(f)), phase = zeros(length(f)))
    end

    struct ModesFD <: HigherModesWaveformGenerator{FrequencyDomain} end
    AbstractWaveforms.approximant(::ModesFD) = "ModesFD"
    AbstractWaveforms.reference_frequency(::ModesFD) = 50.0
    AbstractWaveforms.minimum_frequency(::ModesFD) = 20.0
    AbstractWaveforms.maximum_frequency(::ModesFD) = 80.0
    AbstractWaveforms.spin_support(::ModesFD) = :precessing
    function AbstractWaveforms.spherical_modes(
        f::AbstractRange{<:Real},
        params::NamedTuple,
        ::ModesFD,
    )
        pos = [20.0 <= fi <= 80.0 ? complex(params.a, 0.1 * fi) : 0.0im for fi in f]
        neg = zeros(ComplexF64, length(f))
        return (;
            mode_indices = ((2, 2),),
            positive = reshape(pos, :, 1),
            negative = reshape(neg, :, 1),
        )
    end
    AbstractWaveforms.mode_angles(p::NamedTuple, ::ModesFD) = (p.theta_jn, p.phase)

    struct ModesTD <: HigherModesWaveformGenerator{TimeDomain} end
    AbstractWaveforms.approximant(::ModesTD) = "ModesTD"
    AbstractWaveforms.reference_frequency(::ModesTD) = 0.0
    AbstractWaveforms.minimum_frequency(::ModesTD) = 0.0
    AbstractWaveforms.maximum_frequency(::ModesTD) = nothing
    AbstractWaveforms.spin_support(::ModesTD) = :precessing
    function AbstractWaveforms.spherical_modes(
        t::AbstractVector{<:Real},
        params::NamedTuple,
        ::ModesTD,
    )
        m = complex.(params.a .* cos.(t), params.a .* sin.(t))
        return (; mode_indices = ((2, 2),), modes = reshape(m, :, 1))
    end
    function AbstractWaveforms.spherical_modes(params::NamedTuple, ::ModesTD; dt::Real)
        t = range(-0.5, 0.5; step = dt)
        m = complex.(params.a .* cos.(t), params.a .* sin.(t))
        return (; t, mode_indices = ((2, 2),), modes = reshape(m, :, 1))
    end
    AbstractWaveforms.mode_angles(p::NamedTuple, ::ModesTD) = (p.theta_jn, p.phase)

    AbstractWaveforms.waveform_parameters(
        ::Union{
            DirectFD,
            CountingTD,
            NativeWriteTD,
            QuadFD,
            QuadTD,
            IncompleteQuadTD,
            ModesFD,
            ModesTD,
        },
        params::NamedTuple,
    ) = params

    # Family-only, domain-only, and combined dispatch helpers.
    classify_family(::AlignedSpinQuadrupolarWaveformGenerator) = :quadrupole
    classify_family(::HigherModesWaveformGenerator) = :higher_modes
    classify_family(::AbstractWaveformGenerator) = :generic

    classify_domain(::AbstractWaveformGenerator{FrequencyDomain}) = :fd
    classify_domain(::AbstractWaveformGenerator{TimeDomain}) = :td

    classify_combined(::AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}) = :quad_fd
    classify_combined(::AlignedSpinQuadrupolarWaveformGenerator{TimeDomain}) = :quad_td
    classify_combined(::HigherModesWaveformGenerator{FrequencyDomain}) = :modes_fd
    classify_combined(::HigherModesWaveformGenerator{TimeDomain}) = :modes_td
    classify_combined(::AbstractWaveformGenerator{FrequencyDomain}) = :generic_fd
    classify_combined(::AbstractWaveformGenerator{TimeDomain}) = :generic_td
    end

    @test isempty(Test.detect_ambiguities(
        AbstractWaveforms,
        DownstreamFixture;
        recursive = false,
    ))

    dfd = DownstreamFixture.DirectFD()
    ctd = DownstreamFixture.CountingTD()
    ntd = DownstreamFixture.NativeWriteTD()
    qfd = DownstreamFixture.QuadFD()
    qtd = DownstreamFixture.QuadTD()
    iqtd = DownstreamFixture.IncompleteQuadTD()
    mfd = DownstreamFixture.ModesFD()
    mtd = DownstreamFixture.ModesTD()

    @testset "family, domain, and combined dispatch" begin
        @test DownstreamFixture.classify_family(dfd) === :generic
        @test DownstreamFixture.classify_family(ctd) === :generic
        @test DownstreamFixture.classify_family(qfd) === :quadrupole
        @test DownstreamFixture.classify_family(qtd) === :quadrupole
        @test DownstreamFixture.classify_family(mfd) === :higher_modes
        @test DownstreamFixture.classify_family(mtd) === :higher_modes

        @test DownstreamFixture.classify_domain(dfd) === :fd
        @test DownstreamFixture.classify_domain(qfd) === :fd
        @test DownstreamFixture.classify_domain(mfd) === :fd
        @test DownstreamFixture.classify_domain(ctd) === :td
        @test DownstreamFixture.classify_domain(qtd) === :td
        @test DownstreamFixture.classify_domain(mtd) === :td

        @test DownstreamFixture.classify_combined(dfd) === :generic_fd
        @test DownstreamFixture.classify_combined(ctd) === :generic_td
        @test DownstreamFixture.classify_combined(qfd) === :quad_fd
        @test DownstreamFixture.classify_combined(qtd) === :quad_td
        @test DownstreamFixture.classify_combined(mfd) === :modes_fd
        @test DownstreamFixture.classify_combined(mtd) === :modes_td
    end

    @testset "frequency assembly does not leak into time-domain quadrupoles" begin
        p = (; theta_jn = 0.3, phase = 0.1)
        t = -0.25:0.125:0.25
        @test_throws MethodError AbstractWaveforms.polarizations(t, p, iqtd)
        @test_throws MethodError hphc(t, p, iqtd)
        @test hphc(t, (; a = 2.0), qtd) isa TimeSeries
    end

    @testset "wrapper inference, accessors, and errors" begin
        w_fd = @inferred FourierTransformed(ctd)
        w_td = @inferred FourierTransformed(dfd)
        w_taper = @inferred FourierTransformed(ctd; taper = (0.1, 0.2))

        @test w_fd isa
            FourierTransformed{FrequencyDomain, DownstreamFixture.CountingTD, Nothing}
        @test w_td isa FourierTransformed{TimeDomain, DownstreamFixture.DirectFD, Nothing}
        @test w_taper isa
            FourierTransformed{
                FrequencyDomain,
                DownstreamFixture.CountingTD,
                NTuple{2, Float64},
            }
        @test domain(w_fd) === FrequencyDomain
        @test domain(w_td) === TimeDomain
        @test DownstreamFixture.classify_family(w_fd) === :generic
        @test DownstreamFixture.classify_family(FourierTransformed(qfd)) === :generic
        @test DownstreamFixture.classify_family(FourierTransformed(mtd)) === :generic
        @test DownstreamFixture.classify_domain(w_fd) === :fd
        @test DownstreamFixture.classify_domain(w_td) === :td

        @test_throws ArgumentError FourierTransformed(w_fd)
        @test_throws ArgumentError FourierTransformed(w_td)
        @test_throws ArgumentError FourierTransformed(dfd; taper = (0.1, 0.0))
        @test_throws ArgumentError FourierTransformed(ctd; taper = (-0.1, 0.0))
    end

    @testset "irregular times, model spans, grid mismatches, and metadata" begin
        irregular = [-0.2, -0.05, 0.0, 0.11]
        p = (; a = 1.5, theta_jn = 0.4, phase = 0.2)
        mat = AbstractWaveforms.polarizations(irregular, p, ctd)
        @test size(mat) == (4, 2)
        @test_throws ArgumentError hphc(irregular, p, ctd)

        span_ctd = hphc(p, ctd; dt = 1 / 16)
        span_mtd = hphc(p, mtd; dt = 1 / 16)
        @test span_ctd isa TimeSeries
        @test span_mtd isa TimeSeries
        @test channels(span_ctd) == (:plus, :cross)
        @test sampling_interval(span_mtd) == 1 / 16

        f = 0.0:10.0:100.0
        t = -0.5:0.25:0.5
        @test_throws ArgumentError hphc(TimeGrid(t), p, dfd)
        @test_throws ArgumentError hphc(SpectralGrid(f), p, ctd)

        hs_fd = hphc(f, p, mfd)
        @test hs_fd isa FrequencySeries
        @test channels(hs_fd) == (:plus, :cross)
        @test frequencies(hs_fd) == f
        @test epoch(hs_fd) == 0
    end

    @testset "both write paths, fallback count, native writes, and transform errors" begin
        p = (; a = 2.0, theta_jn = 0.4, phase = 0.2)
        f = 0.0:10.0:100.0
        t = -0.5:0.25:0.5

        for (g, grid) in ((dfd, f), (qfd, f), (mfd, f), (qtd, t), (mtd, t))
            expected = hphc(grid, p, g)
            mat = similar(parent(expected))
            @test hphc!(mat, grid, p, g) === mat
            @test mat == parent(expected)
            ser = similar(expected)
            @test hphc!(ser, p, g) === ser
            @test parent(ser) == parent(expected)
        end

        ctd.alloc_calls = 0
        mat_ctd = zeros(Float64, length(t), 2)
        @test hphc!(mat_ctd, t, p, ctd) === mat_ctd
        @test ctd.alloc_calls == 1

        ntd.alloc_calls = 0
        ntd.inplace_calls = 0
        mat_ntd = zeros(Float64, length(t), 2)
        @test hphc!(mat_ntd, t, p, ntd) === mat_ntd
        @test ntd.alloc_calls == 0
        @test ntd.inplace_calls == 1

        w_fd = FourierTransformed(ctd)
        unrecorded = FrequencySeries(
            zeros(ComplexF64, 17, 2),
            0.0:1.0:16.0,
            (:plus, :cross),
        )
        @test_throws ArgumentError hphc!(unrecorded, p, w_fd)
        @test_throws ArgumentError hphc(p, w_fd; dt = 0.1)
    end
end
