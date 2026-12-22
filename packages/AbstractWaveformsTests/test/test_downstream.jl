using TestItems

@testitem "downstream generators satisfy shared contracts without ambiguities" setup = [
    Common,
] begin
    module DownstreamContracts
    using AbstractWaveforms
    using GWSeries
    import ..Prepared, ..prepare

    struct ModesFD <: HigherModesWaveformGenerator{FrequencyDomain}
        reference_frequency::Float64
    end
    ModesFD() = ModesFD(50.0)
    AbstractWaveforms.approximant(::ModesFD) = "ModesFD"
    AbstractWaveforms.reference_frequency(g::ModesFD) = g.reference_frequency
    AbstractWaveforms.minimum_frequency(::ModesFD) = 20.0
    AbstractWaveforms.maximum_frequency(::ModesFD) = 80.0
    AbstractWaveforms.spin_support(::ModesFD) = :precessing
    AbstractWaveforms.waveform_parameters(g::ModesFD, params) = prepare(
        g,
        params,
        (:theta_jn, :a_1, :tilt_1),
    )
    function AbstractWaveforms.spherical_modes(f::AbstractRange{<:Real}, params, g::ModesFD)
        p = waveform_parameters(g, params).values
        # In-plane spin ties the modes to the line of sight, as bilby's angles do.
        in_plane = get(p, :a_1, 0.0) * sin(get(p, :tilt_1, 0.0))
        amplitude = 1.0 + in_plane * p.theta_jn
        pos = [20.0 <= fi <= 80.0 ? complex(amplitude, 0.05 * fi) : 0.0im for fi in f]
        neg = zeros(ComplexF64, length(f))
        return (;
            mode_indices = ((2, 2),),
            positive = reshape(pos, :, 1),
            negative = reshape(neg, :, 1),
        )
    end
    AbstractWaveforms.mode_angles(p::Prepared, ::ModesFD) = (p.values.theta_jn, 0.0)

    struct DirectQuadTD <: AlignedSpinQuadrupolarWaveformGenerator{TimeDomain}
        reference_frequency::Float64
    end
    DirectQuadTD() = DirectQuadTD(0.0)
    AbstractWaveforms.approximant(::DirectQuadTD) = "DirectQuadTD"
    AbstractWaveforms.reference_frequency(g::DirectQuadTD) = g.reference_frequency
    AbstractWaveforms.minimum_frequency(::DirectQuadTD) = 0.0
    AbstractWaveforms.maximum_frequency(::DirectQuadTD) = nothing
    AbstractWaveforms.spin_support(::DirectQuadTD) = :aligned
    AbstractWaveforms.waveform_parameters(g::DirectQuadTD, params) = prepare(
        g,
        params,
        (:a,),
    )
    function AbstractWaveforms.polarizations(
        t::AbstractVector{<:Real},
        params,
        g::DirectQuadTD,
    )
        p = waveform_parameters(g, params).values
        w = [exp(-(ti / 0.05)^2) * cos(2π * 80 * ti) for ti in t]
        return hcat(p.a .* w, 0.5 .* p.a .* w)
    end
    function AbstractWaveforms.hphc(params, g::DirectQuadTD; dt::Real)
        t = range(-0.25, 0.25; step = dt)
        return TimeSeries(
            AbstractWaveforms.polarizations(t, params, g);
            start_time = first(t),
            sampling_interval = step(t),
            channels = (:plus, :cross),
        )
    end
    end

    @test isempty(Test.detect_ambiguities(
        AbstractWaveforms,
        AbstractWaveformsTests;
        recursive = false,
    ))
    @test isempty(Test.detect_ambiguities(
        AbstractWaveforms,
        DownstreamContracts;
        recursive = false,
    ))

    p = (; theta_jn = 0.4)
    test_generator_contract(
        DownstreamContracts.ModesFD();
        params = p,
        source = Source(p),
        other = DownstreamContracts.ModesFD(40.0),
        f = 0.0:1.0:100.0,
    )

    for spins in ((;), (; a_1 = 0.3, tilt_1 = 0.0), (; a_1 = 0.3, tilt_1 = 0.7))
        q = merge(p, spins)
        test_modes_fd_contract(
            DownstreamContracts.ModesFD();
            params = q,
            source = Source(q),
            other = DownstreamContracts.ModesFD(40.0),
            f = 0.0:1.0:100.0,
        )
    end

    w_quad = @inferred FourierTransformed(DownstreamContracts.DirectQuadTD())
    @test w_quad isa
        FourierTransformed{FrequencyDomain, DownstreamContracts.DirectQuadTD, Nothing}
    test_fourier_transformed_contract(
        w_quad;
        params = (; a = 1.2),
        source = Source((; a = 1.2)),
        other = FourierTransformed(DownstreamContracts.DirectQuadTD(1.0)),
        grid = 0.0:1.0:500.0,
        time_samples = 2048,
    )
end

@testitem "TD reference owns the grid" setup = [Common] begin
    module TDReferenceMock
    using AbstractWaveforms
    using GWSeries

    struct Generator <: AbstractWaveformGenerator{TimeDomain}
        reference::Bool
        start_offset::Float64
        extra_samples::Int
        shift::Float64
        cross_error::Float64
        calls::Vector{Any}
    end
    AbstractWaveforms.approximant(g::Generator) = g.reference ? "reference" : "target"
    AbstractWaveforms.reference_frequency(::Generator) = 0.0
    AbstractWaveforms.minimum_frequency(::Generator) = 0.0
    AbstractWaveforms.maximum_frequency(::Generator) = nothing
    AbstractWaveforms.spin_support(::Generator) = :aligned
    AbstractWaveforms.waveform_parameters(::Generator, params::NamedTuple) = params
    function values(t, p, g)
        plus = [
            exp(-((x - g.shift) / 0.06)^2) * cos(2π * 32 * (x - g.shift) + p.phase)
            for x in t
        ]
        return hcat(plus, cos(p.theta_jn) .* plus .+ g.cross_error .* plus)
    end
    function AbstractWaveforms.hphc(p::NamedTuple, g::Generator; dt::Real)
        push!(g.calls, (:span, p))
        t = range(-0.25 + g.start_offset; step = dt, length = 257 + g.extra_samples)
        return TimeSeries(
            values(t, p, g);
            start_time = first(t),
            sampling_interval = dt,
            channels = (:plus, :cross),
        )
    end
    function AbstractWaveforms.hphc(t::AbstractVector{<:Real}, p::NamedTuple, g::Generator)
        g.reference && error("reference must not be evaluated on a grid")
        push!(g.calls, (:grid, p, t))
        return TimeSeries(
            values(t, p, g);
            start_time = first(t),
            sampling_interval = step(t),
            channels = (:plus, :cross),
        )
    end
    end
    makegen(;
        reference = false,
        start_offset = 0.0,
        extra_samples = 0,
        shift = 0.0,
        cross_error = 0.0,
    ) = TDReferenceMock.Generator(
        reference,
        start_offset,
        extra_samples,
        shift,
        cross_error,
        Any[],
    )
    cases = ["mock" => (; theta_jn = π / 2, phase = 0.3)]
    ref = makegen(; reference = true)
    target = makegen(; start_offset = 1 / 2048, extra_samples = 1, cross_error = 1.0e-7)
    dt = 1 / 512
    test_td_reference(
        target,
        ref,
        cases;
        dt,
        max_mismatch = 1.0e-12,
        parameters = identity,
        rtol = 1.0e-6,
        inclinations = (0.0, 1.0),
        phases = (0.1, 0.7),
        maximize = :none,
    )
    @test length(ref.calls) == 5
    @test length(target.calls) == 10
    @test [(call[2].theta_jn, call[2].phase) for call in ref.calls] ==
        [(π / 2, 0.3), (0.0, 0.1), (0.0, 0.7), (1.0, 0.1), (1.0, 0.7)]
    @test all(
        call[3] == range(-0.25 + dt; step = dt, length = 256)
        for call in target.calls
        if call[1] == :grid
    )
    empty!(target.calls)
    test_td_reference(
        target,
        ref,
        cases;
        dt,
        max_mismatch = 1.0e-12,
        parameters = identity,
        skip_first = 0,
        whitening = f -> flat_whitening(f),
        maximize = :phase,
    )
    @test length(target.calls[2][3]) == 257
    empty!(ref.calls)
    test_td_reference(
        target,
        ref,
        cases;
        dt,
        max_mismatch = 1.0e-12,
        parameters = identity,
        inclinations = (0.2, 0.8),
        maximize = :none,
    )
    @test [(call[2].theta_jn, call[2].phase) for call in ref.calls] ==
        [(π / 2, 0.3), (0.2, 0.3), (0.8, 0.3)]
    empty!(ref.calls)
    test_td_reference(
        target,
        ref,
        cases;
        dt,
        max_mismatch = 1.0e-12,
        parameters = identity,
        phases = (0.2, 0.8),
        maximize = :none,
    )
    @test [(call[2].theta_jn, call[2].phase) for call in ref.calls] ==
        [(π / 2, 0.3), (π / 2, 0.2), (π / 2, 0.8)]
    shifted_target = makegen(; shift = dt)
    f = range(0.0; step = 1 / (256dt), length = 129)
    W = flat_whitening(f)
    test_td_reference(
        shifted_target,
        ref,
        cases;
        dt,
        max_mismatch = 1.0e-6,
        parameters = identity,
        whitening = W,
        maximize = :time_phase,
        max_shift = 0.01,
    )
    @test_throws ArgumentError test_td_reference(
        target,
        ref,
        Pair[];
        dt,
        max_mismatch = 1.0e-6,
    )
    empty!(ref.calls)
    empty!(target.calls)
    for invalid_dt in (0.0, -dt, Inf, NaN)
        @test_throws ArgumentError test_td_reference(
            target,
            ref,
            cases;
            dt = invalid_dt,
            max_mismatch = 1.0,
            parameters = identity,
        )
    end
    @test_throws ArgumentError test_td_reference(
        target,
        ref,
        cases;
        dt,
        max_mismatch = 1.0,
        parameters = identity,
        skip_first = -1,
    )
    @test isempty(ref.calls)
    @test isempty(target.calls)
    for skip in (256, 257, 258)
        @test_throws ArgumentError AbstractWaveformsTests.test_td_reference_case(
            target,
            ref,
            cases[1].second;
            dt,
            max_mismatch = 1.0,
            skip_first = skip,
            rtol = nothing,
            whitening = nothing,
            maximize = :none,
            max_shift = 0.05,
        )
    end
    @test isempty(target.calls)
    function captured_failures(f)
        ts = Test.DefaultTestSet("expected failures")
        @static if VERSION >= v"1.13.0-DEV"
            Test.@with_testset ts begin
                f()
            end
        else
            Test.push_testset(ts)
            try
                f()
            finally
                Test.pop_testset()
            end
        end
        counts = Test.get_test_counts(ts)
        @test counts.cumulative_errors == 0
        return counts.cumulative_fails
    end
    @test captured_failures() do
        test_td_reference(
            makegen(; start_offset = dt, extra_samples = 2),
            ref,
            cases;
            dt,
            max_mismatch = 1.0e-12,
            parameters = identity,
            maximize = :none,
        )
    end ==
        2
    @test captured_failures() do
        test_td_reference(
            shifted_target,
            ref,
            cases;
            dt,
            max_mismatch = 1.0e-6,
            parameters = identity,
            whitening = W,
            maximize = :time_phase,
            max_shift = 0.0,
        )
    end >=
        1
    @test captured_failures() do
        test_td_reference(
            makegen(; cross_error = 1.0e-3),
            ref,
            cases;
            dt,
            max_mismatch = 1.0,
            parameters = identity,
            rtol = 1.0e-6,
            maximize = :none,
        )
    end >=
        1
end
