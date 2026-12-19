using TestItems

@testitem "downstream generators satisfy shared contracts without ambiguities" setup = [
    Common,
] begin
    module DownstreamContracts
    using AbstractWaveforms
    using GWSeries

    struct ModesFD <: HigherModesWaveformGenerator{FrequencyDomain} end
    AbstractWaveforms.approximant(::ModesFD) = "ModesFD"
    AbstractWaveforms.reference_frequency(::ModesFD) = 50.0
    AbstractWaveforms.minimum_frequency(::ModesFD) = 20.0
    AbstractWaveforms.maximum_frequency(::ModesFD) = 80.0
    AbstractWaveforms.spin_support(::ModesFD) = :precessing
    function AbstractWaveforms.validate_parameters(
        ::AbstractRange{<:Real},
        params::NamedTuple,
        ::ModesFD,
    )
        foreach(
            k -> k == :theta_jn || throw(ArgumentError("unknown parameter $k")),
            keys(params),
        )
        return nothing
    end
    function AbstractWaveforms.spherical_modes(
        f::AbstractRange{<:Real},
        params::NamedTuple,
        ::ModesFD,
    )
        pos = [20.0 <= fi <= 80.0 ? complex(1.0, 0.05 * fi) : 0.0im for fi in f]
        neg = zeros(ComplexF64, length(f))
        return (;
            mode_indices = ((2, 2),),
            positive = reshape(pos, :, 1),
            negative = reshape(neg, :, 1),
        )
    end
    AbstractWaveforms.mode_angles(p::NamedTuple, ::ModesFD) = (p.theta_jn, 0.0)

    struct DirectQuadTD <: AlignedSpinQuadrupolarWaveformGenerator{TimeDomain} end
    AbstractWaveforms.approximant(::DirectQuadTD) = "DirectQuadTD"
    AbstractWaveforms.reference_frequency(::DirectQuadTD) = 0.0
    AbstractWaveforms.minimum_frequency(::DirectQuadTD) = 0.0
    AbstractWaveforms.maximum_frequency(::DirectQuadTD) = nothing
    AbstractWaveforms.spin_support(::DirectQuadTD) = :aligned
    function AbstractWaveforms.validate_parameters(
        ::AbstractRange{<:Real},
        params::NamedTuple,
        ::DirectQuadTD,
    )
        foreach(k -> k == :a || throw(ArgumentError("unknown parameter $k")), keys(params))
        return nothing
    end
    function AbstractWaveforms.polarizations(
        t::AbstractVector{<:Real},
        params::NamedTuple,
        ::DirectQuadTD,
    )
        w = [exp(-(ti / 0.05)^2) * cos(2π * 80 * ti) for ti in t]
        return hcat(params.a .* w, 0.5 .* params.a .* w)
    end
    function AbstractWaveforms.hphc(params::NamedTuple, g::DirectQuadTD; dt::Real)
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

    test_generator_contract(
        DownstreamContracts.ModesFD();
        params = (; theta_jn = 0.4),
        f = 0.0:1.0:100.0,
    )

    w_quad = @inferred FourierTransformed(DownstreamContracts.DirectQuadTD())
    @test w_quad isa
        FourierTransformed{FrequencyDomain, DownstreamContracts.DirectQuadTD, Nothing}
    test_fourier_transformed_contract(
        w_quad;
        params = (; a = 1.2),
        grid = 0.0:1.0:500.0,
        time_samples = 2048,
    )
end
