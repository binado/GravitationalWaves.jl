# fatou-ignore-file unused-import: imports serve @testitem scopes via the Common snippet
using TestItems

# Evaluated afresh in each test item, including mutable fixtures and dummy types.
@testsnippet Common begin
    using GWSeries
    using Test
    using Aqua
    using JET
    using AbstractWaveforms
    using AbstractWaveforms: check_frequency_grid, frequency_bounds
    using AbstractWaveforms: AlignedSpinQuadrupolarWaveformGenerator, amplitude_phase
    using AbstractWaveformsTests

    struct Dummy <: AbstractWaveformGenerator
        maximum::Union{Nothing, Float64}
    end
    AbstractWaveforms.approximant(::Dummy) = "Dummy"
    AbstractWaveforms.reference_frequency(::Dummy) = 50.0
    AbstractWaveforms.spin_support(::Dummy) = :aligned
    AbstractWaveforms.minimum_frequency(::Dummy) = 20.0
    AbstractWaveforms.maximum_frequency(g::Dummy) = g.maximum
    AbstractWaveforms.domain(::Dummy) = AbstractWaveforms.FrequencyDomain

    function AbstractWaveforms.hphc(
        ::Type{FrequencyDomain},
        f::AbstractRange{<:Real},
        params::NamedTuple,
        g::Dummy,
    )
        check_frequency_grid(f)
        f_min, f_max = frequency_bounds(g, f)
        h = [f_min <= fi <= f_max ? complex(1.0, fi) : 0.0im for fi in f]
        return hcat(h, h)
    end

    function AbstractWaveforms.validate_parameters(
        f::AbstractRange{<:Real},
        params::NamedTuple,
        ::Dummy,
    )
        foreach(
            k -> k in (:mass_1, :mass_2) || throw(ArgumentError("unknown parameter $k")),
            keys(params),
        )
        return nothing
    end

    # Implements only amplitude_phase; polarization assembly comes from the interface.
    struct DummyQuadrupole <: AlignedSpinQuadrupolarWaveformGenerator end
    AbstractWaveforms.approximant(::DummyQuadrupole) = "DummyQuadrupole"
    AbstractWaveforms.reference_frequency(::DummyQuadrupole) = 50.0
    AbstractWaveforms.spin_support(::DummyQuadrupole) = :aligned
    AbstractWaveforms.minimum_frequency(::DummyQuadrupole) = 20.0
    AbstractWaveforms.maximum_frequency(::DummyQuadrupole) = 60.0

    function AbstractWaveforms.amplitude_phase(
        f::AbstractRange{<:Real},
        params::NamedTuple,
        g::DummyQuadrupole,
    )
        check_frequency_grid(f)
        lo, hi = frequency_bounds(g, f)
        amplitude = [lo <= fi <= hi ? 2.0 : 0.0 for fi in f]
        phase = [lo <= fi <= hi ? 0.1 * fi - 2get(params, :phase, 0.0) : 0.0 for fi in f]
        return (; amplitude, phase)
    end

    function AbstractWaveforms.validate_parameters(
        f::AbstractRange{<:Real},
        params::NamedTuple,
        ::DummyQuadrupole,
    )
        check_frequency_grid(f)
        foreach(
            k -> k == :theta_jn || throw(ArgumentError("unknown parameter $k")),
            keys(params),
        )
        return nothing
    end

    # Records the coordinates a kernel receives.
    struct GridProbe{D} <: AbstractWaveformGenerator
        seen::Base.RefValue{Any}
    end
    GridProbe(d) = GridProbe{d}(Ref{Any}(nothing))
    AbstractWaveforms.domain(::GridProbe{D}) where {D} = D
    function AbstractWaveforms.hphc(
        ::Type{FrequencyDomain},
        f::AbstractRange{<:Real},
        params::NamedTuple,
        g::GridProbe{FrequencyDomain},
    )
        g.seen[] = f
        return zeros(ComplexF64, length(f), 2)
    end
    function AbstractWaveforms.hphc(
        ::Type{TimeDomain},
        t::AbstractVector{<:Real},
        params::NamedTuple,
        g::GridProbe{TimeDomain},
    )
        g.seen[] = t
        return zeros(length(t), 2)
    end

    struct FallbackGenerator <: AbstractWaveformGenerator end

    # Counts calls through the allocating hook. The TD hook takes a `scale` keyword.
    struct Counting{D} <: AbstractWaveformGenerator
        calls::Base.RefValue{Int}
    end
    Counting(d) = Counting{d}(Ref(0))
    AbstractWaveforms.domain(::Counting{D}) where {D} = D
    function AbstractWaveforms.hphc(
        ::Type{FrequencyDomain},
        f::AbstractRange{<:Real},
        params::NamedTuple,
        g::Counting{FrequencyDomain},
    )
        g.calls[] += 1
        return hcat(
            complex.(params.a .* f, one(eltype(f))),
            complex.(one(eltype(f)), -params.a .* f),
        )
    end
    function AbstractWaveforms.hphc(
        ::Type{TimeDomain},
        t::AbstractVector{<:Real},
        params::NamedTuple,
        g::Counting{TimeDomain};
        scale = 1.0,
    )
        g.calls[] += 1
        return hcat(scale .* params.a .* t, scale .* params.a .* t.^2)
    end
    function AbstractWaveforms.hphc(
        params::NamedTuple,
        g::Counting{TimeDomain};
        dt,
        scale = 1.0,
    )
        t = range(-1.0; step = dt, length = 5)
        return TimeSeries(
            hphc(TimeDomain, t, params, g; scale);
            start_time = first(t),
            sampling_interval = dt,
            channels = (:plus, :cross),
        )
    end

    # Time-domain only, through the allocating hook.
    struct TimeOnly <: AbstractWaveformGenerator end
    AbstractWaveforms.domain(::TimeOnly) = AbstractWaveforms.TimeDomain
    AbstractWaveforms.hphc(
        ::Type{TimeDomain},
        t::AbstractVector{<:Real},
        params::NamedTuple,
        ::TimeOnly,
    ) = hcat(params.a .* t, -params.a .* t)
end
