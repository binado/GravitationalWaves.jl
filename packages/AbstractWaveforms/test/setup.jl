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

    # The same binary as a named tuple, in the form a backend accepts besides one.
    struct Source{P <: NamedTuple}
        values::P
    end

    # Prepared parameters bound to a generator. No `theta_jn` property, as backends may choose.
    struct Prepared{G <: AbstractWaveformGenerator, P <: NamedTuple}
        generator::G
        values::P
    end
    function prepare(g, params::NamedTuple, names)
        foreach(
            k -> k in names || throw(ArgumentError("unknown parameter $k")),
            keys(params),
        )
        return Prepared(g, params)
    end
    prepare(g, source::Source, names) = prepare(g, source.values, names)
    function reuse(g, p::Prepared)
        p.generator === g ||
            throw(ArgumentError("parameters were prepared for another generator"))
        return p
    end

    struct Dummy <: AbstractWaveformGenerator{FrequencyDomain}
        maximum::Union{Nothing, Float64}
    end
    AbstractWaveforms.approximant(::Dummy) = "Dummy"
    AbstractWaveforms.reference_frequency(::Dummy) = 50.0
    AbstractWaveforms.spin_support(::Dummy) = :aligned
    AbstractWaveforms.minimum_frequency(::Dummy) = 20.0
    AbstractWaveforms.maximum_frequency(g::Dummy) = g.maximum

    function AbstractWaveforms.polarizations(f::AbstractRange{<:Real}, params, g::Dummy)
        waveform_parameters(g, params)
        check_frequency_grid(f)
        f_min, f_max = frequency_bounds(g, f)
        h = [f_min <= fi <= f_max ? complex(1.0, fi) : 0.0im for fi in f]
        return hcat(h, h)
    end

    AbstractWaveforms.waveform_parameters(
        g::Dummy,
        params::Union{NamedTuple, Source},
    ) = prepare(g, params, (:mass_1, :mass_2))
    AbstractWaveforms.waveform_parameters(g::Dummy, p::Prepared) = reuse(g, p)

    # Implements only amplitude_phase; polarization assembly comes from the interface.
    struct DummyQuadrupole <: AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}
        reference_frequency::Float64
    end
    DummyQuadrupole() = DummyQuadrupole(50.0)
    AbstractWaveforms.approximant(::DummyQuadrupole) = "DummyQuadrupole"
    AbstractWaveforms.reference_frequency(g::DummyQuadrupole) = g.reference_frequency
    AbstractWaveforms.spin_support(::DummyQuadrupole) = :aligned
    AbstractWaveforms.minimum_frequency(::DummyQuadrupole) = 20.0
    AbstractWaveforms.maximum_frequency(::DummyQuadrupole) = 60.0

    function AbstractWaveforms.amplitude_phase(
        f::AbstractRange{<:Real},
        params,
        g::DummyQuadrupole,
    )
        p = waveform_parameters(g, params)
        check_frequency_grid(f)
        lo, hi = frequency_bounds(g, f)
        amplitude = [lo <= fi <= hi ? 2.0 : 0.0 for fi in f]
        phase = [lo <= fi <= hi ? 0.1 * fi - 2get(p.values, :phase, 0.0) : 0.0 for fi in f]
        return (; amplitude, phase)
    end

    AbstractWaveforms.waveform_parameters(
        g::DummyQuadrupole,
        params::Union{NamedTuple, Source},
    ) = prepare(g, params, (:theta_jn, :phase))
    AbstractWaveforms.waveform_parameters(g::DummyQuadrupole, p::Prepared) = reuse(g, p)
    AbstractWaveforms.mode_angles(p::Prepared, ::DummyQuadrupole) = (
        p.values.theta_jn,
        zero(p.values.theta_jn),
    )

    # Records the coordinates a kernel receives.
    struct GridProbe{D <: AbstractDomain} <: AbstractWaveformGenerator{D}
        seen::Base.RefValue{Any}
    end
    GridProbe(d) = GridProbe{d}(Ref{Any}(nothing))
    AbstractWaveforms.waveform_parameters(::GridProbe, params::NamedTuple) = params
    function AbstractWaveforms.polarizations(
        f::AbstractRange{<:Real},
        params::NamedTuple,
        g::GridProbe{FrequencyDomain},
    )
        g.seen[] = f
        return zeros(ComplexF64, length(f), 2)
    end
    function AbstractWaveforms.polarizations(
        t::AbstractVector{<:Real},
        params::NamedTuple,
        g::GridProbe{TimeDomain},
    )
        g.seen[] = t
        return zeros(length(t), 2)
    end

    struct FallbackGenerator <: AbstractWaveformGenerator{FrequencyDomain} end
    AbstractWaveforms.waveform_parameters(::FallbackGenerator, params::NamedTuple) = params

    # Counts calls through the allocating hook. The TD hook takes a `scale` keyword.
    struct Counting{D <: AbstractDomain} <: AbstractWaveformGenerator{D}
        calls::Base.RefValue{Int}
    end
    Counting(d) = Counting{d}(Ref(0))
    AbstractWaveforms.waveform_parameters(::Counting, params::NamedTuple) = params
    function AbstractWaveforms.polarizations(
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
    function AbstractWaveforms.polarizations(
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
            AbstractWaveforms.polarizations(t, params, g; scale);
            start_time = first(t),
            sampling_interval = dt,
            channels = (:plus, :cross),
        )
    end

    # Time-domain only, through the allocating hook.
    struct TimeOnly <: AbstractWaveformGenerator{TimeDomain} end
    AbstractWaveforms.waveform_parameters(::TimeOnly, params::NamedTuple) = params
    AbstractWaveforms.polarizations(
        t::AbstractVector{<:Real},
        params::NamedTuple,
        ::TimeOnly,
    ) = hcat(params.a .* t, -params.a .* t)
end
