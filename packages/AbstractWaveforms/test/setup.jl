# fatou-ignore-file unused-import: imports serve @testitem scopes via the Common snippet
using TestItems

# Evaluated afresh in each test item, including mutable fixtures and dummy types.
@testsnippet Common begin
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

    # Checks the names and unwraps a `Source`, as a backend converts its input.
    function checked(params::NamedTuple, names)
        foreach(
            k -> k in names || throw(ArgumentError("unknown parameter $k")),
            keys(params),
        )
        return params
    end
    checked(source::Source, names) = checked(source.values, names)

    struct Dummy <: AbstractWaveformGenerator{FrequencyDomain}
        maximum::Union{Nothing, Float64}
    end
    AbstractWaveforms.approximant(::Dummy) = "Dummy"
    AbstractWaveforms.fref(::Dummy) = 50.0
    AbstractWaveforms.spin_support(::Dummy) = :aligned
    AbstractWaveforms.fmin(::Dummy) = 20.0
    AbstractWaveforms.fmax(g::Dummy) = g.maximum

    function AbstractWaveforms.raw_polarizations(f::AbstractRange{<:Real}, params, g::Dummy)
        checked(params, (:mass_1, :mass_2))
        check_frequency_grid(f)
        f_min, f_max = frequency_bounds(g, f)
        h = [f_min <= fi <= f_max ? complex(1.0, fi) : 0.0im for fi in f]
        return hcat(h, h)
    end

    # Implements only amplitude_phase; polarization assembly comes from the interface.
    struct DummyQuadrupole <: AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}
        fref::Float64
    end
    DummyQuadrupole() = DummyQuadrupole(50.0)
    AbstractWaveforms.approximant(::DummyQuadrupole) = "DummyQuadrupole"
    AbstractWaveforms.fref(g::DummyQuadrupole) = g.fref
    AbstractWaveforms.spin_support(::DummyQuadrupole) = :aligned
    AbstractWaveforms.fmin(::DummyQuadrupole) = 20.0
    AbstractWaveforms.fmax(::DummyQuadrupole) = 60.0

    function AbstractWaveforms.amplitude_phase(
        f::AbstractRange{<:Real},
        params,
        g::DummyQuadrupole,
    )
        p = checked(params, (:theta_jn, :phase))
        check_frequency_grid(f)
        lo, hi = frequency_bounds(g, f)
        amplitude = [lo <= fi <= hi ? 2.0 : 0.0 for fi in f]
        phase = [lo <= fi <= hi ? 0.1 * fi - 2get(p, :phase, 0.0) : 0.0 for fi in f]
        return (; amplitude, phase)
    end

    function AbstractWaveforms.mode_angles(params, ::DummyQuadrupole)
        p = checked(params, (:theta_jn, :phase))
        return (p.theta_jn, zero(p.theta_jn))
    end

    # Records the coordinates a kernel receives.
    struct GridProbe{D <: AbstractDomain} <: AbstractWaveformGenerator{D}
        seen::Base.RefValue{Any}
    end
    GridProbe(d) = GridProbe{d}(Ref{Any}(nothing))
    function AbstractWaveforms.raw_polarizations(
        f::AbstractRange{<:Real},
        params::NamedTuple,
        g::GridProbe{FrequencyDomain},
    )
        g.seen[] = f
        return zeros(ComplexF64, length(f), 2)
    end
    function AbstractWaveforms.raw_polarizations(
        t::AbstractVector{<:Real},
        params::NamedTuple,
        g::GridProbe{TimeDomain},
    )
        g.seen[] = t
        return zeros(length(t), 2)
    end

    struct FallbackGenerator <: AbstractWaveformGenerator{FrequencyDomain} end

    # Counts calls through the allocating hook. The TD hook takes a `scale` keyword.
    struct Counting{D <: AbstractDomain} <: AbstractWaveformGenerator{D}
        calls::Base.RefValue{Int}
    end
    Counting(d) = Counting{d}(Ref(0))
    function AbstractWaveforms.raw_polarizations(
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
    function AbstractWaveforms.raw_polarizations(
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
        return (; t, h = AbstractWaveforms.raw_polarizations(t, params, g; scale))
    end

    # Time-domain only, through the allocating hook.
    struct TimeOnly <: AbstractWaveformGenerator{TimeDomain} end
    AbstractWaveforms.raw_polarizations(
        t::AbstractVector{<:Real},
        params::NamedTuple,
        ::TimeOnly,
    ) = hcat(params.a .* t, -params.a .* t)
end
