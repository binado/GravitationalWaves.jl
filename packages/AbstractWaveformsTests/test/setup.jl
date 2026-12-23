# fatou-ignore-file unused-import: imports serve @testitem scopes via the Common snippet
using TestItems

# Evaluated afresh in each test item, including mutable fixtures and dummy types.
@testsnippet Common begin
    using Test
    using Aqua
    using FFTW
    using ForwardDiff
    using ADTypes: AutoForwardDiff
    using AbstractWaveforms
    using AbstractWaveforms:
        check_frequency_grid,
        frequency_bounds,
        AlignedSpinQuadrupolarWaveformGenerator
    using AbstractWaveformsTests
    using GWSeries

    # The same binary as a named tuple, in the form a backend accepts besides one.
    struct Source{P <: NamedTuple}
        values::P
    end

    # Prepared parameters bound to a generator, read only through `values`.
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
    function prepare(g, p::Prepared, names)
        p.generator === g ||
            throw(ArgumentError("parameters were prepared for another generator"))
        return p
    end

    # Smooth band-limited spectrum and its exact time/phase-shifted copies.
    spectrum(f) = exp(-((f - 100.0) / 30.0)^2 / 2) * cis(0.01 * f)
    shifted(f, τ, φ) = spectrum(f) * cis(-2π * f * τ + φ)

    struct Shifted <: AbstractWaveformGenerator{FrequencyDomain}
        time::Float64
        phase::Float64
    end
    AbstractWaveforms.approximant(g::Shifted) = "Shifted"
    AbstractWaveforms.reference_frequency(::Shifted) = 50.0
    AbstractWaveforms.spin_support(::Shifted) = :aligned
    AbstractWaveforms.minimum_frequency(::Shifted) = 20.0
    AbstractWaveforms.maximum_frequency(::Shifted) = nothing
    function AbstractWaveforms.polarizations(f::AbstractRange{<:Real}, params, g::Shifted)
        waveform_parameters(g, params)
        check_frequency_grid(f)
        lo, hi = frequency_bounds(g, f)
        h = [lo <= fi <= hi ? shifted(fi, g.time, g.phase) : 0.0im for fi in f]
        return hcat(h, 0.5 .* h)
    end
    AbstractWaveforms.waveform_parameters(g::Shifted, params) = prepare(g, params, ())

    struct Pulse <: AbstractWaveformGenerator{TimeDomain}
        shift::Float64
        width::Float64
    end
    AbstractWaveforms.approximant(::Pulse) = "Pulse"
    AbstractWaveforms.reference_frequency(::Pulse) = 0.0
    AbstractWaveforms.spin_support(::Pulse) = :aligned
    AbstractWaveforms.minimum_frequency(::Pulse) = 0.0
    AbstractWaveforms.maximum_frequency(::Pulse) = nothing
    function AbstractWaveforms.polarizations(
        t::AbstractVector{<:Real},
        params::NamedTuple,
        g::Pulse,
    )
        w = [
            exp(-((ti - g.shift) / g.width)^2) * cos(2π * 100 * (ti - g.shift))
            for ti in t
        ]
        return hcat(w, 0.5 .* w)
    end

    AbstractWaveforms.waveform_parameters(::Pulse, params::NamedTuple) = params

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
    AbstractWaveforms.waveform_parameters(g::Dummy, params) = prepare(
        g,
        params,
        (:mass_1, :mass_2),
    )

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
    function AbstractWaveforms.amplitude_phase!(
        amplitude,
        phase,
        f::AbstractRange{<:Real},
        params,
        g::DummyQuadrupole,
    )
        a = amplitude_phase(f, params, g)
        copyto!(amplitude, a.amplitude)
        copyto!(phase, a.phase)
        return (; amplitude, phase)
    end
    AbstractWaveforms.waveform_parameters(g::DummyQuadrupole, params) = prepare(
        g,
        params,
        (:theta_jn,),
    )
    AbstractWaveforms.mode_angles(p::Prepared, ::DummyQuadrupole) = (
        p.values.theta_jn,
        zero(p.values.theta_jn),
    )

    const F = 0.0:0.5:1024.0
end
