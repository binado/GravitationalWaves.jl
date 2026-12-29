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

    # Smooth band-limited spectrum and its exact time/phase-shifted copies.
    spectrum(f) = exp(-((f - 100.0) / 30.0)^2 / 2) * cis(0.01 * f)
    shifted(f, τ, ϕ) = spectrum(f) * cis(-2π * f * τ + ϕ)

    struct Shifted <: AbstractWaveformGenerator{FrequencyDomain}
        time::Float64
        phase::Float64
    end
    AbstractWaveforms.approximant(g::Shifted) = "Shifted"
    AbstractWaveforms.fref(::Shifted) = 50.0
    AbstractWaveforms.spin_support(::Shifted) = :aligned
    AbstractWaveforms.fmin(::Shifted) = 20.0
    AbstractWaveforms.fmax(::Shifted) = nothing
    function AbstractWaveforms.raw_polarizations(
        f::AbstractRange{<:Real},
        params,
        g::Shifted,
    )
        checked(params, ())
        check_frequency_grid(f)
        lo, hi = frequency_bounds(g, f)
        h = [lo <= fi <= hi ? shifted(fi, g.time, g.phase) : 0.0im for fi in f]
        return hcat(h, 0.5 .* h)
    end

    struct Pulse <: AbstractWaveformGenerator{TimeDomain}
        shift::Float64
        width::Float64
    end
    AbstractWaveforms.approximant(::Pulse) = "Pulse"
    AbstractWaveforms.fref(::Pulse) = 0.0
    AbstractWaveforms.spin_support(::Pulse) = :aligned
    AbstractWaveforms.fmin(::Pulse) = 0.0
    AbstractWaveforms.fmax(::Pulse) = nothing
    function AbstractWaveforms.raw_polarizations(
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
    function AbstractWaveforms.mode_angles(params, ::DummyQuadrupole)
        p = checked(params, (:theta_jn, :phase))
        return (p.theta_jn, zero(p.theta_jn))
    end

    const F = 0.0:0.5:1024.0
end
