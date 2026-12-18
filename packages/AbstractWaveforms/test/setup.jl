using TestItems

# Evaluated afresh in each test item, including mutable fixtures and dummy types.
@testsnippet Common begin
    using GWSeries
    using Test
    using Aqua
    using JET
    using AbstractWaveforms
    using AbstractWaveforms: check_frequency_grid, frequency_bounds
    using AbstractWaveforms: AlignedSpinQuadrupolarWaveformGenerator, amplitude_phase_fd
    using AbstractWaveforms: hphc_fd, hphc_td, hphc_fd!, hphc_td!
    using AbstractWaveformsTests

    struct Dummy <: AbstractWaveformGenerator
        maximum::Union{Nothing, Float64}
    end
    AbstractWaveforms.approximant(::Dummy) = "Dummy"
    AbstractWaveforms.reference_frequency(::Dummy) = 50.0
    AbstractWaveforms.minimum_frequency(::Dummy) = 20.0
    AbstractWaveforms.maximum_frequency(g::Dummy) = g.maximum
    AbstractWaveforms.supports_frequency_domain(::Dummy) = true

    function AbstractWaveforms.hphc_fd(f::AbstractRange{Float64}, params::NamedTuple, g::Dummy)
        check_frequency_grid(f)
        f_min, f_max = frequency_bounds(g, f)
        h = [f_min <= fi <= f_max ? complex(1.0, fi) : 0.0im for fi in f]
        return hcat(h, h)
    end

    function AbstractWaveforms.validate_parameters(f::AbstractRange{Float64}, params::NamedTuple, ::Dummy)
        foreach(k -> k in (:mass_1, :mass_2) || throw(ArgumentError("unknown parameter $k")), keys(params))
        return nothing
    end

    # Implements only amplitude_phase_fd; polarization assembly comes from the interface.
    struct DummyQuadrupole <: AlignedSpinQuadrupolarWaveformGenerator end
    AbstractWaveforms.approximant(::DummyQuadrupole) = "DummyQuadrupole"
    AbstractWaveforms.reference_frequency(::DummyQuadrupole) = 50.0
    AbstractWaveforms.minimum_frequency(::DummyQuadrupole) = 20.0
    AbstractWaveforms.maximum_frequency(::DummyQuadrupole) = 60.0

    function AbstractWaveforms.amplitude_phase_fd(f::AbstractRange{Float64}, params::NamedTuple, g::DummyQuadrupole)
        check_frequency_grid(f)
        lo, hi = frequency_bounds(g, f)
        amplitude = [lo <= fi <= hi ? 2.0 : 0.0 for fi in f]
        phase = [lo <= fi <= hi ? 0.1 * fi - 2get(params, :phase, 0.0) : 0.0 for fi in f]
        return (; amplitude, phase)
    end

    function AbstractWaveforms.validate_parameters(f::AbstractRange{Float64}, params::NamedTuple, ::DummyQuadrupole)
        check_frequency_grid(f)
        foreach(k -> k == :theta_jn || throw(ArgumentError("unknown parameter $k")), keys(params))
        return nothing
    end

    # Builds a `SpectralGrid` with the values of the uniform frequency range `f`.
    spectral_grid(f; start = 0.0, reference = 0.0) =
        SpectralGrid(step(f), length(f), start, nothing; minimum_frequency = first(f), reference)

    # Records the coordinates a kernel receives, to check that series grids are unwrapped.
    struct GridProbe <: AbstractWaveformGenerator
        seen::Base.RefValue{Any}
    end
    AbstractWaveforms.supports_frequency_domain(::GridProbe) = true
    AbstractWaveforms.supports_time_domain(::GridProbe) = true
    function AbstractWaveforms.hphc_fd(f::AbstractRange{Float64}, params::NamedTuple, g::GridProbe)
        g.seen[] = f
        return zeros(ComplexF64, length(f), 2)
    end
    function AbstractWaveforms.hphc_td(t::AbstractVector{<:Real}, params::NamedTuple, g::GridProbe)
        g.seen[] = t
        return zeros(length(t), 2)
    end

    struct FallbackGenerator <: AbstractWaveformGenerator end

    # Supports both domains through the allocating hooks only, so `hphc!` reaches the generic
    # fallbacks. Counts backend evaluations; the TD hooks take a `scale` keyword.
    struct Counting <: AbstractWaveformGenerator
        calls::Base.RefValue{Int}
    end
    Counting() = Counting(Ref(0))
    AbstractWaveforms.supports_frequency_domain(::Counting) = true
    AbstractWaveforms.supports_time_domain(::Counting) = true
    function AbstractWaveforms.hphc_fd(f::AbstractRange{Float64}, params::NamedTuple, g::Counting)
        g.calls[] += 1
        return hcat(complex.(params.a .* f, 1.0), complex.(1.0, -params.a .* f))
    end
    function AbstractWaveforms.hphc_td(t::AbstractVector{<:Real}, params::NamedTuple, g::Counting; scale = 1.0)
        g.calls[] += 1
        return hcat(scale .* params.a .* t, scale .* params.a .* t .^ 2)
    end
    function AbstractWaveforms.hphc_td(g::Counting, params::NamedTuple; dt, scale = 1.0)
        t = range(-1.0; step = dt, length = 5)
        return TimeSeries(hphc_td(t, params, g; scale); start_time = first(t), sampling_interval = dt, channels = (:plus, :cross))
    end

    # Time-domain only, through the allocating hook.
    struct TimeOnly <: AbstractWaveformGenerator end
    AbstractWaveforms.supports_time_domain(::TimeOnly) = true
    AbstractWaveforms.hphc_td(t::AbstractVector{<:Real}, params::NamedTuple, ::TimeOnly) = hcat(params.a .* t, -params.a .* t)
end
