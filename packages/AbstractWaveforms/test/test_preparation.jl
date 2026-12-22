using TestItems

@testsnippet Setup_preparation begin
    # Every route to the polarizations, counting preparations of raw parameters. The fakes
    # evaluate only `Prepared` values, whose fields inherited assembly must not read.
    struct CountedDirect{D <: AbstractDomain} <: AbstractWaveformGenerator{D}
        prepared::Base.RefValue{Int}
    end
    struct CountedQuadrupole <: AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}
        prepared::Base.RefValue{Int}
    end
    struct CountedModes{D <: AbstractDomain} <: HigherModesWaveformGenerator{D}
        prepared::Base.RefValue{Int}
    end
    const Counted = Union{CountedDirect, CountedQuadrupole, CountedModes}

    function AbstractWaveforms.waveform_parameters(g::Counted, params::NamedTuple)
        g.prepared[] += 1
        return Prepared(g, params)
    end
    AbstractWaveforms.waveform_parameters(g::Counted, p::Prepared) = reuse(g, p)
    AbstractWaveforms.minimum_frequency(::Counted) = 0.0
    AbstractWaveforms.maximum_frequency(::Counted) = nothing

    function AbstractWaveforms.polarizations(
        f::AbstractRange{<:Real},
        params,
        g::CountedDirect{FrequencyDomain},
    )
        p = waveform_parameters(g, params)
        return complex.(hcat(p.values.a .* f, f))
    end
    function AbstractWaveforms.polarizations(
        t::AbstractVector{<:Real},
        params,
        g::CountedDirect{TimeDomain},
    )
        p = waveform_parameters(g, params)
        return hcat(p.values.a .* t, t)
    end
    function AbstractWaveforms.hphc(params, g::CountedDirect{TimeDomain}; dt)
        t = range(0.0; step = dt, length = 4)
        return hphc(t, params, g)
    end

    function AbstractWaveforms.amplitude_phase(
        f::AbstractRange{<:Real},
        p::Prepared,
        ::CountedQuadrupole,
    )
        return (; amplitude = p.values.a .* f, phase = 0.1 .* f)
    end

    fake_modes(x, p) = reshape(complex.(p.values.a .* x, x), :, 1)
    function AbstractWaveforms.spherical_modes(
        f,
        p::Prepared,
        ::CountedModes{FrequencyDomain},
    )
        h = fake_modes(f, p)
        return (; mode_indices = ((2, 2),), positive = h, negative = conj.(h))
    end
    function AbstractWaveforms.spherical_modes(t, p::Prepared, ::CountedModes{TimeDomain})
        return (; t, mode_indices = ((2, 2),), modes = fake_modes(t, p))
    end
    function AbstractWaveforms.spherical_modes(p::Prepared, g::CountedModes{TimeDomain}; dt)
        return spherical_modes(range(0.0; step = dt, length = 4), p, g)
    end

    # The angle deliberately has another name than `theta_jn`.
    AbstractWaveforms.mode_angles(p::Prepared, ::CountedQuadrupole) = (p.values.angle, 0.0)
    AbstractWaveforms.mode_angles(p::Prepared, ::CountedModes) = (p.values.angle, 0.2)

    const RAW = (; a = 2.0, angle = 0.4)
    const X = 0.0:1.0:4.0

    # Implement a route but not `waveform_parameters`.
    struct UnpreparedQuadrupole <:
        AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain} end
    AbstractWaveforms.amplitude_phase(f, p, ::UnpreparedQuadrupole) = (;
        amplitude = one.(f),
        phase = zero.(f),
    )
    struct UnpreparedModes{D <: AbstractDomain} <: HigherModesWaveformGenerator{D} end
    AbstractWaveforms.spherical_modes(f, p, ::UnpreparedModes{FrequencyDomain}) = (;
        mode_indices = ((2, 2),),
        positive = zeros(ComplexF64, length(f), 1),
        negative = zeros(ComplexF64, length(f), 1),
    )
    AbstractWaveforms.spherical_modes(t, p, ::UnpreparedModes{TimeDomain}) = (;
        t,
        mode_indices = ((2, 2),),
        modes = zeros(ComplexF64, length(t), 1),
    )
    AbstractWaveforms.spherical_modes(
        p,
        g::UnpreparedModes{TimeDomain};
        dt,
    ) = spherical_modes(range(0.0; step = dt, length = 4), p, g)
end

@testitem "raw calls prepare once and prepared calls never" setup = [
    Common,
    Setup_preparation,
] begin
    fakes = (
        CountedDirect{FrequencyDomain}(Ref(0)),
        CountedDirect{TimeDomain}(Ref(0)),
        CountedQuadrupole(Ref(0)),
        CountedModes{FrequencyDomain}(Ref(0)),
        CountedModes{TimeDomain}(Ref(0)),
    )
    for g in fakes
        p = waveform_parameters(g, RAW)
        @test waveform_parameters(g, p) === p
        expected = hphc(X, p, g)
        calls = Any[
            q -> parent(hphc(X, q, g)),
            q -> AbstractWaveforms.polarizations(X, q, g),
            q -> AbstractWaveforms.polarizations!(similar(parent(expected)), X, q, g),
            q -> hphc!(similar(parent(expected)), X, q, g),
            q -> parent(hphc!(similar(expected), q, g)),
        ]
        for call in calls
            g.prepared[] = 0
            @test call(RAW) == parent(expected)
            @test g.prepared[] == 1
            @test call(p) == parent(expected)
            @test g.prepared[] == 1
        end
        if domain(g) == TimeDomain
            g.prepared[] = 0
            span = hphc(RAW, g; dt = 0.5)
            @test g.prepared[] == 1
            @test hphc(p, g; dt = 0.5) == span
            @test g.prepared[] == 1
        end
    end
end

@testitem "wrappers prepare for the inner generator" setup = [
    Common,
    Setup_preparation,
] begin
    using FFTW
    for g in (
            CountedDirect{TimeDomain}(Ref(0)),
            CountedModes{TimeDomain}(Ref(0)),
            CountedDirect{FrequencyDomain}(Ref(0)),
            CountedQuadrupole(Ref(0)),
            CountedModes{FrequencyDomain}(Ref(0)),
        )
        w = FourierTransformed(g)
        kwargs = domain(w) == FrequencyDomain ? (; time_samples = 16) : (;)
        p = waveform_parameters(w, RAW)
        @test p.generator === g
        @test waveform_parameters(w, p) === p
        g.prepared[] = 0
        h = hphc(X, RAW, w; kwargs...)
        @test g.prepared[] == 1
        @test hphc(X, p, w; kwargs...) == h
        @test hphc!(similar(parent(h)), X, p, w; kwargs...) == parent(h)
        @test g.prepared[] == 1
        @test hphc!(similar(parent(h)), X, RAW, w; kwargs...) == parent(h)
        @test g.prepared[] == 2
    end
end

@testitem "assembly needs waveform_parameters" setup = [Common, Setup_preparation] begin
    params = (; theta_jn = 0.4)
    for g in (
            UnpreparedQuadrupole(),
            UnpreparedModes{FrequencyDomain}(),
            UnpreparedModes{TimeDomain}(),
        )
        for call in (
                () -> waveform_parameters(g, params),
                () -> hphc(X, params, g),
                () -> AbstractWaveforms.polarizations(X, params, g),
            )
            err = try
                call()
            catch e
                e
            end
            @test err isa MethodError
            @test err.f === waveform_parameters
        end
    end
    g = UnpreparedModes{TimeDomain}()
    @test_throws MethodError hphc(params, g; dt = 0.5)
end
