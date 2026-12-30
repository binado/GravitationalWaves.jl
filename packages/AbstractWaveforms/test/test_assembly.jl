using TestItems

@testsnippet Setup_assembly begin
    # Backends that count how often assembly evaluates them, and accept only the raw parameters.
    struct CountedQuadrupole <: AlignedSpinQuadrupolarWaveformGenerator{FrequencyDomain}
        evaluations::Base.RefValue{Int}
    end
    struct CountedModes{D <: AbstractDomain} <: HigherModesWaveformGenerator{D}
        evaluations::Base.RefValue{Int}
    end
    const Counted = Union{CountedQuadrupole, CountedModes}
    AbstractWaveforms.fmin(::Counted) = 0.0
    AbstractWaveforms.fmax(::Counted) = nothing

    function AbstractWaveforms.amplitude_phase(
        f::AbstractRange{<:Real},
        params::NamedTuple,
        g::CountedQuadrupole,
    )
        g.evaluations[] += 1
        return (; amplitude = params.a .* f, phase = 0.1 .* f)
    end

    fake_modes(x, params) = reshape(complex.(params.a .* x, x), :, 1)
    function AbstractWaveforms.spherical_modes(
        f,
        params::NamedTuple,
        g::CountedModes{FrequencyDomain},
    )
        g.evaluations[] += 1
        h = fake_modes(f, params)
        return (; mode_indices = ((2, 2),), positive = h, negative = conj.(h))
    end
    function AbstractWaveforms.spherical_modes(
        t,
        params::NamedTuple,
        g::CountedModes{TimeDomain},
    )
        g.evaluations[] += 1
        return (; t, mode_indices = ((2, 2),), modes = fake_modes(t, params))
    end
    AbstractWaveforms.spherical_modes(
        params::NamedTuple,
        g::CountedModes{TimeDomain};
        dt,
    ) = spherical_modes(range(0.0; step = dt, length = 4), params, g)

    # The angle deliberately has another name than `theta_jn`: only `mode_angles` reads it.
    AbstractWaveforms.mode_angles(p::NamedTuple, ::Counted) = (p.angle, 0.2)

    const RAW = (; a = 2.0, angle = 0.4)
    const X = 0.0:1.0:4.0
end

@testitem "one call evaluates the backend once" setup = [Common, Setup_assembly] begin
    using FFTW
    for g in (
            CountedQuadrupole(Ref(0)),
            CountedModes{FrequencyDomain}(Ref(0)),
            CountedModes{TimeDomain}(Ref(0)),
        )
        w = domain(g) == TimeDomain ?
            FourierTransformed(g; ntimes = 16) :
            FourierTransformed(g)
        h, spectrum = hphc(X, RAW, g), hphc(X, RAW, w)
        for (expected, call) in (
                (h, () -> hphc(X, RAW, g)),
                (h, () -> hphc!(similar(h), X, RAW, g)),
                (h, () -> AbstractWaveforms.raw_polarizations(X, RAW, g)),
                (h, () -> AbstractWaveforms.raw_polarizations!(similar(h), X, RAW, g)),
                (spectrum, () -> hphc(X, RAW, w)),
                (spectrum, () -> hphc!(similar(spectrum), X, RAW, w)),
            )
            g.evaluations[] = 0
            @test call() == expected
            @test g.evaluations[] == 1
        end
    end
    g = CountedModes{TimeDomain}(Ref(0))
    @test hphc(RAW, g; dt = 0.5).h == hphc(range(0.0; step = 0.5, length = 4), RAW, g)
    @test g.evaluations[] == 2
end
