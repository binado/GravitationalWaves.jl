using TestItems

@testitem "hphc! matches hphc on matrix destinations" setup = [Common] begin
    @test polarizations === hphc
    @test polarizations! === hphc!
    p = (; mass_1 = 30.0, mass_2 = 30.0)
    f = 0:0.5:100
    for g in (Dummy(nothing), Dummy(60.0), DummyQuadrupole())
        params = g isa DummyQuadrupole ? (; theta_jn = 0.4) : p
        for coords in (f, collect(f))
            out = fill(complex(NaN, NaN), length(f), 2)
            @test hphc!(out, coords, params, g) === out
            @test out == hphc(coords, params, g)
        end
    end

    g = Counting(TimeDomain)
    q = (; a = 1.5)
    t = -1.0:0.25:1.0
    for coords in (t, collect(t))
        out = fill(NaN, length(t), 2)
        @test hphc!(out, coords, q, g; scale = 3.0) === out
        @test out == hphc(coords, q, g; scale = 3.0)
    end
end

@testitem "hphc! evaluates the backend once" setup = [Common] begin
    p = (; a = 1.5)
    f = 0:0.5:4
    t = -1.0:0.25:1.0
    fd = Counting(FrequencyDomain)
    td = Counting(TimeDomain)
    hphc!(zeros(ComplexF64, length(f), 2), f, p, fd)
    @test fd.calls[] == 1
    hphc!(zeros(length(t), 2), t, p, td)
    @test td.calls[] == 1
    AbstractWaveforms.raw_polarizations!(zeros(ComplexF64, length(f), 2), f, p, fd)
    @test fd.calls[] == 2
    AbstractWaveforms.raw_polarizations!(zeros(length(t), 2), t, p, td)
    @test td.calls[] == 2
end

@testitem "hphc! destination shapes" setup = [Common] begin
    fd = Counting(FrequencyDomain)
    td = Counting(TimeDomain)
    p = (; a = 1.5)
    f = 0:0.5:4
    t = -1.0:0.25:1.0
    n = length(f)
    for dims in ((n, 1), (n, 3), (n + 1, 2), (n - 1, 2), (1, 2), (2n, 1), (1, 2n))
        @test_throws DimensionMismatch hphc!(zeros(ComplexF64, dims), f, p, fd)
        @test_throws DimensionMismatch hphc!(zeros(dims), t, p, td)
        @test_throws DimensionMismatch AbstractWaveforms.raw_polarizations!(
            zeros(ComplexF64, dims),
            f,
            p,
            fd,
        )
        @test_throws DimensionMismatch AbstractWaveforms.raw_polarizations!(
            zeros(dims),
            t,
            p,
            td,
        )
    end
    @test fd.calls[] == td.calls[] == 0
    @test_throws MethodError hphc!(zeros(ComplexF64, n, 2, 1), f, p, fd)
    @test_throws MethodError hphc!(zeros(ComplexF64, 2n), f, p, fd)
    out = permutedims(fill(complex(NaN, NaN), n, 2))'
    @test hphc!(out, f, p, fd) === out
    @test out == hphc(f, p, fd)
end

@testitem "hphc! errors propagate" setup = [Common] begin
    f = 0:0.5:100
    @test_throws MethodError hphc!(
        zeros(ComplexF64, length(f), 2),
        f,
        (30.0, 30.0),
        Dummy(nothing),
    )
    @test_throws MethodError AbstractWaveforms.raw_polarizations!(
        zeros(ComplexF64, length(f), 2),
        f,
        (30.0, 30.0),
        Dummy(nothing),
    )
    @test_throws MethodError AbstractWaveforms.raw_polarizations!(
        zeros(5, 2),
        0.0:1.0:4.0,
        (1.0,),
        TimeOnly(),
    )
    @test_throws MethodError hphc!(
        zeros(ComplexF64, length(f), 2),
        f,
        (; mass_1 = 30.0),
        Dummy(nothing);
        scale = 2.0,
    )
    @test_throws InexactError hphc!(
        zeros(length(f), 2),
        f,
        (; mass_1 = 30.0),
        Dummy(nothing),
    )
end

@testitem "mutating hooks resolve to the generic fallbacks" setup = [Common] begin
    f = 0:0.5:4
    fallback_fd = which(
        AbstractWaveforms.raw_polarizations!,
        Tuple{Matrix{ComplexF64}, typeof(f), NamedTuple, AbstractWaveformGenerator},
    )
    @test which(
        AbstractWaveforms.raw_polarizations!,
        Tuple{Matrix{ComplexF64}, typeof(f), NamedTuple, Dummy},
    ) ==
        fallback_fd
    @test which(
        AbstractWaveforms.raw_polarizations!,
        Tuple{Matrix{ComplexF64}, typeof(f), NamedTuple, DummyQuadrupole},
    ) ==
        fallback_fd
    fallback_td = which(
        AbstractWaveforms.raw_polarizations!,
        Tuple{Matrix{Float64}, Vector{Float64}, NamedTuple, AbstractWaveformGenerator},
    )
    @test which(
        AbstractWaveforms.raw_polarizations!,
        Tuple{Matrix{Float64}, Vector{Float64}, NamedTuple, TimeOnly},
    ) ==
        fallback_td
    # Irregular times reach the TD fallback.
    t = [0.0, 0.5, 2.0]
    out = fill(NaN, 3, 2)
    @test AbstractWaveforms.raw_polarizations!(out, t, (; a = 2.0), TimeOnly()) === out
    @test out == AbstractWaveforms.raw_polarizations(t, (; a = 2.0), TimeOnly())
end

@testitem "native hphc! writes in place" setup = [Common] begin
    # Implements the mutating hook natively; the allocating hook is built on top of it.
    struct InPlace <: AbstractWaveformGenerator{FrequencyDomain}
        native::Base.RefValue{Int}
        allocating::Base.RefValue{Int}
    end
    InPlace() = InPlace(Ref(0), Ref(0))
    function AbstractWaveforms.raw_polarizations!(
        out::AbstractMatrix,
        f::AbstractRange{<:Real},
        params::NamedTuple,
        g::InPlace,
    )
        g.native[] += 1
        out[:, 1] .= complex.(params.a .* f, 1.0)
        out[:, 2] .= complex.(1.0, -params.a .* f)
        return out
    end
    function AbstractWaveforms.raw_polarizations(
        f::AbstractRange{<:Real},
        params::NamedTuple,
        g::InPlace,
    )
        g.allocating[] += 1
        return AbstractWaveforms.raw_polarizations!(
            Matrix{ComplexF64}(undef, length(f), 2),
            f,
            params,
            g,
        )
    end

    g = InPlace()
    p = (; a = 1.5)
    f = 0:0.5:4
    n = length(f)
    fallback = which(
        AbstractWaveforms.raw_polarizations!,
        Tuple{Matrix{ComplexF64}, typeof(f), NamedTuple, AbstractWaveformGenerator},
    )
    @test which(
        AbstractWaveforms.raw_polarizations!,
        Tuple{Matrix{ComplexF64}, typeof(f), typeof(p), InPlace},
    ) !=
        fallback
    expected = hphc(f, p, g)
    @test g.allocating[] == 1 && g.native[] == 1

    out = fill(complex(NaN, NaN), n, 2)
    @test hphc!(out, f, p, g) === out
    @test out == expected
    @test g.allocating[] == 1
    @test g.native[] == 2
    @test_throws DimensionMismatch hphc!(zeros(ComplexF64, n + 1, 2), f, p, g)
    @test g.native[] == 2
end
