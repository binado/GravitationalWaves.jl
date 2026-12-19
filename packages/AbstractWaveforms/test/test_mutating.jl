using TestItems

@testitem "hphc! matches hphc on matrix destinations" setup = [Common] begin
    p = (; mass_1 = 30.0, mass_2 = 30.0)
    f = 0:0.5:100
    for g in (Dummy(nothing), Dummy(60.0), DummyQuadrupole())
        params = g isa DummyQuadrupole ? (; theta_jn = 0.4) : p
        for coords in (f, collect(f))
            out = fill(complex(NaN, NaN), length(f), 2)
            @test hphc!(out, coords, params, g) === out
            @test out == parent(hphc(coords, params, g))
        end
    end

    g = Counting(TimeDomain)
    q = (; a = 1.5)
    t = -1.0:0.25:1.0
    for coords in (t, collect(t))
        out = fill(NaN, length(t), 2)
        @test hphc!(out, coords, q, g; scale = 3.0) === out
        @test out == parent(hphc(coords, q, g; scale = 3.0))
    end
end

@testitem "hphc! matches hphc on series destinations" setup = [Common] begin
    p = (; a = 1.5)
    fd = FrequencySeries(
        fill(complex(NaN, NaN), 9, 2);
        frequency_spacing = 0.5,
        minimum_frequency = 1.0,
        time_samples = 64,
        channels = (:plus, :cross),
    )
    g = Counting(FrequencyDomain)
    storage = parent(fd)
    @test hphc!(fd, p, g) === fd
    @test g.calls[] == 1
    @test parent(fd) === storage
    @test fd == hphc(frequencies(fd), p, g; time_samples = 64)
    @test epoch(fd) == 0.0 && time_samples(fd) == 64

    td = TimeSeries(
        fill(NaN, 9, 2);
        start_time = -1.0,
        reference_time = 1.0e9,
        sampling_interval = 0.25,
        channels = (:plus, :cross),
    )
    g = Counting(TimeDomain)
    storage = parent(td)
    @test hphc!(td, p, g; scale = 2.0) === td
    @test g.calls[] == 1
    @test parent(td) === storage
    @test parent(td) == parent(hphc(times(td), p, g; scale = 2.0))
    @test start_time(td) == -1.0 && reference_time(td) == 1.0e9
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
    hphc!(zeros(ComplexF64, length(f), 2), FrequencyDomain, f, p, fd)
    @test fd.calls[] == 2
    hphc!(zeros(length(t), 2), TimeDomain, t, p, td)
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
        @test_throws DimensionMismatch hphc!(
            zeros(ComplexF64, dims),
            FrequencyDomain,
            f,
            p,
            fd,
        )
        @test_throws DimensionMismatch hphc!(zeros(dims), TimeDomain, t, p, td)
    end
    @test fd.calls[] == td.calls[] == 0
    @test_throws MethodError hphc!(zeros(ComplexF64, n, 2, 1), f, p, fd)
    @test_throws MethodError hphc!(zeros(ComplexF64, 2n), f, p, fd)
    out = permutedims(fill(complex(NaN, NaN), n, 2))'
    @test hphc!(out, f, p, fd) === out
    @test out == parent(hphc(f, p, fd))
end

@testitem "hphc! series destination metadata" setup = [Common] begin
    fd = Counting(FrequencyDomain)
    td = Counting(TimeDomain)
    p = (; a = 1.5)
    f = 0:0.5:2
    bad_channels = FrequencySeries(
        zeros(ComplexF64, 5, 2);
        frequency_spacing = 0.5,
        channels = (:cross, :plus),
    )
    @test_throws "(:plus, :cross)" hphc!(bad_channels, p, fd)
    started = FrequencySeries(
        zeros(ComplexF64, 5, 2);
        start_time = 2.0,
        frequency_spacing = 0.5,
        channels = (:plus, :cross),
    )
    @test_throws "start_time = 0" hphc!(started, p, fd)
    referenced = FrequencySeries(
        zeros(ComplexF64, 5, 2);
        reference_time = 1.0e9,
        frequency_spacing = 0.5,
        channels = (:plus, :cross),
    )
    @test_throws ArgumentError hphc!(referenced, p, fd)
    @test_throws "expected a time-domain destination" hphc!(referenced, p, td)
    @test_throws ArgumentError hphc!(started, f, p, fd)

    timeseries = TimeSeries(zeros(5, 2); sampling_interval = 0.5, channels = (:h1, :l1))
    @test_throws "(:plus, :cross)" hphc!(timeseries, p, td)
    @test_throws "expected a frequency-domain destination" hphc!(timeseries, p, fd)
    univariate = TimeSeries(zeros(5); sampling_interval = 0.5, channel = :plus)
    @test_throws ArgumentError hphc!(univariate, p, td)
    @test fd.calls[] == td.calls[] == 0
end

@testitem "hphc! errors propagate" setup = [Common] begin
    f = 0:0.5:100
    @test_throws MethodError hphc!(
        zeros(ComplexF64, length(f), 2),
        f,
        (30.0, 30.0),
        Dummy(nothing),
    )
    @test_throws MethodError hphc!(
        zeros(ComplexF64, length(f), 2),
        FrequencyDomain,
        f,
        (30.0, 30.0),
        Dummy(nothing),
    )
    @test_throws MethodError hphc!(zeros(5, 2), TimeDomain, 0.0:1.0:4.0, (1.0,), TimeOnly())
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
        hphc!,
        Tuple{
            Matrix{ComplexF64},
            Type{FrequencyDomain},
            typeof(f),
            NamedTuple,
            AbstractWaveformGenerator,
        },
    )
    @test which(
        hphc!,
        Tuple{Matrix{ComplexF64}, Type{FrequencyDomain}, typeof(f), NamedTuple, Dummy},
    ) ==
        fallback_fd
    @test which(
        hphc!,
        Tuple{
            Matrix{ComplexF64},
            Type{FrequencyDomain},
            typeof(f),
            NamedTuple,
            DummyQuadrupole,
        },
    ) ==
        fallback_fd
    fallback_td = which(
        hphc!,
        Tuple{
            Matrix{Float64},
            Type{TimeDomain},
            Vector{Float64},
            NamedTuple,
            AbstractWaveformGenerator,
        },
    )
    @test which(
        hphc!,
        Tuple{Matrix{Float64}, Type{TimeDomain}, Vector{Float64}, NamedTuple, TimeOnly},
    ) ==
        fallback_td
    # Irregular times reach the TD fallback.
    t = [0.0, 0.5, 2.0]
    out = fill(NaN, 3, 2)
    @test hphc!(out, TimeDomain, t, (; a = 2.0), TimeOnly()) === out
    @test out == hphc(TimeDomain, t, (; a = 2.0), TimeOnly())
end

@testitem "native hphc! writes in place" setup = [Common] begin
    # Implements the mutating hook natively; the allocating hook is built on top of it.
    struct InPlace <: AbstractWaveformGenerator
        native::Base.RefValue{Int}
        allocating::Base.RefValue{Int}
    end
    InPlace() = InPlace(Ref(0), Ref(0))
    AbstractWaveforms.domain(::InPlace) = AbstractWaveforms.FrequencyDomain
    function AbstractWaveforms.hphc!(
        out::AbstractMatrix,
        ::Type{FrequencyDomain},
        f::AbstractRange{<:Real},
        params::NamedTuple,
        g::InPlace,
    )
        g.native[] += 1
        out[:, 1] .= complex.(params.a .* f, 1.0)
        out[:, 2] .= complex.(1.0, -params.a .* f)
        return out
    end
    function AbstractWaveforms.hphc(
        ::Type{FrequencyDomain},
        f::AbstractRange{<:Real},
        params::NamedTuple,
        g::InPlace,
    )
        g.allocating[] += 1
        return hphc!(Matrix{ComplexF64}(undef, length(f), 2), FrequencyDomain, f, params, g)
    end

    g = InPlace()
    p = (; a = 1.5)
    f = 0:0.5:4
    n = length(f)
    fallback = which(
        hphc!,
        Tuple{
            Matrix{ComplexF64},
            Type{FrequencyDomain},
            typeof(f),
            NamedTuple,
            AbstractWaveformGenerator,
        },
    )
    @test which(
        hphc!,
        Tuple{Matrix{ComplexF64}, Type{FrequencyDomain}, typeof(f), typeof(p), InPlace},
    ) !=
        fallback
    expected = parent(hphc(f, p, g))
    @test g.allocating[] == 1 && g.native[] == 1

    out = fill(complex(NaN, NaN), n, 2)
    @test hphc!(out, f, p, g) === out
    @test out == expected
    series = FrequencySeries(
        fill(complex(NaN, NaN), n, 2);
        frequency_spacing = 0.5,
        channels = (:plus, :cross),
    )
    storage = parent(series)
    @test hphc!(series, p, g) === series
    @test parent(series) === storage
    @test parent(series) == expected
    @test g.allocating[] == 1
    @test g.native[] == 3
    @test_throws DimensionMismatch hphc!(zeros(ComplexF64, n + 1, 2), f, p, g)
    @test g.native[] == 3
end
