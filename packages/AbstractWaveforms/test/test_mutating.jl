using TestItems

@testitem "hphc! matches hphc on matrix destinations" setup = [Common] begin
    p = (; mass_1 = 30.0, mass_2 = 30.0)
    f = 0:0.5:100
    grid = spectral_grid(f)
    for g in (Dummy(nothing), Dummy(60.0), DummyQuadrupole())
        params = g isa DummyQuadrupole ? (; theta_jn = 0.4) : p
        out = fill(complex(NaN, NaN), length(f), 2)
        @test hphc!(out, grid, params, g) === out
        @test out == hphc(grid, params, g)
        series = FrequencySeries(zeros(length(f), 1); start_time = 1.0e9, frequency_spacing = 0.5, channels = (:H1,))
        fill!(out, complex(NaN, NaN))
        @test hphc!(out, series, params, g) === out
        @test out == parent(hphc(series, params, g))
    end

    g = Counting()
    q = (; a = 1.5)
    tgrid = TimeGrid(-1.0, 0.25, 9; reference = 1.0e9)
    out = fill(NaN, 9, 2)
    @test hphc!(out, tgrid, q, g) === out
    @test out == hphc(tgrid, q, g)
    @test hphc!(out, tgrid, q, g; scale = 3.0) === out
    @test out == hphc(tgrid, q, g; scale = 3.0)
    series = TimeSeries(zeros(9, 1); start_time = -1.0, reference_time = 1.0e9, sampling_interval = 0.25, channels = (:H1,))
    fill!(out, NaN)
    @test hphc!(out, series, q, g; scale = 3.0) === out
    @test out == parent(hphc(series, q, g; scale = 3.0))
end

@testitem "hphc! matches hphc on series destinations" setup = [Common] begin
    g = Counting()
    p = (; a = 1.5)
    fd = FrequencySeries(fill(complex(NaN, NaN), 9, 2); frequency_spacing = 0.5, minimum_frequency = 1.0, time_samples = 64, channels = (:plus, :cross))
    storage = parent(fd)
    @test hphc!(fd, p, g) === fd
    @test parent(fd) === storage
    @test fd == hphc(fd, p, g)
    @test epoch(fd) == 0.0 && time_samples(fd) == 64

    td = TimeSeries(fill(NaN, 9, 2); start_time = -1.0, reference_time = 1.0e9, sampling_interval = 0.25, channels = (:plus, :cross))
    storage = parent(td)
    @test hphc!(td, p, g; scale = 2.0) === td
    @test parent(td) === storage
    @test td == hphc(td, p, g; scale = 2.0)
    @test start_time(td) == -1.0 && reference_time(td) == 1.0e9
end

@testitem "hphc! evaluates the backend once" setup = [Common] begin
    g = Counting()
    p = (; a = 1.5)
    f = 0:0.5:4
    tgrid = TimeGrid(-1.0, 0.25, 9)
    hphc!(zeros(ComplexF64, length(f), 2), spectral_grid(f), p, g)
    @test g.calls[] == 1
    hphc!(zeros(9, 2), tgrid, p, g)
    @test g.calls[] == 2
    hphc!(FrequencySeries(zeros(ComplexF64, length(f), 2); frequency_spacing = 0.5, channels = (:plus, :cross)), p, g)
    @test g.calls[] == 3
    hphc!(TimeSeries(zeros(9, 2); start_time = -1.0, sampling_interval = 0.25, channels = (:plus, :cross)), p, g)
    @test g.calls[] == 4
    hphc_fd!(zeros(ComplexF64, length(f), 2), f, p, g)
    @test g.calls[] == 5
    hphc_td!(zeros(9, 2), parent(tgrid), p, g)
    @test g.calls[] == 6
end

@testitem "hphc! destination shapes" setup = [Common] begin
    g = Counting()
    p = (; a = 1.5)
    f = 0:0.5:4
    n = length(f)
    grid = spectral_grid(f)
    tgrid = TimeGrid(-1.0, 0.25, n)
    for dims in ((n, 1), (n, 3), (n + 1, 2), (n - 1, 2), (1, 2), (2n, 1), (1, 2n))
        @test_throws DimensionMismatch hphc!(zeros(ComplexF64, dims), grid, p, g)
        @test_throws DimensionMismatch hphc!(zeros(dims), tgrid, p, g)
        @test_throws DimensionMismatch hphc_fd!(zeros(ComplexF64, dims), f, p, g)
        @test_throws DimensionMismatch hphc_td!(zeros(dims), parent(tgrid), p, g)
    end
    # Shape errors are raised before the backend runs.
    @test g.calls[] == 0
    # Non-matrix destinations, including those with trailing singleton dimensions, have no method.
    @test_throws MethodError hphc!(zeros(ComplexF64, n, 2, 1), grid, p, g)
    @test_throws MethodError hphc!(zeros(ComplexF64, 2n), grid, p, g)
    # A transposed view is one-based and has the right shape, so it is a valid destination.
    out = permutedims(fill(complex(NaN, NaN), n, 2))'
    @test hphc!(out, grid, p, g) === out
    @test out == hphc(grid, p, g)
end

@testitem "hphc! series destination metadata" setup = [Common] begin
    g = Counting()
    p = (; a = 1.5)
    bad_channels = FrequencySeries(zeros(ComplexF64, 5, 2); frequency_spacing = 0.5, channels = (:cross, :plus))
    @test_throws "(:plus, :cross)" hphc!(bad_channels, p, g)
    started = FrequencySeries(zeros(ComplexF64, 5, 2); start_time = 2.0, frequency_spacing = 0.5, channels = (:plus, :cross))
    @test_throws "start_time = 0" hphc!(started, p, g)
    referenced = FrequencySeries(zeros(ComplexF64, 5, 2); reference_time = 1.0e9, frequency_spacing = 0.5, channels = (:plus, :cross))
    @test_throws ArgumentError hphc!(referenced, p, g)
    td = TimeSeries(zeros(5, 2); sampling_interval = 0.5, channels = (:h1, :l1))
    @test_throws ArgumentError hphc!(td, p, g)
    @test_throws ArgumentError hphc!(started, SpectralGrid(0.0:1.0:4.0), p, g)
    @test_throws ArgumentError hphc!(td, td, p, g)
    univariate = TimeSeries(zeros(5); sampling_interval = 0.5, channel = :plus)
    @test_throws ArgumentError hphc!(univariate, p, g)
    @test g.calls[] == 0
end

@testitem "hphc! native domains" setup = [Common] begin
    p = (; mass_1 = 30.0, mass_2 = 30.0)
    tgrid = TimeGrid(-1.0, 0.25, 5)
    @test_throws "does not natively support the time domain" hphc!(zeros(5, 2), tgrid, p, Dummy(nothing))
    @test_throws ArgumentError hphc!(TimeSeries(zeros(5, 2); start_time = -1.0, sampling_interval = 0.25, channels = (:plus, :cross)), p, Dummy(nothing))
    q = (; a = 1.0)
    @test_throws "does not natively support the frequency domain" hphc!(zeros(ComplexF64, 5, 2), spectral_grid(0:0.5:2), q, TimeOnly())
    @test_throws ArgumentError hphc!(FrequencySeries(zeros(ComplexF64, 5, 2); frequency_spacing = 0.5, channels = (:plus, :cross)), q, TimeOnly())
    out = fill(NaN, 5, 2)
    @test hphc!(out, tgrid, q, TimeOnly()) === out
    @test out == hphc(tgrid, q, TimeOnly())
end

@testitem "hphc! errors propagate" setup = [Common] begin
    f = 0:0.5:100
    grid = spectral_grid(f)
    # Unsupported parameters reach the backend unchanged; the fallbacks catch nothing.
    @test_throws MethodError hphc!(zeros(ComplexF64, length(f), 2), grid, (30.0, 30.0), Dummy(nothing))
    @test_throws MethodError hphc_fd!(zeros(ComplexF64, length(f), 2), f, (30.0, 30.0), Dummy(nothing))
    @test_throws MethodError hphc_td!(zeros(5, 2), 0.0:1.0:4.0, (1.0,), TimeOnly())
    # FD paths take no keyword arguments.
    @test_throws MethodError hphc!(zeros(ComplexF64, length(f), 2), grid, (; mass_1 = 30.0), Dummy(nothing); scale = 2.0)
    # Element-conversion errors propagate from the copy.
    @test_throws InexactError hphc!(zeros(length(f), 2), grid, (; mass_1 = 30.0), Dummy(nothing))
end

@testitem "mutating hooks resolve to the generic fallbacks" setup = [Common] begin
    f = 0:0.5:4
    fallback_fd = which(hphc_fd!, Tuple{Matrix{ComplexF64}, typeof(f), NamedTuple, AbstractWaveformGenerator})
    @test which(hphc_fd!, Tuple{Matrix{ComplexF64}, typeof(f), NamedTuple, Dummy}) == fallback_fd
    @test which(hphc_fd!, Tuple{Matrix{ComplexF64}, typeof(f), NamedTuple, DummyQuadrupole}) == fallback_fd
    fallback_td = which(hphc_td!, Tuple{Matrix{Float64}, Vector{Float64}, NamedTuple, AbstractWaveformGenerator})
    @test which(hphc_td!, Tuple{Matrix{Float64}, Vector{Float64}, NamedTuple, TimeOnly}) == fallback_td
    # Irregular times reach the TD fallback.
    t = [0.0, 0.5, 2.0]
    out = fill(NaN, 3, 2)
    @test hphc_td!(out, t, (; a = 2.0), TimeOnly()) === out
    @test out == hphc_td(t, (; a = 2.0), TimeOnly())
end

@testitem "native hphc_fd! writes in place" setup = [Common] begin
    # Implements the mutating hook natively; the allocating hook is built on top of it.
    struct InPlace <: AbstractWaveformGenerator
        native::Base.RefValue{Int}
        allocating::Base.RefValue{Int}
    end
    InPlace() = InPlace(Ref(0), Ref(0))
    AbstractWaveforms.supports_frequency_domain(::InPlace) = true
    function AbstractWaveforms.hphc_fd!(out::AbstractMatrix, f::AbstractRange{Float64}, params::NamedTuple, g::InPlace)
        g.native[] += 1
        out[:, 1] .= complex.(params.a .* f, 1.0)
        out[:, 2] .= complex.(1.0, -params.a .* f)
        return out
    end
    function AbstractWaveforms.hphc_fd(f::AbstractRange{Float64}, params::NamedTuple, g::InPlace)
        g.allocating[] += 1
        return hphc_fd!(Matrix{ComplexF64}(undef, length(f), 2), f, params, g)
    end

    g = InPlace()
    p = (; a = 1.5)
    f = 0:0.5:4
    n = length(f)
    grid = SpectralGrid(f)
    fallback = which(hphc_fd!, Tuple{Matrix{ComplexF64}, typeof(f), NamedTuple, AbstractWaveformGenerator})
    @test which(hphc_fd!, Tuple{Matrix{ComplexF64}, typeof(f), typeof(p), InPlace}) != fallback
    expected = hphc(grid, p, g)
    @test g.allocating[] == 1 && g.native[] == 1

    out = fill(complex(NaN, NaN), n, 2)
    @test hphc!(out, grid, p, g) === out
    @test out == expected
    series = FrequencySeries(fill(complex(NaN, NaN), n, 2); frequency_spacing = 0.5, channels = (:plus, :cross))
    storage = parent(series)
    @test hphc!(series, p, g) === series
    @test parent(series) === storage
    @test parent(series) == expected
    fill!(out, complex(NaN, NaN))
    @test hphc!(out, series, p, g) === out
    @test out == expected
    # A wrapped frequency-domain generator keeps the native in-place hook on its own domain.
    w = FourierTransformed(g)
    fill!(out, complex(NaN, NaN))
    @test hphc!(out, grid, p, w) === out
    @test out == expected
    fill!(out, complex(NaN, NaN))
    @test hphc_fd!(out, f, p, w) === out
    @test out == expected
    # Every mutating call above ran the native kernel once and never the allocating hook.
    @test g.allocating[] == 1
    @test g.native[] == 6
    @test_throws DimensionMismatch hphc!(zeros(ComplexF64, n + 1, 2), grid, p, g)
    @test g.native[] == 6
end

@testitem "no method ambiguities between grid, series and coordinate methods" setup = [Common] begin
    Aqua.test_ambiguities(AbstractWaveforms)
    p = (; a = 1.5)
    g = Counting()
    # Grids are ranges and univariate series are vectors: the typed methods win, never the untyped one.
    @test hphc(SpectralGrid(0:0.5:4), p, g) isa Matrix
    @test hphc(TimeGrid(0:0.5:4), p, g) isa Matrix
    @test hphc(FrequencySeries(zeros(9); frequency_spacing = 0.5, channel = :H1), p, g) isa FrequencySeries
    @test hphc(TimeSeries(zeros(9); sampling_interval = 0.5, channel = :H1), p, g) isa TimeSeries
    @test_throws "SpectralGrid(f)" hphc(collect(0:0.5:4), p, g)
end
