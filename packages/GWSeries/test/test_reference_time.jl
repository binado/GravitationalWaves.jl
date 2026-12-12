using TestItems

@testitem "Relative grids and reference times" setup = [Common] begin
    t_ref = 1126259460.0
    x = TimeSeries(randn(MersenneTwister(1), 64, 2); reference_time = t_ref, sampling_frequency = 64, channels = (:H1, :L1))
    # Coordinates are small relative values; the reference is a label.
    @test start_time(x) == 0
    @test reference_time(x) == t_ref
    @test epoch(x) == t_ref
    @test first(times(x)) == 0
    @test last(times(x)) == 63 / 64
    # Default reference is zero, so absolute-start construction is unchanged.
    y = TimeSeries(parent(x); epoch = t_ref + 0.5, sampling_frequency = 64, channels = (:H1, :L1))
    @test reference_time(y) == 0 && start_time(y) == t_ref + 0.5 && epoch(y) == t_ref + 0.5
    # `epoch` is the absolute start: it wins over start_time and is relative to the reference.
    z = TimeSeries(parent(x); epoch = t_ref + 0.5, reference_time = t_ref, sampling_frequency = 64, channels = (:H1, :L1))
    @test start_time(z) == 0.5 && reference_time(z) == t_ref && epoch(z) == t_ref + 0.5
    # grid_metadata round-trips the relative start without precision loss.
    raw, meta = flatten(z)
    @test grid_metadata(TimeSeries(raw; meta...)) == meta
    @test_throws ArgumentError TimeSeries(parent(x); reference_time = NaN, sampling_frequency = 64, channels = (:H1, :L1))
end

@testitem "Different references never compare equal" setup = [Common] begin
    t_ref = 1126259460.0
    mk(ref; kw...) = TimeSeries(ones(32, 1); reference_time = ref, sampling_frequency = 32, channels = (:H1,), kw...)
    a, b = mk(t_ref), mk(t_ref + 1 / 32)
    @test_throws "reference times differ" a .+ b
    @test_throws "reference times differ" check_same_grid(a, b)
    @test a .+ mk(t_ref) isa TimeSeries
    # One ulp of the reference is a different label, however small.
    @test_throws "reference times differ" a .+ mk(nextfloat(t_ref))
    # Two series without a reference are directly compatible, and unlike a placed one.
    @test mk(0.0) .+ mk(0.0) isa TimeSeries
    @test_throws "reference times differ" mk(0.0) .+ a
    # Sub-ulp (at GPS magnitude) relative offsets are visible on the relative grid.
    tiny = TimeSeries(ones(32, 1); start_time = 1.0e-9, reference_time = t_ref, sampling_frequency = 32, channels = (:H1,))
    @test_throws ArgumentError a .+ tiny
end

@testitem "timeshift moves the reference and nothing else" setup = [Common] begin
    t_ref = 1126259460.0
    x = TimeSeries(randn(MersenneTwister(2), 64, 1); reference_time = t_ref, start_time = 0.25, sampling_frequency = 64, channels = (:H1,))
    y = timeshift(x, 2.0)
    @test parent(y) === parent(x)
    @test times(y) == times(x)
    @test reference_time(y) == t_ref + 2
    @test epoch(y) == epoch(x) + 2
    @test timeshift(y, -2.0) == x
    @test_throws "reference times differ" x .+ y
    @test_throws ArgumentError timeshift(x, Inf)
    h = rfft(x)
    hs = timeshift(h, 3.0)
    @test parent(hs) === parent(h)
    @test reference_time(hs) == t_ref + 3
    # Placing a series at a reference and transforming back preserves the reference.
    @test reference_time(irfft(hs)) == t_ref + 3
    # Zero-reference series can be placed too.
    @test reference_time(timeshift(TimeSeries(ones(8, 1); sampling_frequency = 8, channels = (:H1,)), 5.0)) == 5
end

@testitem "reference_time setter keeps absolute sample times fixed" setup = [Common] begin
    t_ref = 1126259460.0
    x = TimeSeries(randn(MersenneTwister(3), 64, 1); reference_time = t_ref, sampling_frequency = 64, channels = (:H1,))
    y = reference_time(x, t_ref + 1.0)
    @test reference_time(y) == t_ref + 1
    @test start_time(y) == -1.0
    @test epoch(y) == epoch(x)
    @test parent(y) === parent(x)
    # Aligning references makes differently-referenced series compatible.
    other = TimeSeries(ones(64, 1); reference_time = t_ref + 1.0, start_time = -1.0, sampling_frequency = 64, channels = (:H1,))
    @test_throws "reference times differ" x .+ other
    @test x .+ reference_time(other, t_ref) isa TimeSeries
    # Moving the zero point so far that the grid is unresolvable is refused.
    @test_throws ArgumentError reference_time(x, 1.0e17)
    # Spectra keep phase references too.
    h = rfft(x)
    hy = reference_time(h, t_ref + 1.0)
    @test epoch(hy) == epoch(h) && start_time(hy) == -1.0
    @test hy .+ rfft(y) isa FrequencySeries
end

@testitem "Fourier round trips and band slices keep the reference" setup = [Common] begin
    t_ref = 1126259460.0
    for n in (64, 65)
        x = TimeSeries(randn(MersenneTwister(n), n, 2); reference_time = t_ref, start_time = 0.5, sampling_frequency = 64, channels = (:H1, :L1))
        h = rfft(x)
        @test reference_time(h) == t_ref && start_time(h) == 0.5 && epoch(h) == t_ref + 0.5
        band = h[Freq = 10 .. 20]
        @test reference_time(band) == t_ref && start_time(band) == 0.5
        @test_throws "reference times differ" band .+ timeshift(band, 1.0)
        y = irfft(h)
        @test reference_time(y) == t_ref && start_time(y) == 0.5
        @test parent(y) ≈ parent(x)
        @test y .- x isa TimeSeries
        @test crop(x; start = 0.5, stop = 0.75) isa TimeSeries
    end
end

@testitem "Time slices and padding keep the reference" setup = [Common] begin
    x = TimeSeries(randn(MersenneTwister(4), 32, 1); reference_time = 100.0, sampling_frequency = 32, channels = (:H1,))
    @test reference_time(x[5:20, :]) == 100.0
    @test reference_time(pad(x; before = 4, after = 2)) == 100.0
    @test start_time(pad(x; before = 4)) == -4 / 32
end
