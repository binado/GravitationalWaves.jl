using TestItems

@testitem "Relative grids and reference times" setup = [Common] begin
    t_ref = 1126259460.0
    x = TimeSeries(
        randn(MersenneTwister(1), 64, 2);
        reference_time = t_ref,
        sampling_frequency = 64,
        channels = (:H1, :L1),
    )
    # Coordinates are small relative values; the reference is a label.
    @test start_time(x) == 0
    @test reference_time(x) == t_ref
    @test epoch(x) == t_ref
    @test first(times(x)) == 0
    @test last(times(x)) == 63 / 64
    # Default reference is zero, so absolute-start construction is unchanged.
    y = TimeSeries(
        parent(x);
        start_time = t_ref + 0.5,
        sampling_frequency = 64,
        channels = (:H1, :L1),
    )
    @test reference_time(y) == 0 && start_time(y) == t_ref + 0.5 && epoch(y) == t_ref + 0.5
    # `epoch` is the absolute start, `reference_time + start_time`.
    z = TimeSeries(
        parent(x);
        start_time = 0.5,
        reference_time = t_ref,
        sampling_frequency = 64,
        channels = (:H1, :L1),
    )
    @test start_time(z) == 0.5 && reference_time(z) == t_ref && epoch(z) == t_ref + 0.5
    # grid_metadata round-trips the relative start without precision loss.
    raw, meta = flatten(z)
    @test grid_metadata(TimeSeries(raw; meta...)) == meta
    @test_throws ArgumentError TimeSeries(
        parent(x);
        reference_time = NaN,
        sampling_frequency = 64,
        channels = (:H1, :L1),
    )
end

@testitem "Different references never compare equal" setup = [Common] begin
    t_ref = 1126259460.0
    mk(ref; kw...) = TimeSeries(
        ones(32, 1);
        reference_time = ref,
        sampling_frequency = 32,
        channels = (:H1,),
        kw...,
    )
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
    tiny = TimeSeries(
        ones(32, 1);
        start_time = 1.0e-9,
        reference_time = t_ref,
        sampling_frequency = 32,
        channels = (:H1,),
    )
    @test_throws ArgumentError a .+ tiny
end

@testitem "timeshift moves the reference and nothing else" setup = [Common] begin
    t_ref = 1126259460.0
    x = TimeSeries(
        randn(MersenneTwister(2), 64, 1);
        reference_time = t_ref,
        start_time = 0.25,
        sampling_frequency = 64,
        channels = (:H1,),
    )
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
    @test reference_time(timeshift(
        TimeSeries(ones(8, 1); sampling_frequency = 8, channels = (:H1,)),
        5.0,
    )) ==
        5
end

@testitem "reference_time setter keeps absolute sample times fixed" setup = [Common] begin
    t_ref = 1126259460.0
    x = TimeSeries(
        randn(MersenneTwister(3), 64, 1);
        reference_time = t_ref,
        sampling_frequency = 64,
        channels = (:H1,),
    )
    y = reference_time(x, t_ref + 1.0)
    @test reference_time(y) == t_ref + 1
    @test start_time(y) == -1.0
    @test epoch(y) == epoch(x)
    @test parent(y) === parent(x)
    # Aligning references makes differently-referenced series compatible.
    other = TimeSeries(
        ones(64, 1);
        reference_time = t_ref + 1.0,
        start_time = -1.0,
        sampling_frequency = 64,
        channels = (:H1,),
    )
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
        x = TimeSeries(
            randn(MersenneTwister(n), n, 2);
            reference_time = t_ref,
            start_time = 0.5,
            sampling_frequency = 64,
            channels = (:H1, :L1),
        )
        h = rfft(x)
        @test reference_time(h) == t_ref && start_time(h) == 0.5 && epoch(h) == t_ref + 0.5
        band = h[𝑓 = 10 .. 20]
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
    x = TimeSeries(
        randn(MersenneTwister(4), 32, 1);
        reference_time = 100.0,
        sampling_frequency = 32,
        channels = (:H1,),
    )
    @test reference_time(x[5:20, :]) == 100.0
    @test reference_time(pad(x; before = 4, after = 2)) == 100.0
    @test start_time(pad(x; before = 4)) == -4 / 32
end

@testitem "Positional range constructors" setup = [Common] begin
    t = range(10.0; step = 0.25, length = 8)
    v = collect(1.0:8.0)
    u = TimeSeries(v, t, :H1)
    @test ndims(u) == 1 && channels(u) == (:H1,)
    @test times(u) == t && start_time(u) == 10 && sampling_interval(u) == 0.25
    @test u == TimeSeries(v; channel = :H1, start_time = 10.0, sampling_interval = 0.25)
    # A tuple or vector of names stores a one-column matrix, as for the `channels` keyword.
    m1 = TimeSeries(v, t, (:H1,))
    @test ndims(m1) == 2 && size(m1) == (8, 1)
    @test TimeSeries(v, t, [:H1]) == m1
    a = reshape(collect(1.0:16.0), 8, 2)
    m = TimeSeries(a, t, (:H1, :L1); reference_time = 100.0)
    @test size(m) == (8, 2) &&
        reference_time(m) == 100 &&
        start_time(m) == 10 &&
        epoch(m) == 110
    @test grid_metadata(m) ==
        grid_metadata(TimeSeries(
            a;
            channels = (:H1, :L1),
            start_time = 10.0,
            reference_time = 100.0,
            sampling_interval = 0.25,
        ))
    # A grid with plain names keeps its reference.
    g = TimeGrid(10.0, 0.25, 8; reference = 100.0)
    @test reference_time(TimeSeries(a, g, (:H1, :L1))) == 100
    # Names in a tuple give a one-column matrix for a grid too, as for a range.
    @test reference_time(TimeSeries(v, g, (:H1,))) == 100 &&
        ndims(TimeSeries(v, g, (:H1,))) == 2
    @test reference_time(TimeSeries(v, g, :H1)) == 100
    @test_throws DimensionMismatch TimeSeries(v, t[1:4], :H1)
    @test_throws DimensionMismatch TimeSeries(a, t[1:4], (:H1, :L1))
    @test_throws ArgumentError TimeSeries(a, t, (:H1, :H1))

    f = range(0.0; step = 0.5, length = 4)
    h = FrequencySeries(
        complex.(ones(4, 2)),
        f,
        (:H1, :L1);
        reference_time = 5.0,
        start_time = 1.0,
        time_samples = 6,
    )
    @test frequencies(h) == f &&
        time_samples(h) == 6 &&
        reference_time(h) == 5 &&
        start_time(h) == 1
    hu = FrequencySeries(ones(4), f, :H1)
    @test ndims(hu) == 1 && channels(hu) == (:H1,)
    @test_throws DimensionMismatch FrequencySeries(ones(4), f[1:2], :H1)
    sg = SpectralGrid(0.5, 4, 1.0, 6; reference = 5.0)
    @test reference_time(FrequencySeries(complex.(ones(4, 2)), sg, (:H1, :L1))) == 5
    @test time_samples(FrequencySeries(complex.(ones(4, 2)), sg, (:H1, :L1))) == 6
end

@testitem "Plans keep the reference time" setup = [Common] begin
    t_ref = 1126259460.0
    for n in (7, 8)
        x = TimeSeries(
            randn(MersenneTwister(n), n, 2);
            start_time = 0.25,
            reference_time = t_ref,
            sampling_interval = 0.125,
            channels = (:H1, :L1),
        )
        p = plan_rfft(x)
        h = p * x
        @test reference_time(h) == t_ref && start_time(h) == 0.25 && epoch(h) == epoch(x)
        @test grid_metadata(h) == grid_metadata(rfft(x))
        y = inv(p) * h
        @test grid_metadata(y) == grid_metadata(x)
        @test parent(y) ≈ parent(x)
        @test grid_metadata(plan_irfft(h, n) * h) == grid_metadata(x)
        @test inv(plan_irfft(h, n)) * y ≈ h
        # A destination with another reference is rejected before anything is written.
        other = reference_time(rfft(x), t_ref + 1.0)
        @test_throws "reference times differ" mul!(other, p, x)
        @test_throws "reference times differ" p * timeshift(x, 1.0)
    end
end

@testitem "Prepared plans keep the storage precision" setup = [Common] begin
    x = TimeSeries(
        randn(MersenneTwister(5), Float32, 8);
        channel = :H1,
        sampling_interval = 0.125,
    )
    p = plan_rfft(x)
    @test p.scale isa Float32
    h = p * x
    @test eltype(h) == ComplexF32
    @test eltype(inv(p) * h) == Float32
    @test parent(h) ≈ parent(rfft(x)) rtol = 1.0e-5
end

@testitem "FFT period and duration" setup = [Common] begin
    for n in (7, 8, 33), nc in (1, 2)
        names = Tuple(Symbol(:c, i) for i in 1:nc)
        x = TimeSeries(
            randn(MersenneTwister(n), n, nc);
            sampling_interval = 0.125,
            channels = names,
        )
        @test GWSeries.fft_period(x) == n * 0.125
        @test duration(x) == (n - 1) * 0.125
        @test GWSeries.fft_period(x) - duration(x) == 0.125
        @test frequency_spacing(rfft(x)) == inv(GWSeries.fft_period(x))
    end
    u = TimeSeries(randn(MersenneTwister(1), 9); channel = :H1, sampling_interval = 0.5)
    @test GWSeries.fft_period(u) == 4.5 && duration(u) == 4.0
    single = TimeSeries([1.0]; channel = :H1, sampling_interval = 0.5)
    @test duration(single) == 0 && GWSeries.fft_period(single) == 0.5
end

@testitem "Time shifts and reference changes under AD" tags = [:ad] setup = [Common] begin
    using ForwardDiff
    base = TimeSeries(
        ones(4, 2);
        start_time = 0.5,
        reference_time = 100.0,
        sampling_interval = 0.25,
        channels = (:H1, :L1),
    )
    # d epoch / d Δt = 1 through timeshift; the grid, samples and start are untouched.
    @test ForwardDiff.derivative(Δ -> epoch(timeshift(base, Δ)), 3.0) == 1.0
    @test ForwardDiff.derivative(Δ -> reference_time(timeshift(base, Δ)), 3.0) == 1.0
    @test ForwardDiff.derivative(Δ -> start_time(timeshift(base, Δ)), 3.0) == 0.0
    # A dual reference time passes through the series constructor.
    moved(t) = TimeSeries(
        ones(4, 2);
        start_time = 0.5,
        reference_time = t,
        sampling_interval = 0.25,
        channels = (:H1, :L1),
    )
    @test ForwardDiff.derivative(t -> epoch(moved(t)), 100.0) == 1.0
    # A dual reference keeps the relative start when the series is realigned to a fixed reference.
    @test ForwardDiff.derivative(t -> start_time(reference_time(moved(t), 100.0)), 100.0) ≈
        1.0
    # Spectra carry the shifted reference as well.
    @test ForwardDiff.derivative(Δ -> epoch(timeshift(rfft(base), Δ)), 3.0) == 1.0
end
