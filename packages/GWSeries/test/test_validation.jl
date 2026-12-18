using TestItems

@testitem "Grid constructors reject invalid coordinates" setup = [Common] begin
    @test_throws ArgumentError TimeGrid(0.0, -1.0, 4)
    @test_throws ArgumentError TimeGrid(0.0, 0.0, 4)
    @test_throws ArgumentError TimeGrid(NaN, 1.0, 4)
    @test_throws ArgumentError TimeGrid(0.0, Inf, 4)
    @test_throws ArgumentError TimeGrid(0.0:-1.0:-3.0)
    @test_throws ArgumentError TimeGrid(0.0, 1.0, 4; reference = NaN)
    # The positional series constructor no longer trusts a grid it did not validate.
    @test_throws ArgumentError TimeSeries(zeros(4), TimeGrid(0.0:-1.0:-3.0), :H1)
    g = TimeGrid(0.0, 0.5, 4; reference = 10.0)
    @test g[2:3] isa TimeGrid && reference_time(g[2:3]) == 10.0
    # Slices that are not valid grids stay plain ranges.
    @test !(g[3:-1:1] isa TimeGrid)
end

@testitem "Grids with different labels are not equal" setup = [Common] begin
    a = TimeGrid(0.0, 0.5, 4; reference = 1.0)
    b = TimeGrid(0.0, 0.5, 4; reference = 2.0)
    @test a == TimeGrid(0.0, 0.5, 4; reference = 1.0)
    @test a != b && !isequal(a, b)
    # Against a plain range only the values are compared, and hashing stays consistent.
    @test a == parent(a) && hash(a) == hash(parent(a))
    f = SpectralGrid(0.25, 5, 0.0, 8)
    @test f == SpectralGrid(0.25, 5, 0.0, 8)
    @test f != SpectralGrid(0.25, 5, 1.0, 8)
    @test f != SpectralGrid(0.25, 5, 0.0, 8; reference = 3.0)
    @test f != SpectralGrid(0.25, 5, 0.0, nothing)
    @test f == parent(f)
end

@testitem "Grid positional constructors reject mismatched storage" setup = [Common] begin
    g = TimeGrid(0.0, 0.5, 4)
    names = GWSeries.ChannelNames((:a, :b))
    # A vector cannot hold two channels, and a 3-D array no channel layout: no recursion.
    @test_throws DimensionMismatch TimeSeries(zeros(4), g, names)
    @test_throws DimensionMismatch TimeSeries(zeros(4, 1, 1), g, names)
    @test_throws DimensionMismatch TimeSeries(
        zeros(4),
        g,
        GWSeries.ChannelNames((:a, :b, :c)),
    )
    f = SpectralGrid(0.25, 3, 0.0, 4)
    @test_throws DimensionMismatch FrequencySeries(zeros(ComplexF64, 3), f, names)
    @test_throws ArgumentError TimeSeries(["a", "b", "c", "d"], g, (:a,))
    # A tuple of names gives a matrix series for a grid, as it does for a range.
    for names in ((:H1,), [:H1])
        @test TimeSeries(zeros(4), g, names) isa TimeSeries{Float64, 2}
        @test TimeSeries(zeros(4), 0.0:0.5:1.5, names) isa TimeSeries{Float64, 2}
        @test FrequencySeries(zeros(ComplexF64, 3), f, names) isa
            FrequencySeries{ComplexF64, 2}
    end
    @test TimeSeries(zeros(4), g, :H1) isa TimeSeries{Float64, 1}
    @test TimeSeries(zeros(4), 0.0:0.5:1.5, :H1) isa TimeSeries{Float64, 1}
    # The reference of a grid survives the plain-names path.
    withref = TimeGrid(0.0, 0.5, 4; reference = 7.0)
    @test reference_time(TimeSeries(zeros(4, 2), withref, (:a, :b))) == 7.0
end

@testitem "Ranges with fewer than two samples have no spacing" setup = [Common] begin
    @test_throws ArgumentError TimeSeries([1.0], 5.0:5.0, :H1)
    @test_throws ArgumentError TimeSeries(ones(1, 2), 5.0:5.0, (:H1, :L1))
    @test_throws ArgumentError FrequencySeries([1.0 + 0im], 5.0:5.0, :H1)
    # The keyword form states the spacing explicitly.
    x = TimeSeries([1.0]; channel = :H1, start_time = 5.0, sampling_interval = 0.5)
    @test sampling_interval(x) == 0.5 && nsamples(x) == 1
end

@testitem "The removed epoch keyword names its replacement" setup = [Common] begin
    @test_throws "start_time" TimeSeries(
        zeros(4);
        epoch = 1.0,
        sampling_interval = 0.5,
        channel = :H1,
    )
    @test_throws ArgumentError TimeSeries(
        zeros(4, 2);
        epoch = 1.0,
        sampling_interval = 0.5,
        channels = (:H1, :L1),
    )
    @test_throws "start_time" FrequencySeries(
        zeros(ComplexF64, 3);
        epoch = 1.0,
        frequency_spacing = 0.25,
        channel = :H1,
    )
end

@testitem "Singleton broadcasting still checks the labels" setup = [Common] begin
    mk(n; ref = 0.0, dt = 0.5) = TimeSeries(
        ones(n, 1);
        reference_time = ref,
        sampling_interval = dt,
        channels = (:H1,),
    )
    @test mk(1) .+ mk(4) isa TimeSeries
    @test_throws "reference times differ" mk(1; ref = 3.0) .+ mk(4)
    @test_throws "spacings differ" mk(1; dt = 0.25) .+ mk(4)
    spectrum(n; start = 0.0, df = 0.25, ref = 0.0) = FrequencySeries(
        ones(ComplexF64, n, 1);
        frequency_spacing = df,
        start_time = start,
        reference_time = ref,
        channels = (:H1,),
    )
    @test spectrum(1) .+ spectrum(5) isa FrequencySeries
    @test_throws "reference times differ" spectrum(1; ref = 3.0) .+ spectrum(5)
    @test_throws "spacings differ" spectrum(1; df = 0.5) .+ spectrum(5)
    @test_throws "epochs differ" spectrum(1; start = 2.0) .+ spectrum(5)
end

@testitem "Spectra with and without a recorded length combine" setup = [Common] begin
    x = TimeSeries(
        randn(MersenneTwister(2), 16);
        channel = :H1,
        sampling_interval = 0.125,
        start_time = 4.0,
    )
    h = rfft(x)
    plain = FrequencySeries(
        ones(ComplexF64, length(h));
        frequencies = frequencies(h),
        start_time = 4.0,
        channel = :H1,
    )
    @test time_samples(h) == 16 && time_samples(plain) === nothing
    @test h .* plain isa FrequencySeries
    @test time_samples(h .* plain) == 16
    @test_throws "epochs differ" h .*
        FrequencySeries(
            ones(ComplexF64, length(h));
            frequencies = frequencies(h),
            start_time = 5.0,
            channel = :H1,
        )
end

@testitem "Plans reject series of the other dimensionality" setup = [Common] begin
    a = randn(MersenneTwister(3), 8, 2)
    matrix = TimeSeries(a; sampling_interval = 0.25, channels = (:H1, :L1))
    vector = TimeSeries(a[:, 1]; sampling_interval = 0.25, channel = :H1)
    @test_throws DimensionMismatch plan_rfft(matrix) * vector
    @test_throws DimensionMismatch plan_rfft(vector) * matrix
    @test_throws DimensionMismatch mul!(rfft(vector), plan_rfft(matrix), matrix)
end

@testitem "Reference alignment preserves the absolute start" setup = [Common] begin
    t_ref = 1126259460.0
    x = TimeSeries(
        randn(MersenneTwister(4), 64);
        channel = :H1,
        sampling_frequency = 64,
        reference_time = t_ref,
        start_time = 0.3,
    )
    y = reference_time(x, t_ref + 0.3)
    @test reference_time(y) == t_ref + 0.3
    # The absolute start moves by no more than the grid tolerance.
    @test abs(epoch(y) - epoch(x)) <= 4 * eps(t_ref)
    @test parent(y) == parent(x)
    # Non-dyadic references stay within the same bound.
    z = reference_time(x, 1126259460.123456)
    @test abs(epoch(z) - epoch(x)) <= 4 * eps(t_ref)
    @test_throws ArgumentError reference_time(x, NaN)
    @test_throws ArgumentError reference_time(x, Inf)
    @test_throws ArgumentError reference_time(x, 1.0e17)
end

@testitem "Empty crop intervals give empty series" setup = [Common] begin
    x = TimeSeries(ones(8, 2); sampling_interval = 0.25, channels = (:H1, :L1))
    @test nsamples(crop(x; start = 0.5, stop = 0.5)) == 0
    @test_throws ArgumentError crop(x; start = 1.0, stop = 0.5)
end

@testitem "SpectralGrid from a range validates its band and metadata" setup = [Common] begin
    # Invalid steps.
    @test_throws ArgumentError SpectralGrid(4.0:-0.25:0.0)
    @test_throws ArgumentError SpectralGrid(range(1.0, 1.0; length = 4))
    @test_throws ArgumentError SpectralGrid(range(0.0; step = Inf, length = 3))
    @test_throws ArgumentError SpectralGrid(range(0.0; step = NaN, length = 3))
    # Coordinates and metadata.
    @test_throws ArgumentError SpectralGrid(-1.0:0.25:1.0)
    @test_throws ArgumentError SpectralGrid(0.0:0.25:1.0; start = NaN)
    @test_throws ArgumentError SpectralGrid(0.0:0.25:1.0; reference = Inf)
    @test_throws ArgumentError SpectralGrid(0.0:0.25:1.0; time_samples = 1)
    # Band limits against the recorded length: 8 samples give bins 0:4.
    @test time_samples(SpectralGrid(0.0:0.25:1.0; time_samples = 8)) == 8
    @test time_samples(SpectralGrid(0.5:0.25:1.0; time_samples = 8)) == 8
    @test_throws DimensionMismatch SpectralGrid(0.0:0.25:1.25; time_samples = 8)
    @test_throws DimensionMismatch SpectralGrid(0.5:0.25:1.25; time_samples = 8)
    @test_throws ArgumentError SpectralGrid(0.1:0.25:1.1; time_samples = 8)
end

@testitem "SpectralGrid revalidates a grid with new records" setup = [Common] begin
    g = SpectralGrid(0.0:0.25:1.0; time_samples = 8)
    # Bins 0:4 need at least 8 samples.
    @test_throws DimensionMismatch SpectralGrid(g; time_samples = 6)
    @test_throws ArgumentError SpectralGrid(g; time_samples = 1)
    @test_throws ArgumentError SpectralGrid(g; start = NaN)
    @test_throws ArgumentError SpectralGrid(g; reference = Inf)
end
