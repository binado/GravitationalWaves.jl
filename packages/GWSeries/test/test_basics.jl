using TestItems

@testitem "ArrayInterface storage traits" setup = [Common] begin
    x = TimeSeries(ones(8); start_time = 0, sampling_frequency = 8, channels = (:H1,))
    @test ArrayInterface.parent_type(typeof(x)) === typeof(parent(x))
    @test ArrayInterface.can_setindex(x)
    @test ArrayInterface.fast_scalar_indexing(x)
    @test ArrayInterface.defines_strides(typeof(x)) ==
        ArrayInterface.defines_strides(typeof(parent(x)))
end

@testitem "Static-array interoperability" setup = [Common] begin
    s = TimeSeries(ones(2, 2); start_time = 0, sampling_interval = 1, channels = (:H1, :L1))
    a = @SMatrix [1.0 0.0; 0.0 1.0]
    # DimensionalData's StaticArrays extension decides these: `+` and `-` return unlabelled
    # static arrays, and broadcasting a static matrix with any DimArray is unsupported upstream.
    for result in (a + s, s + a, a - s, s - a)
        @test result isa StaticArray
    end
    @test a + s == a + parent(s)
    @test_broken (a .+ s) isa TimeSeries
    out = copy(s)
    out .= 2 .* a
    @test parent(out) == 2 .* a
end

@testitem "SpectralGrid wraps a frequency range" setup = [Common] begin
    f = 0.0:0.25:4.0
    g = SpectralGrid(f)
    @test parent(g) === f
    @test start_time(g) == 0.0 && reference_time(g) == 0.0
    @test time_samples(g) === nothing
    @test g == SpectralGrid(0.25, length(f), 0.0, nothing)
    # A band above DC keeps its origin and records its metadata.
    band = 1.0:0.25:3.0
    h = SpectralGrid(band; start = -2.0, reference = 1.0e9, time_samples = 32)
    @test parent(h) === band
    @test start_time(h) == -2.0 && reference_time(h) == 1.0e9 && epoch(h) == 1.0e9 - 2.0
    @test time_samples(h) == 32
    @test h ==
        SpectralGrid(
            0.25,
            length(band),
            -2.0,
            32;
            minimum_frequency = 1.0,
            reference = 1.0e9,
        )
    # Other range types are wrapped as given.
    r = range(0.0, 8.0; length = 33)
    @test parent(SpectralGrid(r)) === r
    @test parent(SpectralGrid(0:4)) === 0:4
end

@testitem "SpectralGrid is idempotent on grids" setup = [Common] begin
    band = 1.0:0.25:3.0
    g = SpectralGrid(band; start = -2.0, reference = 1.0e9, time_samples = 32)
    h = SpectralGrid(g)
    @test h isa SpectralGrid && !(parent(h) isa SpectralGrid)
    @test parent(h) === band
    @test h == g && isequal(h, g)
    # Each keyword replaces only its own record.
    s = SpectralGrid(g; start = 1.5)
    @test start_time(s) == 1.5 &&
        reference_time(s) == 1.0e9 &&
        time_samples(s) == 32 &&
        parent(s) === band
    r = SpectralGrid(g; reference = 0.0)
    @test start_time(r) == -2.0 &&
        reference_time(r) == 0.0 &&
        time_samples(r) == 32 &&
        parent(r) === band
    n = SpectralGrid(g; time_samples = 64)
    @test start_time(n) == -2.0 &&
        reference_time(n) == 1.0e9 &&
        time_samples(n) == 64 &&
        parent(n) === band
    u = SpectralGrid(g; time_samples = nothing)
    @test time_samples(u) === nothing && start_time(u) == -2.0 && parent(u) === band
end
