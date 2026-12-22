using TestItems

@testitem "waveform domain determines how plain coordinates are used" setup = [Common] begin
    x = 0:0.5:4
    fd = GridProbe(FrequencyDomain)
    td = GridProbe(TimeDomain)
    for coords in (x, collect(x), 0.0f0:0.5f0:4.0f0, collect(0.0f0:0.5f0:4.0f0))
        spectrum = hphc(coords, (;), fd)
        @test spectrum isa FrequencySeries
        @test fd.seen[] isa AbstractRange{eltype(coords)}
        @test frequencies(spectrum) == fd.seen[] == x
        @test channels(spectrum) == (:plus, :cross)
        @test size(spectrum) == (length(x), 2)
        strain = hphc(coords, (;), td)
        @test strain isa TimeSeries
        @test td.seen[] isa AbstractRange{eltype(coords)}
        @test times(strain) == td.seen[] == x
        @test channels(strain) == (:plus, :cross)
        @test size(strain) == (length(x), 2)
    end
    @test fd.seen[] == x
    @test domain(fd) == FrequencyDomain
    @test domain(td) == TimeDomain
    @test_throws "uniformly spaced" hphc([0.0, 0.3, 1.0], (;), td)
    @test_throws "uniformly spaced" hphc([1.0e9, 1.0e9 + 0.3, 1.0e9 + 1], (;), td)
    @test_throws ArgumentError hphc(-1:0.5:4, (;), fd)
    @test_throws ArgumentError hphc(4:-0.5:0, (;), td)
    @test_throws ArgumentError hphc((;), fd; dt = 0.5)
end

@testitem "typed grids state their domain and keep their metadata" setup = [Common] begin
    x = 0:0.5:4
    fd = GridProbe(FrequencyDomain)
    td = GridProbe(TimeDomain)

    spectrum = hphc(SpectralGrid(x; time_samples = 32), (;), fd)
    @test time_samples(spectrum) == 32
    @test fd.seen[] == x
    @test time_samples(hphc(
        SpectralGrid(x; time_samples = 32),
        (;),
        fd;
        time_samples = 64,
    )) ==
        64

    strain = hphc(TimeGrid(x; reference = 1.0e9), (;), td)
    @test reference_time(strain) == 1.0e9
    @test times(strain) == x

    out = zeros(ComplexF64, length(x), 2)
    for (grid, g) in ((TimeGrid(x), fd), (SpectralGrid(x), td))
        g.seen[] = nothing
        @test_throws ArgumentError hphc(grid, (;), g)
        @test_throws ArgumentError hphc!(out, grid, (;), g)
        @test g.seen[] === nothing
    end
    for grid in (SpectralGrid(x; start = 1.0), SpectralGrid(x; reference = 1.0))
        @test_throws "referenced to merger" hphc(grid, (;), fd)
        @test_throws "referenced to merger" hphc!(out, grid, (;), fd)
    end
end

@testitem "uniformity tolerance follows the input precision" setup = [Common] begin
    td = GridProbe(TimeDomain)
    for t in (collect(1.0e9 .+ (0:4095) ./ 4096), collect(0.0f0:0.1f0:100.0f0))
        @test size(hphc(t, (;), td), 1) == length(t)
    end
end

@testitem "hphc! rejects the coordinates hphc rejects" setup = [Common] begin
    out = zeros(ComplexF64, 9, 2)
    fd = GridProbe(FrequencyDomain)
    td = GridProbe(TimeDomain)
    for (x, g) in ((4:-0.5:0, fd), (-4.0:1.0:4.0, fd), (fill(2.0, 9), fd), (4:-0.5:0, td))
        @test_throws ArgumentError hphc(x, (;), g)
        @test_throws ArgumentError hphc!(out, x, (;), g)
    end
    @test fd.seen[] === nothing && td.seen[] === nothing
    @test hphc!(out, 0:0.5:4, (;), fd; time_samples = 32) === out
end

@testitem "coordinates keep their number type" setup = [Common] begin
    using ForwardDiff
    out = zeros(Float32, 9, 2)
    for t in (0.0f0:0.5f0:4.0f0, collect(0.0f0:0.5f0:4.0f0), TimeGrid(0.0f0:0.5f0:4.0f0))
        g = GridProbe(TimeDomain)
        @test eltype(times(hphc(t, (;), g))) === Float32
        @test eltype(g.seen[]) === Float32
        g.seen[] = nothing
        hphc!(out, t, (;), g)
        @test eltype(g.seen[]) === Float32
    end

    out_fd = zeros(ComplexF64, 9, 2)
    for f in (
            0.0f0:0.5f0:4.0f0,
            collect(0.0f0:0.5f0:4.0f0),
            SpectralGrid(0.0f0:0.5f0:4.0f0),
        )
        fd = GridProbe(FrequencyDomain)
        @test eltype(frequencies(hphc(f, (;), fd))) === Float32
        @test eltype(fd.seen[]) === Float32
        fd.seen[] = nothing
        hphc!(out_fd, f, (;), fd)
        @test eltype(fd.seen[]) === Float32
    end
    let fd = GridProbe(FrequencyDomain)
        @test eltype(frequencies(hphc(0:1:4, (;), fd))) === Int
        @test eltype(fd.seen[]) === Int
    end

    # Differentiating with respect to the time or frequency origin.
    td = Counting(TimeDomain)
    fd = Counting(FrequencyDomain)
    P = (; a = 2.0)
    shifted_range(t0) = parent(hphc(range(t0; step = 0.5, length = 5), P, td))[:, 1]
    shifted_vector(t0) = parent(hphc(
        collect(range(t0; step = 0.5, length = 5)),
        P,
        td,
    ))[:, 1]
    shifted_fd_range(f0) = real.(parent(hphc(
        range(f0; step = 0.5, length = 5),
        P,
        fd,
    ))[:, 1])
    shifted_fd_vector(f0) = real.(parent(hphc(
        collect(range(f0; step = 0.5, length = 5)),
        P,
        fd,
    ))[:, 1])
    for fn in (shifted_range, shifted_vector, shifted_fd_range, shifted_fd_vector)
        @test ForwardDiff.derivative(fn, 0.25) ≈ fill(2.0, 5)
    end
end

@testitem "Aqua" setup = [Common, Setup_modes] begin
    Aqua.test_all(AbstractWaveforms)
end

@testitem "JET" setup = [Common, Setup_modes] begin
    if JET.JET_AVAILABLE
        JET.test_package(AbstractWaveforms; target_modules = (AbstractWaveforms,))
    end
end

@testitem "capability fallbacks" setup = [Common] begin
    g = FallbackGenerator()
    @test_throws MethodError spin_support(g)
    @test supports_tides(g) === false
    @test is_differentiable(g) === false
    @test_throws MethodError hphc(0:0.5:10, (;), g)
end

@testitem "matrix form derives the generator's domain" setup = [Common] begin
    fd, td = GridProbe(FrequencyDomain), GridProbe(TimeDomain)
    x = 0:0.5:4
    @test AbstractWaveforms.polarizations(x, (;), fd) isa Matrix{ComplexF64}
    @test AbstractWaveforms.polarizations(x, (;), td) isa Matrix{Float64}
    @test domain(fd) === FrequencyDomain
    @test domain(td) === TimeDomain
    # Without a model span, `dt` alone is not enough.
    @test_throws MethodError hphc((;), td; dt = 0.1)
    @test_throws "explicit frequencies" hphc((;), fd; dt = 0.1)
end

@testitem "check_frequency_grid" setup = [Common] begin
    @test check_frequency_grid(0:0.5:10) == 0:0.5:10
    @test check_frequency_grid(0.0f0:0.5f0:10.0f0) == 0.0f0:0.5f0:10.0f0
    @test check_frequency_grid(0:1:10) == 0:1:10
    @test_throws ArgumentError check_frequency_grid(1:0.5:10)
    @test_throws ArgumentError check_frequency_grid(0:-0.5:-10)
    @test_throws ArgumentError check_frequency_grid(range(0, 0; length = 1))
end

@testitem "frequency_bounds" setup = [Common] begin
    f = 0:0.5:100
    @test frequency_bounds(Dummy(nothing), f) == (20.0, 100.0)
    @test frequency_bounds(Dummy(60.0), f) == (20.0, 60.0)
    @test frequency_bounds(Dummy(nothing), 0.0f0:0.5f0:100.0f0) === (20.0, 100.0f0)
    @test frequency_bounds(Dummy(nothing), 0:1:100) === (20.0, 100.0)
end

@testitem "show" setup = [Common] begin
    @test sprint(show, Dummy(60.0)) ==
        "Dummy(\"Dummy\"; reference_frequency=50.0, minimum_frequency=20.0, maximum_frequency=60.0)"
end

@testitem "quadrupole generator contract" setup = [Common] begin
    g = DummyQuadrupole()
    p = (; theta_jn = 0.4)
    f = 0:0.5:100
    test_generator_contract(
        g;
        params = p,
        source = Source(p),
        other = DummyQuadrupole(40.0),
        f,
    )
    @test domain(g) == FrequencyDomain
    @test parent(hphc(f, p, g)) == AbstractWaveforms.polarizations(f, p, g)
    @inferred hphc(f, p, g)
    @test_throws MethodError hphc(f, p, g; dt = 0.1)
end

@testitem "unbounded generator contract" setup = [Common] begin
    test_generator_contract(
        Dummy(nothing);
        params = (mass_1 = 30.0, mass_2 = 30.0),
        source = Source((mass_1 = 30.0, mass_2 = 30.0)),
        other = Dummy(60.0),
        f = 0:0.5:100,
    )
    @test_throws "unknown parameter" waveform_parameters(Dummy(nothing), (; unknown = 1))
end

@testitem "bounded generator contract" setup = [Common] begin
    test_generator_contract(
        Dummy(60.0);
        params = (mass_1 = 30.0, mass_2 = 30.0),
        source = Source((mass_1 = 30.0, mass_2 = 30.0)),
        other = Dummy(nothing),
        f = 0:0.5:100,
    )
end

@testitem "keyword forwarding" setup = [Common] begin
    g = Counting(TimeDomain)
    p = (; a = 1.5)
    t = -1.0:0.25:1.0
    @test parent(hphc(t, p, g; scale = 2.0)) == 2 .* parent(hphc(t, p, g))
    span = hphc(p, g; dt = 0.25, scale = 2.0)
    @test span isa TimeSeries
    @test parent(span) == 2 .* parent(hphc(p, g; dt = 0.25))
    @test_throws MethodError hphc(0:0.5:2, p, Counting(FrequencyDomain); scale = 2.0)
end

@testitem "series metadata" setup = [Common] begin
    fd = Counting(FrequencyDomain)
    p = (; a = 1.5)
    f = 1.0:0.5:3.0
    h = hphc(f, p, fd; time_samples = 16)
    @test channels(h) == (:plus, :cross)
    @test frequencies(h) == f
    @test time_samples(h) == 16
    @test time_samples(hphc(f, p, fd)) === nothing
    @test minimum_frequency(h) == 1.0
    @test maximum_frequency(h) == 3.0
    @test start_time(h) == 0.0 && reference_time(h) == 0.0 && epoch(h) == 0.0
    @test parent(h) == AbstractWaveforms.polarizations(f, p, fd)

    td = Counting(TimeDomain)
    t = -0.5:0.25:0.25
    h = hphc(t, p, td)
    @test channels(h) == (:plus, :cross)
    @test times(h) == t
    @test start_time(h) == -0.5 && reference_time(h) == 0.0
    @test parent(h) == AbstractWaveforms.polarizations(t, p, td)
end
