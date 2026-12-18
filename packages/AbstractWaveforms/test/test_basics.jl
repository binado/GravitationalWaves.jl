using TestItems

@testitem "kernels receive plain ranges from grids and series" setup = [Common] begin
    probe = GridProbe(Ref{Any}(nothing))
    fd = FrequencySeries(zeros(9, 1); start_time = 1126259460.0, frequency_spacing = 0.5, channels = (:H1,))
    evaluated_fd = hphc(fd, (;), probe)
    @test probe.seen[] isa StepRangeLen
    @test probe.seen[] == frequencies(fd)
    @test epoch(evaluated_fd) == 0.0
    @test start_time(evaluated_fd) == 0.0 && reference_time(evaluated_fd) == 0.0
    @test frequencies(evaluated_fd) == frequencies(fd)
    @test channels(evaluated_fd) == (:plus, :cross)
    band = hphc(fd[3:6, :], (;), probe)
    @test frequencies(band) == 1.0:0.5:2.5
    @test minimum_frequency(band) == 1.0
    @test maximum_frequency(band) == 2.5
    td = TimeSeries(zeros(8, 1); start_time = 1126259460.125, sampling_interval = 0.25, channels = (:H1,))
    evaluated_td = hphc(td, (;), probe)
    @test probe.seen[] isa StepRangeLen
    @test probe.seen[] == times(td)
    @test epoch(evaluated_td) == epoch(td)
    @test channels(evaluated_td) == (:plus, :cross)
    @test start_time(evaluated_td) == start_time(td)
    @test reference_time(evaluated_td) == reference_time(td)
    @test times(evaluated_td) == times(td)
    sgrid = SpectralGrid(0.5, 9, 1126259460.0, nothing)
    @test size(hphc(sgrid, (;), probe)) == (9, 2)
    @test probe.seen[] isa StepRangeLen
    @test probe.seen[] == parent(sgrid)
    tgrid = TimeGrid(1126259460.125, 0.25, 8)
    @test size(hphc(tgrid, (;), probe)) == (8, 2)
    @test probe.seen[] isa StepRangeLen
    @test probe.seen[] == parent(tgrid)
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
    @test spin_support(g) === :aligned
    @test supports_mode_array(g) === false
    @test supports_frequency_domain(g) === false
    @test supports_time_domain(g) === false
    @test supports_tides(g) === false
    @test supports_amplitude_phase(g) === false
    @test is_differentiable(g) === false
    @test_throws "does not natively support the frequency domain" hphc(spectral_grid(0:0.5:10), (;), g)
    @test_throws "does not natively support the time domain" hphc(TimeGrid(0:0.5:10), (;), g)
    @test_throws ArgumentError hphc((;), g; dt = 0.5)
end

@testitem "check_frequency_grid" setup = [Common] begin
    @test check_frequency_grid(0:0.5:10) == 0:0.5:10
    @test_throws ArgumentError check_frequency_grid(1:0.5:10)
    @test_throws ArgumentError check_frequency_grid(0:-0.5:-10)
    @test_throws ArgumentError check_frequency_grid(range(0, 0; length = 1))
end

@testitem "frequency_bounds" setup = [Common] begin
    f = 0:0.5:100
    @test frequency_bounds(Dummy(nothing), f) == (20.0, 100.0)
    @test frequency_bounds(Dummy(60.0), f) == (20.0, 60.0)
end

@testitem "show" setup = [Common] begin
    @test sprint(show, Dummy(60.0)) ==
        "Dummy(\"Dummy\"; reference_frequency=50.0, minimum_frequency=20.0, maximum_frequency=60.0)"
end

@testitem "quadrupole generator contract" setup = [Common] begin
    g = DummyQuadrupole()
    p = (; theta_jn = 0.4)
    f = 0:0.5:100
    test_generator_contract(g; params = p, f)
    @test supports_frequency_domain(g) && supports_amplitude_phase(g)
    grid = spectral_grid(f)
    @test hphc(grid, p, g) == hphc_fd(f, p, g)
    @inferred hphc(grid, p, g)
    @test_throws MethodError hphc(grid, p, g; dt = 0.1)
end

@testitem "unbounded generator contract" setup = [Common] begin
    test_generator_contract(Dummy(nothing); params = (mass_1 = 30.0, mass_2 = 30.0), f = 0:0.5:100)
end

@testitem "bounded generator contract" setup = [Common] begin
    test_generator_contract(Dummy(60.0); params = (mass_1 = 30.0, mass_2 = 30.0), f = 0:0.5:100)
end

@testitem "untyped coordinates and native domains" setup = [Common] begin
    p = (; mass_1 = 30.0, mass_2 = 30.0)
    for coords in (0:0.5:10, collect(0:0.5:10))
        @test_throws ArgumentError hphc(coords, p, Dummy(nothing))
        @test_throws "SpectralGrid(f)" hphc(coords, p, Dummy(nothing))
        @test_throws "TimeGrid(t)" hphc(coords, p, Dummy(nothing))
    end
    @test_throws "does not natively support the time domain" hphc(TimeGrid(0:0.5:10), p, Dummy(nothing))
    @test_throws ArgumentError hphc(TimeSeries(zeros(4, 1); sampling_interval = 0.5, channels = (:H1,)), p, Dummy(nothing))
    @test_throws ArgumentError hphc(p, Dummy(nothing); dt = 0.5)
    @test_throws "does not natively support the frequency domain" hphc(spectral_grid(0:0.5:10), (; a = 1.0), TimeOnly())
    @test_throws ArgumentError hphc(FrequencySeries(zeros(4, 1); frequency_spacing = 0.5, channels = (:H1,)), (; a = 1.0), TimeOnly())
end

@testitem "keyword forwarding" setup = [Common] begin
    g = Counting()
    p = (; a = 1.5)
    tgrid = TimeGrid(-1.0, 0.25, 9)
    @test hphc(tgrid, p, g; scale = 2.0) == 2 .* hphc(tgrid, p, g)
    series = TimeSeries(zeros(9, 1); start_time = -1.0, reference_time = 1.0e9, sampling_interval = 0.25, channels = (:H1,))
    @test parent(hphc(series, p, g; scale = 2.0)) == 2 .* hphc(tgrid, p, g)
    span = hphc(p, g; dt = 0.25, scale = 2.0)
    @test span isa TimeSeries
    @test parent(span) == 2 .* parent(hphc(p, g; dt = 0.25))
    @test_throws MethodError hphc(spectral_grid(0:0.5:2), p, g; scale = 2.0)
    @test_throws MethodError hphc(FrequencySeries(zeros(5, 1); frequency_spacing = 0.5, channels = (:H1,)), p, g; scale = 2.0)
end

@testitem "series metadata" setup = [Common] begin
    g = Counting()
    p = (; a = 1.5)
    fd = FrequencySeries(zeros(5); start_time = 3.0, reference_time = 1.0e9, frequency_spacing = 0.5, minimum_frequency = 1.0, time_samples = 16, channel = :H1)
    h = hphc(fd, p, g)
    @test channels(h) == (:plus, :cross)
    @test frequencies(h) == frequencies(fd)
    @test time_samples(h) == 16
    @test start_time(h) == 0.0 && reference_time(h) == 0.0 && epoch(h) == 0.0
    @test parent(h) == hphc_fd(frequencies(fd), p, g)
    td = TimeSeries(zeros(4); start_time = -0.5, reference_time = 1.0e9, sampling_interval = 0.25, channel = :H1)
    h = hphc(td, p, g)
    @test channels(h) == (:plus, :cross)
    @test times(h) == times(td)
    @test start_time(h) == -0.5 && reference_time(h) == 1.0e9
    @test parent(h) == hphc_td(times(td), p, g)
end
