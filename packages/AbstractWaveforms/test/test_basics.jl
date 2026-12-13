using TestItems

@testitem "kernels receive plain ranges from series prototypes" setup = [Common] begin
    probe = GridProbe(Ref{Any}(nothing))
    fd = FrequencySeries(zeros(9, 1); start_time = 1126259460.0, frequency_spacing = 0.5, channels = (:H1,))
    evaluated_fd = probe(fd, (;))
    @test probe.seen[] isa StepRangeLen
    @test probe.seen[] == frequencies(fd)
    @test epoch(evaluated_fd) == 0.0
    @test channels(evaluated_fd) == (:plus, :cross)
    band = probe(fd[3:6, :], (;))
    @test frequencies(band) == 1.0:0.5:2.5
    @test minimum_frequency(band) == 1.0
    @test maximum_frequency(band) == 2.5
    td = TimeSeries(zeros(8, 1); start_time = 1126259460.125, sampling_interval = 0.25, channels = (:H1,))
    evaluated_td = probe(td, (;))
    @test probe.seen[] isa StepRangeLen
    @test probe.seen[] == times(td)
    @test epoch(evaluated_td) == epoch(td)
    @test channels(evaluated_td) == (:plus, :cross)
    sgrid = SpectralGrid(0.5, 9, 1126259460.0, nothing)
    probe(sgrid, (;))
    @test probe.seen[] isa StepRangeLen
    @test probe.seen[] == parent(sgrid)
    tgrid = TimeGrid(1126259460.125, 0.25, 8)
    probe(tgrid, (;))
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
    @test_throws ArgumentError g(0:0.5:10, (;))
    @test_throws "neither frequency-domain nor time-domain" g(0:0.5:10, (;))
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
    @test g(f, p) == hphc_fd(f, p, g)
    @inferred g(f, p)
    @test_throws ArgumentError g(f, p; dt = 0.1)
end

@testitem "unbounded generator contract" setup = [Common] begin
    test_generator_contract(Dummy(nothing); params = (mass_1 = 30.0, mass_2 = 30.0), f = 0:0.5:100)
end

@testitem "bounded generator contract" setup = [Common] begin
    test_generator_contract(Dummy(60.0); params = (mass_1 = 30.0, mass_2 = 30.0), f = 0:0.5:100)
end
