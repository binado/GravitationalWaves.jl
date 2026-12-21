using TestItems

@testsnippet Setup_series begin
    using StaticArrays

    include("prototypes.jl")
end

@testitem "Domain projection preconditions" setup = [Common, Setup_series] begin
    f = 0:0.25:8
    pol = (; plus = complex.(sin.(f)), cross = complex.(cos.(f)))
    sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
    fd = frequency_prototype(;
        frequencies = f,
        start_time = 1126259460.0,
        channels = (:H1,),
    )
    @test check_data(fd, pol.plus) === nothing
    h = project_fd(
        pol,
        sky,
        detectors.H1;
        frequencies = frequencies(fd),
        start_time = epoch(fd),
    )
    @test h isa Vector{ComplexF64}
    renamed = frequency_prototype(;
        frequencies = f,
        start_time = epoch(fd),
        channels = (:L1,),
    )
    @test project_fd(
        pol,
        sky,
        detectors.H1;
        frequencies = frequencies(renamed),
        start_time = epoch(renamed),
    ) ==
        h
    series = FrequencySeries(
        hcat(pol.plus, pol.cross);
        frequencies = f,
        time_samples = 64,
        start_time = 0,
        channels = (:plus, :cross),
    )
    actual = project_fd(series, sky, detectors.H1; start_time = epoch(fd), channel = :H1)
    @test actual isa FrequencySeries
    @test channels(actual) == (:H1,)
    @test parent(actual)[:, 1] == h
    band = project_fd(
        series[5:20, :],
        sky,
        detectors.H1;
        start_time = epoch(fd),
        channel = :H1,
    )
    @test grid_metadata(band) == grid_metadata(actual[5:20, :])
    @test time_samples(band) == 64
    @test parent(band) ≈ parent(actual)[5:20, :]
    # A source transform with a negative start must retain its phase reference.
    shifted = FrequencySeries(
        parent(series) .* exp.(2π * im .* f .* -0.125);
        grid_metadata(series)...,
        start_time = -0.125,
    )
    out = similar(h)
    @test project_fd!(out, shifted, sky, detectors.H1; start_time = epoch(fd)) === out
    @test out ≈ h
    @test parent(project_fd(shifted, sky, detectors.H1; start_time = epoch(fd))) ≈
        parent(actual)
end

@testitem "Destination start and reference time" setup = [Common, Setup_series] begin
    f = 0:0.25:8
    pol = (; plus = complex.(sin.(f)), cross = complex.(cos.(f)))
    sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
    r, s = 1126259460.0, 0.5
    series = FrequencySeries(
        hcat(pol.plus, pol.cross);
        frequencies = f,
        time_samples = 64,
        channels = (:plus, :cross),
    )
    split = project_fd(
        series,
        sky,
        detectors.H1;
        start_time = s,
        reference_time = r,
        channel = :H1,
    )
    absolute = project_fd(series, sky, detectors.H1; start_time = r + s, channel = :H1)
    @test parent(split) ≈ parent(absolute) atol = 1.0e-9
    @test reference_time(split) == r && start_time(split) == s && epoch(split) == r + s
    @test project_fd(
        pol,
        sky,
        detectors.H1;
        frequencies = f,
        start_time = s,
        reference_time = r,
    ) ≈
        project_fd(
            pol,
            sky,
            detectors.H1;
            frequencies = f,
            start_time = r + s,
        ) atol = 1.0e-9
    @test_throws UndefKeywordError project_fd(
        pol,
        sky,
        detectors.H1;
        frequencies = f,
        epoch = r,
    )
end
