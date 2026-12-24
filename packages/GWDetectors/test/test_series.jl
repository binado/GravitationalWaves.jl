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
    h = project(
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
    @test project(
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
        ntimes = 64,
        start_time = 0,
        channels = (:plus, :cross),
    )
    actual = project(series, sky, detectors.H1; start_time = epoch(fd), channel = :H1)
    @test actual isa FrequencySeries
    @test channels(actual) == (:H1,)
    @test parent(actual)[:, 1] == h
    band = project(
        series[5:20, :],
        sky,
        detectors.H1;
        start_time = epoch(fd),
        channel = :H1,
    )
    @test grid_metadata(band) == grid_metadata(actual[5:20, :])
    @test ntimes(band) == 64
    @test parent(band) ≈ parent(actual)[5:20, :]
    # A source transform with a negative start must retain its phase reference.
    shifted = FrequencySeries(
        parent(series) .* exp.(2π * im .* f .* -0.125);
        grid_metadata(series)...,
        start_time = -0.125,
    )
    out = similar(h)
    @test project!(out, shifted, sky, detectors.H1; start_time = epoch(fd)) === out
    @test out ≈ h
    @test parent(project(shifted, sky, detectors.H1; start_time = epoch(fd))) ≈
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
        ntimes = 64,
        channels = (:plus, :cross),
    )
    split = project(
        series,
        sky,
        detectors.H1;
        start_time = s,
        reference_time = r,
        channel = :H1,
    )
    absolute = project(series, sky, detectors.H1; start_time = r + s, channel = :H1)
    @test parent(split) ≈ parent(absolute) atol = 1.0e-9
    @test reference_time(split) == r && start_time(split) == s && epoch(split) == r + s
    @test project(
        pol,
        sky,
        detectors.H1;
        frequencies = f,
        start_time = s,
        reference_time = r,
    ) ≈
        project(pol, sky, detectors.H1; frequencies = f, start_time = r + s) atol = 1.0e-9
    @test_throws UndefKeywordError project(
        pol,
        sky,
        detectors.H1;
        frequencies = f,
        epoch = r,
    )
end

@testitem "Network projection (Tuple and NamedTuple)" setup = [Common, Setup_series] begin
    f = 0:0.25:8
    pol = (; plus = complex.(sin.(f)), cross = complex.(cos.(f)))
    pol_mat = hcat(pol.plus, pol.cross)
    sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
    t0 = 1126259460.0
    h1 = project(pol, sky, detectors.H1; frequencies = f, start_time = t0)
    l1 = project(pol, sky, detectors.L1; frequencies = f, start_time = t0)
    expected = hcat(h1, l1)

    tup = (detectors.H1, detectors.L1)
    nt = (; detectors.H1, detectors.L1)
    @test project(pol, sky, tup; frequencies = f, start_time = t0) == expected
    @test project(pol_mat, sky, tup; frequencies = f, start_time = t0) == expected
    @test project(pol, sky, nt; frequencies = f, start_time = t0) == expected
    @test project(pol_mat, sky, nt; frequencies = f, start_time = t0) == expected
    @test project(pol_mat, sky, (detectors.H1,); frequencies = f, start_time = t0) ==
        reshape(h1, :, 1)
    @test project(pol_mat, sky, (; detectors.H1); frequencies = f, start_time = t0) ==
        reshape(h1, :, 1)
    @test_throws ArgumentError project(pol_mat, sky, (); frequencies = f, start_time = t0)
    @test_throws ArgumentError project(pol_mat, sky, (;); frequencies = f, start_time = t0)

    out = similar(expected)
    @test project!(out, pol, sky, tup; frequencies = f, start_time = t0) === out
    @test out == expected
    fill!(out, 0)
    @test project!(out, pol_mat, sky, nt; frequencies = f, start_time = t0) === out
    @test out == expected
    @test_throws DimensionMismatch project!(
        zeros(ComplexF64, length(f), 1),
        pol_mat,
        sky,
        nt;
        frequencies = f,
        start_time = t0,
    )

    series = FrequencySeries(
        pol_mat;
        frequencies = f,
        ntimes = 64,
        start_time = 0.0,
        channels = (:plus, :cross),
    )
    projected_nt = project(series, sky, nt; start_time = t0)
    @test projected_nt isa FrequencySeries
    @test channels(projected_nt) == (:H1, :L1)
    @test parent(projected_nt) == expected
    @test ntimes(projected_nt) == 64
    @test start_time(projected_nt) == t0

    projected_single = project(series, sky, (; detectors.H1); start_time = t0)
    @test projected_single isa FrequencySeries
    @test channels(projected_single) == (:H1,)
    @test size(projected_single) == (length(f), 1)
    @test parent(projected_single) == reshape(h1, :, 1)

    projected_tup = project(series, sky, tup; start_time = t0, channels = (:H1, :L1))
    @test projected_tup == projected_nt
    @test_throws DimensionMismatch project(
        series,
        sky,
        tup;
        start_time = t0,
        channels = (:H1,),
    )

    fill!(out, 0)
    @test project!(out, series, sky, nt; start_time = t0) === out
    @test out == expected
end
