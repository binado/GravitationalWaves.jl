using TestItems

@testitem "Destination start and reference time" setup = [Common] begin
    f = 0:0.25:8
    pol = (; plus = complex.(sin.(f)), cross = complex.(cos.(f)))
    sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
    r, s = 1126259460.0, 0.5
    # A source spectrum referenced to another time shifts the destination start instead.
    epoch = -0.125
    shifted = map(p -> p .* cis.(2π .* f .* epoch), pol)
    @test project(
        shifted,
        sky,
        detectors.H1;
        frequencies = f,
        start_time = s - epoch,
        reference_time = r,
    ) ≈
        project(pol, sky, detectors.H1; frequencies = f, start_time = s, reference_time = r)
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

@testitem "Network projection (Tuple and NamedTuple)" setup = [Common] begin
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
end
