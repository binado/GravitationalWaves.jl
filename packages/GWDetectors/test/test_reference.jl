using TestItems

@testsnippet Setup_reference begin
    include("prototypes.jl")
    using JSON
    include("detector_fixtures.jl")
end

@testitem "Independent detector fixtures" tags = [:reference] setup = [
    Common,
    Setup_reference,
] begin
    path = joinpath((@__DIR__), "../../../reference/detectors.json")
    if !isfile(path)
        if get(ENV, "CI", "false") == "true"
            error("Missing detector fixtures: run python/generate_detectors.py")
        end
        @warn "Skipping detector references; run uv run --project python python python/generate_detectors.py"
    else
        fixtures = JSON.parsefile(path, DetectorFixtures)
        @test fixtures.schema_version == 1
        @test fixtures.generator == "python/generate_detectors.py"
        for field in (:astropy, :bilby, :numpy)
            @test !isempty(getfield(fixtures.versions, field))
        end
        @test ismissing(fixtures.lal_version)
        # The fixtures store wrapped Astropy IAU1982 angles plus independently
        # checked full turns relative to J2000.
        TWOPI = 2π
        gmst_by_gps = Dict(c.gps => c for c in fixtures.gmst)
        @test gmst_by_gps[630763213.0].turns == 0
        @test gmst_by_gps[630763213.0 - 86400.0].turns == -1
        @test gmst_by_gps[630763213.0 + 86400.0].turns == 1
        @test gmst_by_gps[0.0].turns < 0
        @test gmst_by_gps[2147483647.0].turns > 0
        for c in fixtures.gmst
            @test 0 <= c.wrapped < TWOPI
            @test c.turns == floor(c.turns)
            @test c.unwrapped ≈ c.wrapped + TWOPI * c.turns rtol = 0 atol = 1.0e-12
            actual = greenwich_mean_sidereal_time(c.gps)
            # PR2 separate whole/fraction seconds match the Astropy/Decimal
            # reference to 1.46e-11 rad unwrapped (1.29e-11 wrapped), about one
            # ULP of the large unwrapped angle.
            @test actual ≈ c.unwrapped rtol = 0 atol = 5.0e-11
            @test floor(actual / TWOPI) == c.turns
            @test actual - TWOPI * c.turns ≈ c.wrapped rtol = 0 atol = 5.0e-11
        end
        # Fixed-GMST responses use the same source geometry: measured maxima
        # are 4.5e-16 for plus/cross and 7e-18 s for delays across all sites,
        # including K1.
        for c in fixtures.responses
            args = (c.ra, c.dec, c.psi, c.gmst)
            d = detectors[Symbol(c.name)]
            actual = antenna_pattern(args..., d)
            @test [actual.plus, actual.cross] ≈ [c.plus, c.cross] rtol = 0 atol = 2.0e-15
            @test time_delay_from_geocenter(args[1], args[2], args[4], d) ≈
                c.delay rtol = 0 atol = 1.0e-16
        end
        for c in fixtures.projections
            sky = sky_reference(c.sky)
            d = detectors[Symbol(c.name)]
            p = (; plus = complex_vector(c.plus), cross = complex_vector(c.cross))
            f = range(first(c.f); step = c.f[2] - c.f[1], length = length(c.f))
            @test length(p.plus) == length(p.cross) == length(f)
            actual = project_fd(
                p,
                sky,
                d;
                frequencies = f,
                start_time = c.start_time,
                gmst_time = c.gmst_time,
            )
            expected = complex_vector(c.strain)
            # Measured maxima across sites: strain 3.3e-11 relative (mostly
            # GMST-driven phase), delay 4.9e-14 s, antenna 5.9e-12.
            @test maximum(abs, actual - expected) / maximum(abs, expected) < 2.0e-10
            @test time_delay_from_geocenter(sky, d) ≈ c.delay rtol = 0 atol = 2.0e-13
            a = antenna_pattern(merge(sky, (; geocent_time = c.gmst_time)), d)
            @test [a.plus, a.cross] ≈ c.antenna rtol = 0 atol = 2.0e-11
        end
    end
end

@testitem "Bilby interoperability fixtures" tags = [:reference] setup = [
    Common,
    Setup_reference,
] begin
    path = joinpath((@__DIR__), "../../../reference/detectors.json")
    if !isfile(path)
        if get(ENV, "CI", "false") == "true"
            error("Missing detector fixtures: run python/generate_detectors.py")
        end
        @warn "Skipping detector references; run uv run --project python python python/generate_detectors.py"
    else
        fixtures = JSON.parsefile(path, DetectorFixtures)
        for c in fixtures.projections
            sky = sky_reference(c.sky)
            d = detectors[Symbol(c.name)]
            p = (; plus = complex_vector(c.plus), cross = complex_vector(c.cross))
            f = range(first(c.f); step = c.f[2] - c.f[1], length = length(c.f))
            actual = project_fd(
                p,
                sky,
                d;
                frequencies = f,
                start_time = c.start_time,
                gmst_time = c.gmst_time,
            )
            expected = complex_vector(c.bilby.strain)
            # Bilby shares LAL timing ancestry; compare it separately from the
            # independent Astropy/NumPy oracles. Its timing now differs from the
            # IAU 1982 kernel by up to 9.1e-9 relative strain and 2.0e-11 s delay.
            @test maximum(abs, actual - expected) / maximum(abs, expected) < 2.5e-8
            @test time_delay_from_geocenter(sky, d) ≈ c.bilby.delay rtol = 0 atol = 5.0e-11
        end
    end
end
