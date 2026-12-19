using TestItems

@testitem "IMRPhenomT interface" setup = [Common, Setup_contract] begin
    g = GENERATOR
    test_modes_td_contract(g; params = PARAMS, times = GRID)
    @test domain(g) == TimeDomain
    @test is_differentiable(g)
    @test validate_parameters(GRID, PARAMS, g) === nothing
    @test_throws ArgumentError validate_parameters(
        GRID,
        merge(PARAMS, (lambda_1 = 1.0,)),
        g,
    )
    grid32 = range(Float32(first(GRID)); step = Float32(step(GRID)), length = length(GRID))
    @test validate_parameters(grid32, PARAMS, g) === nothing
    @test_throws ArgumentError validate_parameters(
        grid32,
        merge(PARAMS, (lambda_1 = 1.0,)),
        g,
    )
    h = @inferred hphc(GRID, PARAMS, g)
    @test h == hphc(GRID, CBCParameters(PARAMS), g)
    # Evaluation ignores sky and time keys shared with detector projection; validation does not.
    sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
    @test @inferred(hphc(GRID, merge(PARAMS, sky), g)) == h
    @test_throws ArgumentError validate_parameters(GRID, merge(PARAMS, sky), g)
    @test size(h) == (length(GRID), 2)
    @test hphc(GRID, merge(PARAMS, (luminosity_distance = 1000.0,)), g) ≈ h / 2
    @test iszero(AbstractWaveforms.polarizations([-2.0, 1.0], PARAMS, g))
    r = spherical_modes(GRID, PARAMS, g)
    @test r.mode_indices == ((2, 2), (2, -2))
    @test r.modes[:, 2] == conj.(r.modes[:, 1])
    s = hphc(PARAMS, g; dt = 1 / 4096)
    @test channels(s) == (:plus, :cross)
    @test parent(hphc(CBCParameters(PARAMS), g; dt = 1 / 4096)) == parent(s)
    @test parent(s) ≈ hphc(times(s), PARAMS, g)
    @test parent(hphc(collect(times(s)), PARAMS, g)) ≈ parent(s)
    @test parent(hphc(collect(times(s)), CBCParameters(PARAMS), g)) ≈ parent(s)
end

@testitem "IMRPhenomTHM modes" setup = [Common, Setup_contract] begin
    g = HIGHER
    test_modes_td_contract(g; params = PARAMS, times = GRID)
    r = @inferred spherical_modes(GRID, PARAMS, g)
    @test r.modes[:, 1:2] == spherical_modes(GRID, PARAMS, GENERATOR).modes
    equal = spherical_modes(GRID, fd_parameters(default_cases()["bbh_equal"]), g)
    for (j, (l, m)) in pairs(r.mode_indices)
        m < 0 && continue
        @test r.modes[:, j + 1] == (-1)^l * conj.(r.modes[:, j])
        if isodd(m)
            @test iszero(equal.modes[:, j])
        end
    end
end

@testitem "In-place evaluation reaches the generic fallback" setup = [
    Common,
    Setup_contract,
] begin
    fallback = which(
        AbstractWaveforms.polarizations!,
        Tuple{AbstractMatrix, AbstractVector{<:Real}, Any, AbstractWaveformGenerator},
    )
    for g in (GENERATOR, HIGHER)
        @test which(
            AbstractWaveforms.polarizations!,
            Tuple{Matrix{Float64}, typeof(GRID), typeof(PARAMS), typeof(g)},
        ) ==
            fallback
        expected = hphc(GRID, PARAMS, g)
        out = fill(NaN, size(expected))
        @test hphc!(out, GRID, PARAMS, g) === out
        @test out == expected
        series = TimeSeries(fill(NaN, size(expected)), GRID, (:plus, :cross))
        @test hphc!(series, PARAMS, g) === series
        @test parent(series) == expected
        @test_throws DimensionMismatch hphc!(zeros(length(GRID) - 1, 2), GRID, PARAMS, g)
    end
end

@testitem "FourierTransformed contracts" setup = [Common, Setup_contract] begin
    for g in (GENERATOR, HIGHER), taper in (nothing, (0.2, 0.0))
        w = FourierTransformed(g; taper)
        test_fourier_transformed_contract(
            w;
            params = PARAMS,
            grid = SPECTRAL,
            time_samples = 8192,
        )
        h = hphc(SPECTRAL, PARAMS, w; time_samples = 8192)
        @test h ≈ explicit_band(w, SPECTRAL, PARAMS)
        @test hphc(SPECTRAL, CBCParameters(PARAMS), w; time_samples = 8192) == h
        @test domain(w) == FrequencyDomain
        @test_throws ArgumentError hphc(PARAMS, w; dt = 1 / 4096)
    end
    # The model span (about 0.8 s here) must fit in the segment.
    @test_throws ArgumentError hphc(
        16.0:2.0:1024.0,
        PARAMS,
        FourierTransformed(GENERATOR);
        time_samples = 1024,
    )
end
