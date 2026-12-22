using TestItems

@testitem "IMRPhenomT interface" setup = [Common, Setup_contract] begin
    g = GENERATOR
    settings = (; params = PARAMS, source = SOURCE, other = OTHER)
    test_modes_td_contract(g; settings..., times = GRID)
    test_modes_td_contract(g; settings..., dt = 1 / 4096)
    @test domain(g) == TimeDomain
    @test is_differentiable(g)
    grid32 = range(Float32(first(GRID)); step = Float32(step(GRID)), length = length(GRID))
    @test hphc(grid32, SOURCE, g) == hphc(grid32, PARAMS, g)
    h = @inferred hphc(GRID, PARAMS, g)
    # Sky and time keys shared with detector projection are ignored.
    sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
    @test @inferred(hphc(GRID, merge(PARAMS, sky), g)) == h
    @test size(h) == (length(GRID), 2)
    @test hphc(GRID, merge(PARAMS, (luminosity_distance = 1000.0,)), g) ≈ h / 2
    @test iszero(AbstractWaveforms.polarizations([-2.0, 1.0], PARAMS, g))
    r = spherical_modes(GRID, PARAMS, g)
    @test r.mode_indices == ((2, 2), (2, -2))
    @test r.modes[:, 2] == conj.(r.modes[:, 1])
    s = hphc(PARAMS, g; dt = 1 / 4096)
    @test channels(s) == (:plus, :cross)
    @test parent(s) ≈ hphc(times(s), PARAMS, g)
    @test parent(hphc(collect(times(s)), PARAMS, g)) ≈ parent(s)
end

@testitem "Source checks happen at preparation" setup = [Common, Setup_contract] begin
    base = Base.structdiff(PARAMS, (; chi_1 = 0, chi_2 = 0))
    aligned = merge(base, (a_1 = 0.3, a_2 = 0.15, tilt_1 = 0.0, tilt_2 = Float64(π)))
    in_plane = merge(aligned, (tilt_1 = 0.5,))
    for g in (GENERATOR, HIGHER)
        h = hphc(GRID, PARAMS, g)
        zeros_allowed = (lambda_1 = 0.0, lambda_2 = 0.0, eccentricity = 0.0)
        for params in (aligned, merge(PARAMS, zeros_allowed))
            @test hphc(GRID, params, g) == h
            @test hphc(GRID, CBCParameters(params), g) == h
        end
        for params in (
                in_plane,
                merge(PARAMS, (lambda_1 = 1.0,)),
                merge(PARAMS, (lambda_2 = 1.0,)),
                merge(PARAMS, (eccentricity = 0.1,)),
                # The minimum frequency lies above the peak frequency.
                merge(PARAMS, (mass_1 = 4000.0, mass_2 = 2500.0)),
            )
            for input in (params, CBCParameters(params))
                @test_throws ArgumentError waveform_parameters(g, input)
                @test_throws ArgumentError hphc(GRID, input, g)
                @test_throws ArgumentError hphc(input, g; dt = 1 / 4096)
            end
        end
        @test_throws MethodError waveform_parameters(g, collect(values(PARAMS)))
    end
end

@testitem "Grid checks happen at evaluation" setup = [Common, Setup_contract] begin
    for g in (GENERATOR, HIGHER)
        prepared = waveform_parameters(g, PARAMS)
        for input in (PARAMS, SOURCE, prepared)
            for dt in (0.0, -1 / 4096, Inf, NaN)
                @test_throws ArgumentError hphc(input, g; dt)
            end
            @test_throws ArgumentError spherical_modes(input, g; dt = 0.0)
            @test_throws ArgumentError hphc(reverse(GRID), input, g)
        end
        @test hphc(GRID, prepared, g) == hphc(GRID, PARAMS, g)
    end
    # Only a generator of the same model reuses a prepared value.
    prepared = waveform_parameters(GENERATOR, PARAMS)
    @test_throws ArgumentError hphc(GRID, prepared, HIGHER)
    @test hphc(GRID, prepared, IMRPhenomT(reference_frequency = 30.0)) ==
        hphc(GRID, PARAMS, GENERATOR)
end

@testitem "IMRPhenomTHM modes" setup = [Common, Setup_contract] begin
    g = HIGHER
    settings = (; params = PARAMS, source = SOURCE, other = OTHER_HIGHER)
    test_modes_td_contract(g; settings..., times = GRID)
    test_modes_td_contract(g; settings..., dt = 1 / 4096)
    # Equal bodies have no odd-m modes.
    symmetric = fd_parameters(default_cases()["bbh_equal"])
    test_modes_td_contract(
        g;
        params = symmetric,
        source = CBCParameters(symmetric),
        other = OTHER_HIGHER,
        times = GRID,
    )
    r = @inferred spherical_modes(GRID, PARAMS, g)
    @test r.modes[:, 1:2] == spherical_modes(GRID, PARAMS, GENERATOR).modes
    equal = spherical_modes(GRID, symmetric, g)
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
    for (g, other) in ((GENERATOR, OTHER), (HIGHER, OTHER_HIGHER)), taper in (
            nothing,
            (0.2, 0.0),
        )
        w = FourierTransformed(g; taper)
        test_fourier_transformed_contract(
            w;
            params = PARAMS,
            source = SOURCE,
            other = FourierTransformed(other; taper),
            grid = SPECTRAL,
            time_samples = 8192,
        )
        h = hphc(SPECTRAL, PARAMS, w; time_samples = 8192)
        @test h ≈ explicit_band(w, SPECTRAL, PARAMS)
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
