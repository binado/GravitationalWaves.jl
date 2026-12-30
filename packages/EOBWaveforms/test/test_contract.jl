using TestItems

@testitem "SEOBNRv5HM interface" setup = [Common, Setup_contract] begin
    g = GENERATOR
    settings = (; params = PARAMS, source = SOURCE)
    test_modes_td_contract(g; settings..., times = GRID)
    test_modes_td_contract(g; settings..., times = [-0.14, -0.05, -0.049, 0.0, 0.003])
    test_modes_td_contract(g; settings..., dt = 1 / 4096)
    @test isdifferentiable(g)
    @test AbstractWaveforms.approximant(g) == "SEOBNRv5HM"
    h = @inferred hphc(GRID, PARAMS, g)
    @test hphc(GRID, merge(PARAMS, (; luminosity_distance = 1000.0)), g) ≈ h / 2
    @test iszero(AbstractWaveforms.raw_polarizations([-10.0, 1.0], PARAMS, g))
    r = spherical_modes(GRID, PARAMS, g)
    @test r.mode_indices == ((2, 2), (2, -2))
    @test r.modes[:, 2] == conj.(r.modes[:, 1])
end

@testitem "FourierTransformed contract" setup = [Common, Setup_contract] begin
    for taper in (nothing, (0.2, 0.0))
        test_fourier_transformed_contract(
            FourierTransformed(GENERATOR; ntimes = 8192, taper);
            params = PARAMS,
            source = SOURCE,
            grid = SPECTRAL,
        )
    end
end

@testitem "The amplitude peaks at time zero" setup = [Common, Setup_contract] begin
    # Mild, unequal and nearly extremal binaries, and two whose evolution ends before the attachment.
    for (q, chi_1, chi_2) in (
            (1.0, 0.0, 0.0),
            (3.0, -0.8, 0.7),
            (2.0, 0.99, 0.99),
            (6.0, 0.27, -0.75),
            (99.0, 0.2, 0.0),
        )
        source = (; mass_1 = 60q / (1 + q), mass_2 = 60 / (1 + q), chi_1, chi_2)
        # The default refinement leaves an interpolation error of up to 1e-4 at the highest spins.
        g = SEOBNRv5HM(; modes = ((2, 2),), refinement = 4)
        params = merge(PARAMS, source)
        dt = 1 / 16384
        r = spherical_modes(params, g; dt)
        amplitude = abs.(r.modes[:, 1])
        @test all(isfinite, amplitude)
        @test abs(r.t[argmax(amplitude)]) <= 2dt
        # The inspiral and the ringdown meet smoothly.
        before, after = spherical_modes([-1.0e-9, 1.0e-9], params, g).modes[:, 1]
        @test before ≈ after rtol = 1.0e-5
    end
end

@testitem "Initial and reference frequencies" setup = [Common] begin
    dt = 1 / 16384
    frequency(r, i) = abs(angle(r.modes[i + 1, 1] * conj(r.modes[i, 1]))) / (2π * dt)
    r = spherical_modes(PARAMS, SEOBNRv5HM(fmin = 20.0); dt)
    @test frequency(r, 1) ≈ 20.0 rtol = 2.0e-3
    # A lower `fmin` only adds cycles before the reference frequency. The quasi-circular start leaves
    # a small residual eccentricity.
    late, early = (SEOBNRv5HM(; fmin, fref = 20.0) for fmin in (15.0, 10.0))
    @test spherical_modes(GRID, PARAMS, late).modes ≈
        spherical_modes(GRID, PARAMS, early).modes rtol = 2.0e-2
end

@testitem "Source and setting checks" setup = [Common, Setup_contract] begin
    base = Base.structdiff(PARAMS, (; chi_1 = 0, chi_2 = 0))
    aligned = merge(base, (a_1 = 0.3, a_2 = 0.15, tilt_1 = 0.0, tilt_2 = Float64(π)))
    @test hphc(GRID, aligned, GENERATOR) == hphc(GRID, PARAMS, GENERATOR)
    for params in (
            merge(aligned, (; tilt_1 = 0.5)),
            merge(PARAMS, (; lambda_1 = 1.0)),
            merge(PARAMS, (; eccentricity = 0.1)),
            merge(PARAMS, (; mass_1 = 101.0, mass_2 = 1.0)),
        )
        @test_throws ArgumentError hphc(GRID, params, GENERATOR)
    end
    # The reference frequency lies above the merger.
    @test_throws ArgumentError hphc(GRID, PARAMS, SEOBNRv5HM(fref = 1000.0))
    for dt in (0.0, -1 / 4096, NaN)
        @test_throws ArgumentError hphc(PARAMS, GENERATOR; dt)
    end
    @test_throws ArgumentError SEOBNRv5HM(fmin = 0.0)
    @test_throws ArgumentError SEOBNRv5HM(fmin = 20.0, fref = 10.0)
    @test_throws ArgumentError SEOBNRv5HM(reltol = 0.0)
    @test_throws ArgumentError SEOBNRv5HM(refinement = 0)
    for modes in ((), ((2, 2), (2, 2)), ((2, -2),), ((6, 6),))
        @test_throws ArgumentError SEOBNRv5HM(; modes)
    end
    @test hphc(GRID, PARAMS, SEOBNRv5HM(fref = 30.0, modes = [(2, 2)])) ==
        hphc(GRID, PARAMS, GENERATOR)
    @test EOBWaveforms.signed_labels(((2, 2), (3, 3))) == ((2, 2), (2, -2), (3, 3), (3, -3))
end

@testitem "Refinement of the interpolation" setup = [Common] begin
    reference = hphc(GRID, PARAMS, SEOBNRv5HM(refinement = 16))
    errors = [
        maximum(abs, hphc(GRID, PARAMS, SEOBNRv5HM(; refinement)) - reference) /
            maximum(abs, reference)
        for refinement in 1:4
    ]
    @test issorted(errors; rev = true)
    @test errors[2] < 1.0e-5
    @test errors[4] < 1.0e-6
end

@testitem "Higher modes" setup = [Common, Setup_contract] begin
    @test SEOBNRv5HM().modes == ((2, 2), (2, 1), (3, 3), (3, 2), (4, 4), (4, 3))
    modes = ((3, 3), (2, 2), (4, 4), (5, 5), (2, 1), (4, 3), (3, 2))
    g = SEOBNRv5HM(; fmin = 20.0, fref = 30.0, modes)
    @test spherical_modes(GRID, PARAMS, g).mode_indices ==
        (
            (3, 3),
            (3, -3),
            (2, 2),
            (2, -2),
            (4, 4),
            (4, -4),
            (5, 5),
            (5, -5),
            (2, 1),
            (2, -1),
            (4, 3),
            (4, -3),
            (3, 2),
            (3, -2),
        )
    test_modes_td_contract(
        g;
        times = [-0.14, -0.05, -0.049, 0.0, 0.003],
        params = PARAMS,
        source = SOURCE,
    )
    test_modes_td_contract(g; dt = 1 / 4096, params = PARAMS, source = SOURCE)

    # Selecting fewer modes does not change the ones that stay.
    r = spherical_modes(GRID, PARAMS, g)
    for (j, mode) in pairs(modes)
        single = spherical_modes(
            GRID,
            PARAMS,
            SEOBNRv5HM(; fmin = 20.0, fref = 30.0, modes = (mode,)),
        )
        @test single.modes == r.modes[:, (2 * j - 1):(2 * j)]
    end

    # The modes and their slopes are continuous at the attachment, which is 10 M earlier for (5,5).
    h = 1.0e-7
    total_mass = (PARAMS.mass_1 + PARAMS.mass_2) * EOBWaveforms.MTSUN_SI
    for (j, mode) in pairs(modes)
        time = mode == (5, 5) ? -10 * total_mass : 0.0
        values = spherical_modes(time .+ [-2 * h, -h, h, 2 * h], PARAMS, g).modes[:, 2 * j]
        @test values[2] ≈ values[3] rtol = 1.0e-3
        @test values[2] - values[1] ≈ values[4] - values[3] rtol = 1.0e-3
    end
end

@testitem "Odd modes of equal binaries" tags = [:ad] setup = [Common] begin
    using ForwardDiff: ForwardDiff

    g = SEOBNRv5HM(modes = ((3, 3), (2, 1), (5, 5), (4, 3), (4, 4), (3, 2)))
    # Changing the mass difference at a fixed total mass leaves the orbit unchanged to first order.
    function modes(difference)
        masses = (; mass_1 = 30.0 + difference / 2, mass_2 = 30.0 - difference / 2)
        source = merge(PARAMS, masses, (; chi_1 = 0.4, chi_2 = 0.4))
        return spherical_modes(GRID, source, g).modes .* 1.0e21
    end
    equal = modes(0.0)
    @test all(iszero, equal[:, 1:8])
    @test all(!iszero, equal[:, 9:12])
    # Close to it, (3,3) is proportional to the difference of the masses.
    expected = modes(1.0e-3)[:, 1] ./ 1.0e-3
    @test modes(1.0e-6)[:, 1] ./ 1.0e-6 ≈ expected rtol = 1.0e-4
    function slope(difference)
        return ForwardDiff.derivative(difference) do d
            h = modes(d)[:, 1:2:7]
            vcat(real.(h), imag.(h))
        end
    end
    @test slope(1.0e-6)[:, 1] ≈ vcat(real.(expected), imag.(expected)) rtol = 1.0e-4
    @test all(isfinite, slope(0.0))
end
