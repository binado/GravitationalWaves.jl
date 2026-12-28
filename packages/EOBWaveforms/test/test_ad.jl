using TestItems

@testitem "Shared waveform AD matrix" tags = [:ad] setup = [Common, Setup_ad] begin
    cases = applicable_cases(PRECISE; ids = BBH_IDS)
    test_waveform_ad(PRECISE, cases; grids = (GRID,), backends = (AutoForwardDiff(),))
end

@testitem "Equal masses with unequal spins" tags = [:ad] setup = [Common, Setup_ad] begin
    # The factorized odd-m modes in the flux are singular here unless the mass difference is
    # multiplied through. The masses are not ordered, which finite differences would need, so the
    # derivative is compared with the one of a slightly unequal binary.
    gradient_at(mass_1) = ForwardDiff.gradient(
        x -> sum(abs2, hphc(GRID, binary_parameters(x), GENERATOR)) * 1.0e42,
        [mass_1, 30.0, 0.5, -0.3, 0.7, 0.4, 500.0],
    )
    @test all(isfinite, gradient_at(30.0))
    @test gradient_at(30.0) ≈ gradient_at(30.0 + 1.0e-6) rtol = 1.0e-5
end

@testitem "Shared waveform AD matrix (Mooncake)" tags = [:integration, :ad] setup = [
    Common,
    Setup_ad,
] begin
    backends = (AutoForwardDiff(), AutoMooncake(; config = nothing))
    cases = applicable_cases(PRECISE; ids = BBH_IDS)
    test_waveform_ad(PRECISE, cases; grids = (GRID,), backends)
end

@testitem "Higher modes (Mooncake)" tags = [:integration, :ad] setup = [
    Common,
    Setup_ad,
] begin
    g = SEOBNRv5HM(;
        modes = EOBWaveforms.AVAILABLE_MODES,
        reltol = 1.0e-12,
        abstol = 1.0e-13,
        refinement = 4,
    )
    cases = applicable_cases(g; ids = ("bbh_aligned",))
    test_waveform_ad(
        g,
        cases;
        grids = (GRID,),
        backends = (AutoForwardDiff(), AutoMooncake(; config = nothing)),
    )
end

@testitem "Transformed Jacobian" tags = [:integration, :ad] setup = [Common, Setup_ad] begin
    test_waveform_jacobian(
        FourierTransformed(GENERATOR; ntimes = 8192, taper = (0.2, 0.0)),
        collect(values(PARAMS)),
        binary_parameters;
        grid = 24.0:0.25:128.0,
        backends = (AutoForwardDiff(), AutoMooncake(; config = nothing)),
        rtol = 1.0e-6,
        fd_rtol = 1.0e-4,
    )
end

# The attachment time then takes its derivative from the event that stops the solver.
@testitem "Attachment at the end of the plunge" tags = [:ad] setup = [Common] begin
    using StaticArrays: SVector

    const E = EOBWaveforms
    g = SEOBNRv5HM(; reltol = 1.0e-12, abstol = 1.0e-13)
    attachment(m1) = E.evolve(m1, 8.3, 0.27, -0.755, g).t_attach
    e = E.evolve(50.0, 8.3, 0.27, -0.755, g)
    @test e.t_attach ≈ last(e.solution.t)
    h = 1.0e-3
    difference = (
        8 * (attachment(50 + h) - attachment(50 - h)) -
            (attachment(50 + 2 * h) - attachment(50 - 2 * h))
    ) /
        (12 * h)
    dual = E.evolve(E.seed(SVector(50.0, 8.3, 0.27, -0.755))..., g)
    @test E.partial(dual.t_attach, 1) ≈ difference rtol = 1.0e-7
end

# Derivatives take other solver steps than values, so the waveform starts at a slightly different time.
@testitem "First sample of the whole waveform" tags = [:ad] setup = [Common] begin
    using ForwardDiff: ForwardDiff

    for chi in (0.3, 0.9, 0.99), fmin in (10.0, 20.0)
        params = merge(PARAMS, (chi_1 = chi, chi_2 = chi))
        g = SEOBNRv5HM(; fmin)
        t = first(hphc(params, g; dt = 1 / 4096).t, 2)
        strain(x) = hphc(t, NamedTuple{keys(params)}(Tuple(x)), g) .* 1.0e21
        x = collect(values(params))
        J = reshape(ForwardDiff.jacobian(strain, x), 2, :)
        # Samples this close differ little.
        @test J[1, :] ≈ J[2, :] rtol = 0.1
        for settings in (
                (; reltol = 1.0e-8, abstol = 1.0e-9),
                (; reltol = 1.0e-12, abstol = 1.0e-13),
            )
            other = SEOBNRv5HM(; fmin, settings...)
            @test hphc(t, params, other) ≈ hphc(t, params, g) rtol = 1.0e-4
        end
        # Times before the start still give zeros.
        early = [first(t) - 1.0e-3, first(t) - 1.0e-6]
        @test all(iszero, hphc(early, params, g))
    end
end
