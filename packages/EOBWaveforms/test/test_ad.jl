using TestItems

@testitem "Shared waveform AD matrix" tags = [:ad] setup = [Common, Setup_ad] begin
    cases = applicable_cases(GENERATOR; ids = BBH_IDS)
    test_waveform_ad(
        GENERATOR,
        cases;
        grids = (GRID,),
        backends = (AutoForwardDiff(),),
        atol = ATOL,
    )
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
    cases = applicable_cases(GENERATOR; ids = BBH_IDS)
    test_waveform_ad(GENERATOR, cases; grids = (GRID,), backends, atol = ATOL)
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
    dual = E.evolve(E.seed(E.PARAMETERS, SVector(50.0, 8.3, 0.27, -0.755))..., g)
    @test E.partial(E.PARAMETERS, dual.t_attach, 1) ≈ difference rtol = 1.0e-7
end
