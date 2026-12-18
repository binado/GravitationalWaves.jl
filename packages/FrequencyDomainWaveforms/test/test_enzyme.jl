using TestItems

@testitem "Native Enzyme waveform gradients" tags = [:integration, :ad, :slow] setup = [
    Common,
] begin
    import Enzyme
    import ForwardDiff
    include("enzyme_helpers.jl")

    for g in (TaylorF2(), IMRPhenomD(), IMRPhenomXAS(), IMRPhenomXAS_NRTidalv3())
        @testset "$(typeof(g))" for x in enzyme_cases(g)
            expected = ForwardDiff.gradient(y -> enzyme_loss(y, g, enzyme_outputs), x)
            for outputs in (enzyme_outputs, enzyme_inplace)
                actual = reverse_gradient(x, g, outputs)
                direction = enzyme_direction(x)
                tangent = only(Enzyme.autodiff(
                    Enzyme.Forward,
                    enzyme_loss,
                    Enzyme.Duplicated(x, direction),
                    Enzyme.Const(g),
                    Enzyme.Const(outputs),
                ))
                @test tangent ≈ sum(expected .* direction) rtol = 1.0e-7
                @test all(isfinite, actual)
                @test all(isapprox.(actual, expected; rtol = 1.0e-7, atol = 1.0e-9))
            end
        end
    end
end

@testitem "Enzyme xas_solve reverse rule" tags = [:integration, :ad] setup = [Common] begin
    import Enzyme
    import ForwardDiff
    # fatou-ignore duplicate-include: each test item evaluates the helpers afresh
    include("enzyme_helpers.jl")

    @testset "N = $N" for N in (3, 4, 5)
        rows, b = solve_case(N)
        v = Val(N)
        expected_rows = ForwardDiff.gradient(r -> solve_loss(r, b, v), rows)
        expected_b = ForwardDiff.gradient(y -> solve_loss(rows, y, v), b)
        # Both arguments active.
        both = Enzyme.gradient(Enzyme.Reverse, solve_loss, rows, b, Enzyme.Const(v))
        @test both[1] ≈ expected_rows rtol = 1.0e-9
        @test both[2] ≈ expected_b rtol = 1.0e-9
        # Constant rows, active right-hand side.
        only_b = Enzyme.gradient(Enzyme.Reverse, y -> solve_loss(rows, y, v), b)[1]
        @test only_b ≈ expected_b rtol = 1.0e-9
    end
end
