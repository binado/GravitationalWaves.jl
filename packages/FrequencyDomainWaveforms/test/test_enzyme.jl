using TestItems

@testitem "Native Enzyme waveform gradients" tags = [:integration, :ad, :slow] setup = [Common] begin
    import Enzyme
    import ForwardDiff
    include("enzyme_helpers.jl")

    for g in (TaylorF2(), IMRPhenomD(), IMRPhenomXAS(), IMRPhenomXAS_NRTidalv3())
        @testset "$(typeof(g))" for x in enzyme_cases(g)
            expected = ForwardDiff.gradient(y -> enzyme_loss(y, g, enzyme_outputs), x)
            for outputs in (enzyme_outputs, enzyme_inplace)
                actual = reverse_gradient(x, g, outputs)
                tangent = only(
                    Enzyme.autodiff(
                        Enzyme.Forward, enzyme_loss, Enzyme.Duplicated(x, ones(length(x))),
                        Enzyme.Const(g), Enzyme.Const(outputs),
                    )
                )
                @test tangent ≈ sum(expected) rtol = 1.0e-7
                @test all(isapprox.(actual, expected; rtol = 1.0e-7, atol = 1.0e-9))
            end
        end
    end
end
