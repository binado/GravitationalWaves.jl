using FrequencyDomainWaveforms
using Reactant
using Test
import Enzyme
import ForwardDiff

include("../enzyme_helpers.jl")
Reactant.set_default_backend("cpu")

function test_compiled(g)
    cases = enzyme_cases(g)
    x0 = Reactant.to_rarray(first(cases))
    # Fusing adjacent spin products to reduce(*) gives 0/0 in the adjoint
    # at zero spin in Reactant 0.2.299.
    opts = Reactant.CompileOptions(; disable_reduce_slice_fusion_passes = true)
    for outputs in (enzyme_outputs, enzyme_inplace)
        # Allow scalar reads of the short parameter vector during tracing.
        forward = @allowscalar @compile outputs(x0, g)
        reverse = @allowscalar @compile compile_options = opts reverse_gradient(x0, g, outputs)
        for x in cases
            input = Reactant.to_rarray(x)
            expected = enzyme_outputs(x, g)
            for (actual, reference) in zip(forward(input, g), expected)
                host = Array(actual)
                @test host ≈ reference rtol = 1.0e-9
                @test all(iszero, host[iszero.(reference)])
            end
            ref = ForwardDiff.gradient(y -> enzyme_loss(y, g, enzyme_outputs), x)
            actual = Array(reverse(input, g, outputs))
            @test all(isapprox.(actual, ref; rtol = 1.0e-6, atol = 1.0e-9))
        end
    end
    return
end

@testset "Reactant CPU" begin
    for g in (TaylorF2(), IMRPhenomD(), IMRPhenomXAS(), IMRPhenomXAS_NRTidalv3())
        @testset "$(typeof(g))" begin
            test_compiled(g)
        end
    end
end

@testset "Traced named tuple and nonzero grid start" begin
    f = 17.5:1.0:1024.5
    g = IMRPhenomD(; minimum_frequency = 25.0, maximum_frequency = 500.0)
    p = (;
        chirp_mass = 28.0, mass_ratio = 0.8, a_1 = 0.3, a_2 = 0.2,
        luminosity_distance = 450.0, theta_jn = 0.7, phase = 1.1,
    )
    traced = Reactant.to_rarray(p; track_numbers = true)
    h = @jit hphc_fd(f, traced, g)
    @test Array(h) ≈ hphc_fd(f, p, g) rtol = 1.0e-9
end
