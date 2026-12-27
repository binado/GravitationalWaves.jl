using TestItems

@testsnippet Setup_quality begin
    using Aqua
    using JET
end

@testitem "Aqua" setup = [Common, Setup_quality] begin
    Aqua.test_all(SurrogateWaveforms)
end

@testitem "JET" setup = [Common, Setup_quality] begin
    if JET.JET_AVAILABLE
        @testset "JET" begin
            JET.test_package(SurrogateWaveforms; target_modules = (SurrogateWaveforms,))
        end

        # The kernels must be free of runtime dispatch for the AD backends.
        @testset "JET optimisation" begin
            t, u = [0.0, 1.0, 2.5, 4.0], [0.0, 1.0, 1.5, 2.0]
            JET.@test_opt target_modules = (
                SurrogateWaveforms,
            ) SurrogateWaveforms.spline_columns([1.3], t, [u u])
            JET.@test_opt target_modules = (
                SurrogateWaveforms,
            ) SurrogateWaveforms.spline_root(t, u, 1.2)
            JET.@test_opt target_modules = (
                SurrogateWaveforms,
            ) SurrogateWaveforms.rescale_to_norm((0.1, 0.2, 0.3), 0.5)
        end
    end
end

@testitem "type stability" setup = [Common, Setup_quality] begin
    t, u = [0.0, 1.0, 2.5, 4.0], [0.0, 1.0, 1.5, 2.0]
    @test (@inferred SurrogateWaveforms.spline_columns([1.3], t, [u u])) isa Matrix{Float64}
    @test (@inferred SurrogateWaveforms.spline_root(t, u, 1.2)) isa Float64
    @test (@inferred SurrogateWaveforms.rescale_to_norm((0.1, 0.2, 0.3), 0.5)) isa
        NTuple{3, Float64}
end
