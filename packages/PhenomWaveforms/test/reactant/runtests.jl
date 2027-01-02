using PhenomWaveforms
using Reactant
using Test
import Enzyme
import ForwardDiff

include("../enzyme_helpers.jl")
Reactant.set_default_backend("cpu")

function test_compiled(g)
    cases = enzyme_cases(g)
    x0 = Reactant.to_rarray(first(cases))
    for outputs in (enzyme_outputs, enzyme_inplace)
        # Allow scalar reads of the short parameter vector during tracing.
        forward = @allowscalar @compile outputs(x0, g)
        reverse_compiled = @allowscalar @compile reverse_gradient(x0, g, outputs)
        for x in cases
            input = Reactant.to_rarray(x)
            expected = enzyme_outputs(x, g)
            for (actual, reference) in zip(forward(input, g), expected)
                host = Array(actual)
                @test host ≈ reference rtol = 1.0e-9
                @test all(iszero, host[iszero.(reference)])
            end
            ref = ForwardDiff.gradient(y -> enzyme_loss(y, g, enzyme_outputs), x)
            actual = Array(reverse_compiled(input, g, outputs))
            @test all(isfinite, actual)
            @test all(isapprox.(actual, ref; rtol = 1.0e-6, atol = 1.0e-9))
        end
    end
    return
end

@testset "Reactant CPU" begin
    for g in (
            TaylorF2(),
            TaylorF2(; cutoff = nothing),
            IMRPhenomD(),
            IMRPhenomXAS(),
            IMRPhenomXAS_NRTidalv3(),
        )
        @testset "$(typeof(g))" begin
            test_compiled(g)
        end
    end
end

@testset "Traced named tuple and nonzero grid start" begin
    f = 17.5:1.0:1024.5
    g = IMRPhenomD(; fmin = 25.0, fmax = 500.0)
    p = (;
        chirp_mass = 28.0,
        mass_ratio = 0.8,
        a_1 = 0.3,
        a_2 = 0.2,
        luminosity_distance = 450.0,
        theta_jn = 0.7,
        phase = 1.1,
    )
    traced = Reactant.to_rarray(p; track_numbers = true)
    h = @jit hphc(f, traced, g)
    @test Array(h) ≈ hphc(f, p, g) rtol = 1.0e-9
end

# Compare each traced branch replacement with the native implementation on a sweep.
host(x::Tuple) = map(host, x)
host(x) = Float64(x)

function test_scalar(fn, values)
    compiled = @compile fn(Reactant.ConcreteRNumber(first(values)))
    for v in values
        @test all(host(compiled(Reactant.ConcreteRNumber(v))) .≈ host(fn(v)))
    end
    return
end

isco(a) = PhenomWaveforms.xas_isco(a)
peak_shift(gamma2) = PhenomWaveforms.xas_peak_shift(gamma2)
quadrupole_octupole(lambda) = PhenomWaveforms.tidal_quadrupole_octupole(lambda)
taper(x) = (
    PhenomWaveforms.planck_taper(x, 1.0, 2.0),
    PhenomWaveforms.planck_taper_derivative(x, 1.0, 2.0),
)

@testset "Traced branch replacements" begin
    @testset "xas_isco" test_scalar(
        isco,
        [-0.9, -0.3, -1.0e-3, -5.0e-5, 0.0, 5.0e-5, 1.0e-3, 0.3, 0.9],
    )
    @testset "xas_peak_shift" test_scalar(peak_shift, [-0.9, -0.2, 0.2, 0.9, 1.0, 1.5, 4.0])
    @testset "tidal_quadrupole_octupole" test_scalar(
        quadrupole_octupole,
        [0.0, 0.5, 0.999, 1.0, 1.001, 50.0, 500.0],
    )
    @testset "planck_taper" test_scalar(
        taper,
        [0.5, 1.0, 1.001, 1.25, 1.5, 1.999, 2.0, 2.5],
    )
end
