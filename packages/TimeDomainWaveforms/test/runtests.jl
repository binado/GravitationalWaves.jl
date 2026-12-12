using Test
using TimeDomainWaveforms
using AbstractWaveforms
using GWParameterConversion
using GWSeries
using ForwardDiff
using AbstractWaveformsTests
using ADTypes: AutoForwardDiff

const params = (mass_1 = 40.0, mass_2 = 25.0, chi_1 = 0.3, chi_2 = -0.15, theta_jn = 0.7, phase = 0.4, luminosity_distance = 500.0)
const grid = -0.15:(1 / 4096):0.05
const generator = IMRPhenomT(reference_frequency = 30.0)

@testset "Early inspiral frequency inversion" begin
    td = TimeDomainWaveforms
    p = merge(params, (; mass_1 = 5.0, mass_2 = 5.0, chi_1 = 0.0, chi_2 = 0.0))
    model = td.model(td.binary(p), IMRPhenomT(minimum_frequency = 20.0))
    @test td.frequency(model.start, model.ph) / (2pi * model.seconds) ≈ 20.0

    # Straddle the first TaylorT3 collocation point at fixed peak time.
    early = -5 / (model.ph.eta * td.THETA_CP[1]^8)
    f = td.frequency(early, model.ph) / (2pi * model.seconds)
    below = IMRPhenomT(reference_frequency = f - 1.0e-9)
    above = IMRPhenomT(reference_frequency = f + 1.0e-9)
    @test below([0.0], p) ≈ above([0.0], p) rtol = 1.0e-6
end

@testset "IMRPhenomT interface" begin
    g = generator
    test_modes_td_contract(g; params, times = grid)
    @test supports_time_domain(g) && !supports_frequency_domain(g)
    @test is_differentiable(g)
    @test validate_parameters(grid, params, g) === nothing
    @test_throws ArgumentError validate_parameters(grid, merge(params, (lambda_1 = 1.0,)), g)
    h = @inferred g(grid, params)
    @test h == g(grid, CBCParameters(params))
    @test size(h) == (length(grid), 2)
    @test g(grid, merge(params, (luminosity_distance = 1000.0,))) ≈ h / 2
    @test iszero(g([-2.0, 1.0], params))
    r = waveform_modes_td(g, params; times = grid)
    @test r.mode_indices == ((2, 2), (2, -2))
    @test r.modes[:, 2] == conj.(r.modes[:, 1])
    s = hphc_td(g, params; dt = 1 / 4096)
    @test channels(s) == (:plus, :cross)
    @test parent(s) ≈ g(times(s), params)
    @test parent(g(s, params)) ≈ parent(s)
end

const higher = IMRPhenomTHM(reference_frequency = 30.0)
@testset "IMRPhenomTHM modes" begin
    test_modes_td_contract(higher; params, times = grid)
    r = @inferred waveform_modes_td(higher, params; times = grid)
    @test r.modes[:, 1:2] == waveform_modes_td(generator, params; times = grid).modes
    equal = waveform_modes_td(higher, fd_parameters(default_cases()["bbh_equal"]); times = grid)
    for (j, (l, m)) in pairs(r.mode_indices)
        m < 0 && continue
        @test r.modes[:, j + 1] == (-1)^l * conj.(r.modes[:, j])
        if isodd(m)
            @test iszero(equal.modes[:, j])
        end
    end
end

function strain(x, g = generator)
    p = (; mass_1 = x[1], mass_2 = x[2], chi_1 = x[3], chi_2 = x[4], theta_jn = x[5], phase = x[6], luminosity_distance = x[7])
    return vec(g([-0.12, -0.04, -0.01, 0.003], p)) * 1.0e21
end

higher_sum(x) = sum(strain(x, higher))
strain_sum(x) = sum(strain(x))

if "integration" in ARGS
    @testset "fixed-time derivatives" begin
        x = collect(values(params))
        test_gradients(higher_sum, x; backends = (AutoForwardDiff(),), rtol = 1.0e-6, fd_rtol = 3.0e-5)
        test_gradients(strain_sum, x; backends = (AutoForwardDiff(),), rtol = 1.0e-6, fd_rtol = 3.0e-5)
        @test all(isfinite, ForwardDiff.jacobian(strain, [30.0, 30.0, 0.0, 0.0, 0.7, 0.4, 500.0]))
    end
    include("reference.jl")
end
