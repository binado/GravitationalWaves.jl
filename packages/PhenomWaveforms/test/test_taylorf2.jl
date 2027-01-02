using TestItems

@testitem "TaylorF2: 4.5PN flux balance" setup = [Common, Setup_flux_balance] begin
    using ForwardDiff: derivative

    # The SPA phase satisfies d²Ψ/dΩ² = 2 dt/dΩ with Ω = v³ / M, and dt = -dE / F. Compare both sides
    # relative to the leading order, 5/(16ν) v⁻⁹ for d(dΨ/dΩ)/dv with M = 1.
    function residual(v, ν, order)
        δ = sqrt(1 - 4ν)
        m1, m2 = (1 + δ) / 2, (1 - δ) / 2
        pn = PhenomWaveforms.taylorf2_pn_phasing(m1, m2, 0.0, 0.0)
        higher = PhenomWaveforms.TaylorF2HigherPhasing(m1, m2, order)
        Ψ(v) = PhenomWaveforms.taylorf2_phasing(pn, v) +
            PhenomWaveforms.taylorf2_phasing(higher, v)
        slope(v) = derivative(Ψ, v) / (3 * v^2)
        x = v^2
        return 1 - derivative(slope, v) * 16ν * v^9 / 5 * flux(x, ν) / energy_slope(x, ν)
    end

    for ν in (0.05, 0.16, 0.25)
        # Omitted terms are O(v¹⁰), and an error δ of the coefficient at order k leaves about δ vᵏ.
        v = 0.025
        bound = 0.5 * (2v)^9
        @test abs(residual(v, ν, 9)) < bound
        # The bound detects the absence of either higher term.
        @test abs(residual(v, ν, 8)) > 2 * bound
        @test abs(residual(v, ν, 7)) > 20 * bound
    end
end

# The balance bounds the last coefficient only loosely. These values come from evaluating Eq. (9) of
# arXiv:2304.11185 in exact arithmetic with Symbolics.jl, which also satisfies the balance exactly.
@testitem "TaylorF2: 4.5PN coefficients" setup = [Common] begin
    for (ν, expected) in (
            (
                0.16,
                (
                    -590.8626248913546,
                    528.7052456538171,
                    3286.332846271492,
                    -2048.916808741229,
                ),
            ),
            (
                0.25,
                (
                    826.4958033404868,
                    661.7626606198035,
                    1231.0708583795642,
                    -2048.916808741229,
                ),
            ),
        )
        coefficients = (
            PhenomWaveforms.taylorf2_phasing_8pn_log(ν),
            PhenomWaveforms.taylorf2_phasing_8pn_log2(ν),
            PhenomWaveforms.taylorf2_phasing_9pn(ν),
            PhenomWaveforms.taylorf2_phasing_9pn_log(ν),
        )
        @test all(isapprox.(coefficients, expected; rtol = 1.0e-11))
    end
end

@testitem "TaylorF2: phase orders" setup = [Common] begin
    f = 20.0:0.25:400.0
    params = (
        mass_1 = 2.0,
        mass_2 = 1.4,
        chi_1 = 0.1,
        chi_2 = -0.05,
        luminosity_distance = 100.0,
        theta_jn = 0.7,
        phase = 0.4,
    )
    waves = Dict(
        order => amplitude_phase(f, params, TaylorF2(; pn_phase_order = order))
        for order in (-1, 7, 8, 9)
    )
    @test waves[-1] == waves[9]
    @test waves[7].phase != waves[8].phase != waves[9].phase
    @test waves[7].amplitude == waves[9].amplitude
    # Every order has the same phase at the reference frequency.
    i = findfirst(==(fref(TaylorF2())), f)
    @test waves[7].phase[i] ≈ waves[9].phase[i]
    @test_throws ArgumentError TaylorF2(; pn_phase_order = 10)
end
