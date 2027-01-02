using TestItems

@testitem "TaylorF2: 4.5PN flux balance" setup = [
    Common,
    Setup_pn_variables,
    Setup_flux_balance,
] begin
    using ForwardDiff: derivative

    # The SPA phase satisfies d²Ψ/dΩ² = 2 dt/dΩ with Ω = v³ / M, and dt = -dE / F. Compare both sides
    # relative to the leading order, 5/(16ν) v⁻⁹ for d(dΨ/dΩ)/dv with M = 1.
    function residual(v, ν, order)
        s = PhenomWaveforms.taylorf2_phase_series(pn_source(ν), order, 8)
        Ψ(v) = PhenomWaveforms.taylorf2_phase(v, s)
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
        a = PhenomWaveforms.taylorf2_phase_terms(ν)
        b = PhenomWaveforms.taylorf2_phase_log_terms(ν)
        coefficients = (b[9], PhenomWaveforms.taylorf2_phase_log2_term(ν), a[10], b[10])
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

# `taylorf2_pn_phasing` is the LAL phase, with all terms to 3PN and those linear in the spins at 3.5PN.
@testitem "TaylorF2: agreement with the LAL phasing" setup = [Common] begin
    using ForwardDiff: derivative

    function coefficients(m1, m2, χ1, χ2)
        source = PhenomWaveforms.pn_variables(m1, m2, χ1, χ2)
        return PhenomWaveforms.taylorf2_phase_series(source, 7, 7)
    end
    for (m1, m2, χ1, χ2) in (
            (1.4, 1.4, 0.0, 0.0),
            (30.0, 20.0, 0.5, -0.9),
            (10.0, 1.4, -0.7, 0.2),
        )
        s = coefficients(m1, m2, χ1, χ2)
        lal = PhenomWaveforms.taylorf2_pn_phasing(m1, m2, χ1, χ2)
        # The term at k = 5 without a logarithm is a constant phase, absent from TaylorF2.
        for k in (0, 1, 2, 3, 4, 6)
            @test s.a[k + 1] ≈ lal.v[k + 1] rtol = 1.0e-12
        end
        @test iszero(s.a[6])
        @test s.b[6] ≈ lal.vlogv5 rtol = 1.0e-12
        @test s.b[7] ≈ lal.vlogv6 rtol = 1.0e-12
        # At 3.5PN, LAL has only the terms linear in the spins.
        new(x) = coefficients(m1, m2, x * χ1, x * χ2).a[8]
        old(x) = PhenomWaveforms.taylorf2_pn_phasing(m1, m2, x * χ1, x * χ2).v[8]
        @test new(0.0) ≈ old(0.0) rtol = 1.0e-12
        @test derivative(new, 0.0) ≈ old(1.0) - old(0.0) rtol = 1.0e-11 atol = 1.0e-12
        iszero(χ1) || @test !isapprox(new(1.0), old(1.0); rtol = 1.0e-3)
    end
end

# Both models come from one energy and flux, and dt/dΩ follows from either one.
@testitem "TaylorF2: agreement with TaylorT3" setup = [Common, Setup_pn_variables] begin
    using ForwardDiff: derivative

    function difference(θ, source, spin_order)
        t3 = PhenomWaveforms.taylort3_series(source, 8, 8)
        f2 = PhenomWaveforms.taylorf2_phase_series(source, 8, spin_order)
        v = cbrt(PhenomWaveforms.taylort3_frequency(θ, t3))
        time_rate = 40 / (source.ν * θ^9) / PhenomWaveforms.taylort3_slope(θ, t3)
        slope(v) = derivative(v -> PhenomWaveforms.taylorf2_phase(v, f2), v) / (3 * v^2)
        return derivative(slope, v) / (3 * v^2) / (2 * time_rate) - 1
    end
    for ν in (0.05, 0.16, 0.25), (χ1, χ2) in ((0.9, 0.9), (0.8, -0.5), (-0.9, 0.3))
        source = pn_source(ν, χ1, χ2)
        # Omitted terms are of order 9, so halving θ divides the difference by about 2⁹.
        coarse, fine = difference(0.1, source, 8), difference(0.05, source, 8)
        @test abs(fine) < abs(coarse) / 2^8
        # Without the 4PN spin terms it falls by about 2⁸ only and is much larger.
        @test abs(difference(0.05, source, 7)) > 3 * abs(fine)
    end
end

@testitem "TaylorF2: spin orders" setup = [Common] begin
    f = 20.0:0.25:400.0
    params = (
        mass_1 = 8.0,
        mass_2 = 1.4,
        chi_1 = 0.6,
        chi_2 = -0.2,
        luminosity_distance = 100.0,
        theta_jn = 0.7,
        phase = 0.4,
    )
    phase(; kwargs...) = amplitude_phase(f, params, TaylorF2(; kwargs...)).phase
    @test phase() == phase(; pn_spin_order = 8)
    for order in 3:8
        @test phase(; pn_spin_order = order) != phase(; pn_spin_order = order - 1)
    end
    # Spin terms stop at the order of the phase.
    @test phase(; pn_phase_order = 6) == phase(; pn_phase_order = 6, pn_spin_order = 6)
    plain = merge(params, (chi_1 = 0.0, chi_2 = 0.0))
    @test phase(; pn_spin_order = 0) == amplitude_phase(f, plain, TaylorF2()).phase
    @test_throws ArgumentError TaylorF2(; pn_spin_order = 9)
end
