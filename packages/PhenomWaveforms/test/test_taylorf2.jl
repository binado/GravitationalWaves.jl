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

# The inspiral amplitude of IMRPhenomXAS is the same series to 3PN without spins. With spins, that of
# IMRPhenomD lacks two parts of the (2,2) mode: the terms quadratic in one spin at 2PN, and those linear in
# the spins at 2.5PN.
@testitem "TaylorF2: amplitude of the Phenom models" setup = [Common] begin
    series(m1, m2, χ1, χ2) = PhenomWaveforms.taylorf2_amplitude_series(
        PhenomWaveforms.pn_variables(m1, m2, χ1, χ2),
        8,
        8,
    )
    for m1 in (0.5, 0.6, 0.85)
        m2 = 1 - m1
        ν, δ = m1 * m2, m1 - m2
        s = series(m1, m2, 0.0, 0.0)
        xas = PhenomWaveforms.xas_pn_amplitude(ν, δ, 0.0, 0.0)
        for k in 0:6
            @test s.a[k + 1] * π^(k / 3) ≈ xas[k + 1] rtol = 1.0e-12 atol = 1.0e-12
            @test abs(s.b[k + 1]) < 1.0e-12
        end
        for (χ1, χ2) in ((0.5, -0.3), (-0.9, 0.7))
            s = series(m1, m2, χ1, χ2)
            d = PhenomWaveforms.amp_ins_prefactors(
                ν,
                χ1,
                χ2,
                χ1^2,
                χ2^2,
                ν^2,
                ν^3,
                δ,
                1 + δ,
            )
            (; S, Σ) = PhenomWaveforms.pn_variables(m1, m2, χ1, χ2)
            self_spin = (m1 * χ1)^2 + (m2 * χ2)^2
            spin_orbit = (-163 / 63 - 92 / 63 * ν) * S + (-1 / 21 + 20 / 63 * ν) * δ * Σ
            @test s.a[3] * π^(2 / 3) ≈ d.two_thirds rtol = 1.0e-12
            @test s.a[4] * π ≈ d.one rtol = 1.0e-12
            @test s.a[5] - self_spin ≈ d.four_thirds / π^(4 / 3) rtol = 1.0e-12
            @test s.a[6] - spin_orbit ≈ d.five_thirds / π^(5 / 3) rtol = 1.0e-12
        end
    end
end

# In the SPA, the square of the amplitude is that of the mode over the rate of its frequency.
@testitem "TaylorF2: amplitude of TaylorT3" setup = [Common, Setup_pn_variables] begin
    function difference(θ, source, order)
        s = PhenomWaveforms.taylort3_series(source, 9, 8)
        ω = PhenomWaveforms.taylort3_frequency(θ, s)
        v = cbrt(ω)
        # dω/dt relative to its leading order, 96ν/5 v¹¹.
        rate = PhenomWaveforms.taylort3_slope(θ, s) *
            source.ν *
            θ^9 /
            40 /
            (96 / 5 * source.ν * v^11)
        mode = PhenomWaveforms.taylort3_relative_amplitude(
            v,
            PhenomWaveforms.taylort3_amplitude_series(source, 8, 8),
        )
        f2 = PhenomWaveforms.taylorf2_amplitude_series(source, order, 8)
        return PhenomWaveforms.taylorf2_relative_amplitude(v, f2) - abs(mode) / sqrt(rate)
    end
    for ν in (0.05, 0.16, 0.25), (χ1, χ2) in ((0.0, 0.0), (0.9, 0.9), (0.8, -0.5))
        source = pn_source(ν, χ1, χ2)
        # The first spin terms missing from the amplitude are those of 4PN order.
        order = iszero(χ1) ? 9 : 8
        coarse, fine = difference(0.1, source, 8), difference(0.05, source, 8)
        @test abs(fine) < abs(coarse) / 2^(order - 0.5)
        # The 3.5PN term is small for equal masses without spins, so leave out the 3PN one too.
        @test abs(difference(0.05, source, 5)) > 100 * abs(fine)
    end
end

@testitem "TaylorF2: amplitude orders" setup = [Common] begin
    f = 20.0:0.25:400.0
    params = (
        mass_1 = 2.0,
        mass_2 = 1.4,
        chi_1 = 0.5,
        chi_2 = -0.2,
        luminosity_distance = 100.0,
        theta_jn = 0.7,
        phase = 0.4,
    )
    wave(; kwargs...) = amplitude_phase(f, params, TaylorF2(; kwargs...))
    leading = wave()
    @test leading == wave(; pn_amplitude_order = 0)
    @test leading.amplitude ≈ leading.amplitude[1] .* (f ./ f[1]).^(-7 / 6)
    @test wave(; pn_amplitude_order = -1) == wave(; pn_amplitude_order = 8)
    for order in 2:8
        corrected = wave(; pn_amplitude_order = order)
        @test corrected.phase == leading.phase
        lower = wave(; pn_amplitude_order = order == 2 ? 0 : order - 1)
        @test corrected.amplitude != lower.amplitude
        @test corrected.amplitude ≈ leading.amplitude rtol = 0.1
        # Nothing starts below the minimum frequency.
        low = amplitude_phase(
            10.0:0.25:40.0,
            params,
            TaylorF2(; pn_amplitude_order = order),
        )
        @test all(iszero, low.amplitude[10.0:0.25:40.0 .< 20])
    end
    plain = merge(params, (chi_1 = 0.0, chi_2 = 0.0))
    @test wave(; pn_amplitude_order = 8, pn_spin_order = 0).amplitude ==
        amplitude_phase(f, plain, TaylorF2(; pn_amplitude_order = 8)).amplitude
    for order in (-2, 1, 9)
        @test_throws ArgumentError TaylorF2(; pn_amplitude_order = order)
    end
end
