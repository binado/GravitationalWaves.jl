using TestItems

@testsnippet PrecessingBBH begin
    const binary = (
        mass_1 = 36.0,
        mass_2 = 24.0,
        luminosity_distance = 500.0,
        theta_jn = 1.1,
        phase = 1.3,
        a_1 = 0.6,
        a_2 = 0.4,
        tilt_1 = 0.7,
        tilt_2 = 1.9,
        phi_jl = 2.5,
        phi_12 = 1.1,
    )
    # The intrinsic cutoff in Hz, `factor / M_sec`.
    frequency_cutoff(p, factor = 0.3) = factor /
        ((p.mass_1 + p.mass_2) * FrequencyDomainWaveforms.MTSUN_SI)
end

@testitem "PhenomXP and XPHM polarizations" setup = [Common, PrecessingBBH] begin
    using AbstractWaveformsTests
    f = 0.0:1.0:1024.0
    for G in (IMRPhenomXP, IMRPhenomXPHM)
        @testset "$G" begin
            g = G()
            test_generator_contract(G(; maximum_frequency = 500); params = binary, f)
            @test spin_support(g) == :precessing
            @test is_differentiable(g)
            h = @inferred hphc(f, binary, g)
            @test all(isfinite, h)
            cutoff = frequency_cutoff(binary)
            first_zero = findfirst(>(cutoff), f)
            @test all(iszero, h[first_zero:end, :])
            @test !any(iszero, h[21:(first_zero - 1), 1])
            @test h[21:201, :] == hphc(20.0:1.0:200.0, binary, g)
            buf = fill(complex(NaN, NaN), size(h))
            typed = CBCParameters(binary)
            @test validate_parameters(f, typed, g) === nothing
            @test hphc!(buf, f, typed, g) === buf
            @test buf ≈ h
            # Typed and named parameters, and other mass parameterizations, give the same strain.
            @test hphc(f, typed, g) ≈ h rtol = 1.0e-10
            masses = (; mass_1 = binary.mass_1, mass_2 = binary.mass_2)
            chirp = merge(
                Base.structdiff(binary, masses),
                (; chirp_mass = 28.0, mass_ratio = 0.5),
            )
            @test validate_parameters(f, chirp, g) === nothing
            @test all(isfinite, hphc(f, chirp, g))
        end
    end

    # LALSuite 8.0.2 ChooseFDWaveform, both XHM and XPHM multiband thresholds zero.
    # Complex samples in the inspiral, intermediate and ringdown regions.
    bins = [21, 106, 321, 476]
    xp = [
        -3.8983869424366884 + 1.5838850410429782im 1.4135307891653572 + 3.1994097560441874im
        -0.31271853999159677 - 0.32876804287641246im -0.23067282949192445 +
            0.12444944959790545im
        0.0860627388251211 - 0.11473547363109673im -0.0445580796899455 -
            0.0964249397862259im
        -0.0005273763800840558 + 0.0009483068735287902im 0.00045175940823490186 +
            0.0006664152241726772im
    ]
    xphm = [
        -3.801977053592545 + 1.3609653125424757im 1.2475708688875898 + 3.140279397920683im
        -0.2566665981331849 - 0.30290431567864617im -0.21945335646905675 +
            0.09802891394970318im
        0.08441098414730291 - 0.09485877518525442im -0.04637339167526857 -
            0.08814812824953942im
        -0.03825130142666799 + 0.0029326201430521795im -0.01099247002151857 +
            0.02440054610047511im
    ]
    @test hphc(f, binary, IMRPhenomXP())[bins, :] * 1.0e23 ≈ xp rtol = 1.0e-8
    # The XPHM samples differ from LAL by up to 5e-5 after scaling. LAL interpolates the
    # angles and modes with its own multibanding even when the thresholds are zero.
    @test hphc(f, binary, IMRPhenomXPHM())[bins, :] * 1.0e23 ≈ xphm atol = 5.0e-5
end

@testitem "PhenomXP reference samples from LAL" setup = [Common, PrecessingBBH] begin
    using LinearAlgebra: norm
    # LALSuite 8.0.2 ChooseFDWaveform for IMRPhenomXP at 0, 1, ..., fmax Hz, scaled by 1e23, with
    # minimum_frequency = 20 Hz. One row per sampled bin and one column per polarization.
    # The aligned case uses the 0.33 / M_sec cutoff.
    equal_mass = [
        -1.693376834066618 + 1.310119149628873im 1.0725251590284195 + 1.6036092290325574im
        0.12832314573680825 + 0.36312384025167105im 0.2177558582209966 -
            0.015529214453934556im
        -0.014588180777124156 + 0.005671241352343114im 0.0006238319302909911 +
            0.009309932757534542im
        -1.1986543734349625e-6 - 5.368907776151301e-7im -4.937902916585167e-7 +
            6.747779404777901e-7im
    ]
    high_mass_ratio = [
        -1.30082266149579 + 0.45664579237201214im 0.4617314184734012 + 1.3183146345855108im
        -0.09402923881646488 - 0.05997018218542621im -0.09648491860128103 +
            0.1435548805319848im
        0.0014208221644822425 - 0.056658475017470705im -0.06593648274198344 -
            0.004990048686002575im
        -3.4849672289359123e-6 + 1.9780917463598985e-6im -1.2407776450822805e-6 +
            3.952733347270093e-6im
    ]
    reference_frequency_30 = [
        1.2471261231268833 + 0.9091167958809386im 0.6411045004587067 - 0.7244834226760966im
        0.29464830131926806 + 0.1898133497000237im 0.22420390266646636 -
            0.24407373056469886im
        0.1677785331294933 - 0.07246449403797517im -0.045662575456901736 -
            0.1646095473934464im
        -6.71848457692712e-6 + 1.7111926809377466e-5im 1.4721273047885287e-5 +
            8.406022497932374e-6im
    ]
    aligned_near_extremal = [
        -1.8483004046746636 + 0.003091072752416527im 0.0023800531308968754 +
            1.3906257078574722im
        -0.06611777273363252 - 0.23553217123411935im -0.1772228717680605 +
            0.049748034827785934im
        -5.657816915479003e-5 - 4.201405126172278e-6im -3.161318388082658e-6 +
            4.257228739711123e-5im
        2.0622645418206421e-10 + 7.199172394580882e-12im 5.417616927151157e-12 -
            1.5519374288140867e-10im
    ]
    cases = (
        (equal_mass, merge(binary, (; mass_2 = 36.0)), 50.0, 1024.0, [41, 161, 321, 641]),
        (
            high_mass_ratio,
            merge(
                binary,
                (;
                    mass_1 = 54.0,
                    mass_2 = 6.75,
                    a_1 = 0.9,
                    a_2 = 0.8,
                    tilt_1 = 1.4,
                    tilt_2 = 1.7,
                ),
            ),
            50.0,
            1024.0,
            [41, 161, 321, 641],
        ),
        (reference_frequency_30, binary, 30.0, 1024.0, [41, 161, 321, 641]),
        (
            aligned_near_extremal,
            merge(binary, (; a_1 = 0.995, a_2 = 0.995, tilt_1 = 0.0, tilt_2 = 0.0)),
            50.0,
            1300.0,
            [41, 321, 641, 1051],
        ),
    )
    for (expected, p, fref, fmax, bins) in cases
        f = 0.0:1.0:fmax
        h = hphc(f, p, IMRPhenomXP(; reference_frequency = fref))
        # The equal-mass sample agrees to 1e-8 rather than 1e-10 because LAL's handling of
        # q = 1 amplifies the rounding of the mass round trip.
        @test norm(h[bins, :] * 1.0e23 - expected) / norm(expected) < 1.0e-7
    end

    # The cutoff moves from 0.3 / M_sec to 0.33 / M_sec when the mass-weighted aligned spin exceeds 0.99.
    p = merge(binary, (; a_1 = 0.995, a_2 = 0.995, tilt_1 = 0.0, tilt_2 = 0.0))
    f = 0.0:1.0:1300.0
    h = hphc(f, p, IMRPhenomXP())
    @test !iszero(h[floor(Int, frequency_cutoff(p)) + 20, 1]) # above 0.3 / M_sec
    @test !iszero(h[floor(Int, frequency_cutoff(p, 0.33)) + 1, 1])
    @test all(iszero, h[(floor(Int, frequency_cutoff(p, 0.33)) + 3):end, :])
    below = merge(p, (; a_1 = 0.98, a_2 = 0.98))
    @test all(
        iszero,
        hphc(f, below, IMRPhenomXP())[(floor(Int, frequency_cutoff(below)) + 3):end, :],
    )
end

@testitem "PhenomXP and XPHM validation" setup = [Common, PrecessingBBH] begin
    f = 0.0:1.0:1024.0
    for G in (IMRPhenomXP, IMRPhenomXPHM)
        @testset "$G" begin
            g = G()
            @test validate_parameters(f, binary, g) === nothing
            bad(; kwargs...) = merge(binary, NamedTuple(kwargs))
            @test_throws ArgumentError validate_parameters(f, bad(lambda_1 = 1.0), g)
            @test_throws ArgumentError validate_parameters(f, bad(eccentricity = 0.1), g)
            @test_throws ArgumentError validate_parameters(f, bad(unknown = 1.0), g)
            @test_throws ArgumentError validate_parameters(
                f,
                Base.structdiff(binary, NamedTuple{(:theta_jn,)}(binary)),
                g,
            )
            @test_throws ArgumentError validate_parameters(f, bad(a_1 = 1.2), g)
            @test_throws ArgumentError validate_parameters(
                f,
                bad(mass_1 = 20.0),
                g,
            ) # mass_1 < mass_2
            @test_throws ArgumentError validate_parameters(f, bad(mass_2 = 0.0), g)
            @test_throws ArgumentError validate_parameters(
                f,
                bad(mass_1 = 2.5e4, mass_2 = 24.0),
                g,
            ) # q > 1000
            @test_throws ArgumentError validate_parameters(
                f,
                bad(luminosity_distance = 0.0),
                g,
            )
            @test_throws ArgumentError validate_parameters(
                f,
                bad(luminosity_distance = -1.0),
                g,
            )
            for key in (:mass_1, :a_1, :tilt_1, :theta_jn, :phi_jl)
                @test_throws ArgumentError validate_parameters(
                    f,
                    bad(; NamedTuple{(key,)}((NaN,))...),
                    g,
                )
            end
            @test_throws ArgumentError validate_parameters(f, bad(mass_1 = Inf), g)
            # Grids and bands.
            @test_throws ArgumentError validate_parameters(0.0:1.0:0.0, binary, g)
            @test_throws ArgumentError validate_parameters(0.0:-1.0:-5.0, binary, g)
            @test_throws ArgumentError validate_parameters(-1.0:1.0:10.0, binary, g)
            @test_throws ArgumentError validate_parameters(
                0.0:1.0:10.0,
                binary,
                G(),
            ) # the band is above the grid
            # Typed parameters.
            @test_throws ArgumentError validate_parameters(
                f,
                CBCParameters(CBCParameters(binary); tides = Tides(1.0, 1.0)),
                g,
            )
        end
        @test_throws ArgumentError G(; minimum_frequency = 0.0)
        @test_throws ArgumentError G(; minimum_frequency = NaN)
        @test_throws ArgumentError G(; reference_frequency = -1.0)
        @test_throws ArgumentError G(; maximum_frequency = 10.0)
        @test_throws ArgumentError G(; maximum_frequency = Inf)
    end
end

@testitem "PhenomXP and XPHM limits and grids" setup = [Common, PrecessingBBH] begin
    using LinearAlgebra: norm
    f = 0.0:1.0:1100.0
    # With aligned spins the quadrupole reduces to PhenomXAS. The polarization rotation
    # preserves the combined magnitude of the two polarizations, which is compared here.
    magnitude(h) = sqrt.(abs2.(h[:, 1]) .+ abs2.(h[:, 2]))
    for (tilt_1, tilt_2) in (
            (0.0, 0.0),
            (Float64(π), 0.0),
            (0.0, Float64(π)),
            (Float64(π), Float64(π)),
        )
        p = merge(binary, (; tilt_1, tilt_2))
        aligned = Base.structdiff(p, (; phi_jl = 0.0, phi_12 = 0.0))
        reference = magnitude(hphc(f, aligned, IMRPhenomXAS()))
        @test norm(magnitude(hphc(f, p, IMRPhenomXP())) - reference) / norm(reference) <
            1.0e-4
        @test all(isfinite, hphc(f, p, IMRPhenomXPHM()))
        @test !iszero(hphc(f, p, IMRPhenomXPHM())[300, 1])
    end

    # Degenerate configurations stay finite.
    for p in (
            merge(binary, (; a_1 = 0.0, a_2 = 0.0)),
            merge(binary, (; a_1 = 0.0)),
            merge(binary, (; mass_2 = 36.0)),
            merge(binary, (; mass_2 = 36.0, a_2 = 0.6, tilt_2 = 0.7, phi_12 = 0.0)),
            merge(binary, (; a_1 = 1.0, a_2 = 1.0)),
            merge(binary, (; a_1 = 1.0, a_2 = 1.0, tilt_1 = π / 2, tilt_2 = π / 2)),
            merge(binary, (; mass_1 = 240.0, mass_2 = 0.3)),
            merge(binary, (; theta_jn = 0.0)),
            merge(binary, (; theta_jn = Float64(π))),
        )
        for g in (IMRPhenomXP(), IMRPhenomXPHM())
            @test validate_parameters(f, p, g) === nothing
            h = hphc(f, p, g)
            @test all(isfinite, h)
            @test !iszero(h[100, :])
        end
    end

    # reference_frequency = 0 selects the minimum frequency.
    @test hphc(f, binary, IMRPhenomXP(; reference_frequency = 0.0)) ==
        hphc(f, binary, IMRPhenomXP(; reference_frequency = 20.0))
    @test hphc(f, binary, IMRPhenomXP(; reference_frequency = 30.0)) !=
        hphc(f, binary, IMRPhenomXP(; reference_frequency = 50.0))

    # Grids outside the band give zeros, and so does the region above a lower maximum frequency.
    for G in (IMRPhenomXP, IMRPhenomXPHM)
        @test all(iszero, hphc(0.0:1.0:10.0, binary, G()))
        h = hphc(f, binary, G(; maximum_frequency = 300.0))
        @test all(iszero, h[302:end, :])
        @test !iszero(h[301, 1])
        @test all(iszero, h[1:20, :])
        # Grids with a nonzero start and a fractional step evaluate each frequency directly.
        coarse = hphc(10.0:0.25:300.0, binary, G())
        @test all(isfinite, coarse)
        @test coarse[Int((40.0 - 10.0) / 0.25) + 1, :] == hphc(f, binary, G())[41, :]
    end
end

@testitem "PhenomXP internals" setup = [Common, PrecessingBBH] begin
    using FrequencyDomainWaveforms:
        xp_twist,
        xp_harmonics,
        xhm_mode_index,
        xas_remnant,
        xas_ringdown
    using FrequencyDomainWaveforms: safe_sqrt, safe_acos, safe_asin, safe_atan2

    # Ringdown fits are shared by the aligned remnant and the precessing final spin.
    r = xas_remnant(36.0, 24.0, 0.6, -0.4)
    @test xas_ringdown(r.a, r.Erad) == (r.f_rd, r.fdamp)

    # xp_twist only supports the m = l and m = l - 1 columns.
    Y = xp_harmonics(Val(3), 0.8)
    angles = (0.3, 0.4, 0.5)
    @test_throws ArgumentError xp_twist(Y, 1, angles, 1.0 + 0im)
    @test_throws ArgumentError xp_twist(Y, 0, angles, 1.0 + 0im)
    @test all(isfinite, xp_twist(Y, 3, angles, 1.0 + 0im))
    @test all(isfinite, xp_twist(Y, 2, angles, 1.0 + 0im))
    # Without precession (b = 1, zero angles) the rotation is the identity, and the polarizations
    # are the combinations of the harmonics of order l and -l, for l = 3.
    hp, hc = xp_twist(Y, 3, (0.0, 0.0, 1.0), 1.0 + 0im)
    @test hp ≈ (Y[7] - Y[1]) / 2
    @test hc ≈ im * (-Y[1] - Y[7]) / 2

    # Only the four higher modes are tabulated.
    @test xhm_mode_index.((2, 3, 3, 4), (1, 3, 2, 4)) == (0, 1, 2, 3)
    @test_throws ArgumentError xhm_mode_index(2, 2)
    @test_throws ArgumentError xhm_mode_index(4, 3)

    # The guards agree with the plain functions away from the singular points and
    # return zero values at them.
    for x in (0.3, 2.0, 7.5)
        @test safe_sqrt(x) == sqrt(x)
    end
    for x in (-0.9, 0.0, 0.7)
        @test safe_acos(x) == acos(x)
        @test safe_asin(x) == asin(x)
    end
    @test safe_sqrt(0.0) == 0.0 && safe_sqrt(-1.0) == 0.0
    @test safe_acos(1.0) == 0.0 && safe_acos(2.0) == 0.0 && safe_acos(-1.0) == Float64(π)
    @test safe_asin(1.0) == π / 2 && safe_asin(-1.0) == -π / 2
    @test safe_atan2(0.0, 0.0) == 0.0 && safe_atan2(1.0, 1.0) == atan(1.0, 1.0)
end

@testitem "PhenomXP and XPHM ForwardDiff" setup = [Common, PrecessingBBH] begin
    using ForwardDiff
    f = 20.0:4.0:480.0
    function strain(x, g, p, keys)
        return sum(abs2, hphc(f, merge(p, NamedTuple{keys}(Tuple(x))), g) * 1.0e23)
    end
    function fd(x, i, g, p, keys)
        step = zeros(length(x))
        step[i] = 1.0e-5 * max(abs(x[i]), 1.0)
        return (strain(x + step, g, p, keys) - strain(x - step, g, p, keys)) / 2step[i]
    end

    # Generic precession: every continuous parameter, against central differences.
    keys = (
        :mass_1,
        :mass_2,
        :a_1,
        :a_2,
        :tilt_1,
        :tilt_2,
        :phi_jl,
        :phi_12,
        :theta_jn,
        :luminosity_distance,
    )
    for g in (IMRPhenomXP(), IMRPhenomXPHM())
        x = Float64[binary[k] for k in keys]
        grad = ForwardDiff.gradient(y -> strain(y, g, binary, keys), x)
        @test all(isfinite, grad)
        for i in eachindex(x)
            @test grad[i] ≈ fd(x, i, g, binary, keys) rtol = 1.0e-3 atol = 1.0e-6 *
                abs(strain(x, g, binary, keys))
        end
    end
end

@testitem "PhenomXP and XPHM gradients at singular points" setup = [
    Common,
    PrecessingBBH,
] begin
    using ForwardDiff
    f = 20.0:4.0:480.0
    keys = (
        :mass_1,
        :mass_2,
        :a_1,
        :a_2,
        :tilt_1,
        :tilt_2,
        :phi_jl,
        :phi_12,
        :theta_jn,
        :phase,
        :luminosity_distance,
    )
    function gradient(g, p)
        x = Float64[p[k] for k in keys]
        loss(y) = sum(abs2, hphc(f, merge(p, NamedTuple{keys}(Tuple(y))), g) * 1.0e23)
        return ForwardDiff.gradient(loss, x)
    end
    singular = (
        aligned = merge(binary, (; tilt_1 = 0.0, tilt_2 = 0.0)),
        anti_aligned = merge(binary, (; tilt_1 = Float64(π), tilt_2 = 0.0)),
        zero_spin = merge(binary, (; a_1 = 0.0, a_2 = 0.0)),
        single_spin = merge(binary, (; a_2 = 0.0)),
        equal_mass = merge(binary, (; mass_2 = 36.0)),
        equal_mass_equal_spin = merge(binary, (; mass_2 = 36.0, a_2 = 0.6, tilt_2 = 0.7)),
    )
    for g in (IMRPhenomXP(), IMRPhenomXPHM()), (name, p) in pairs(singular)
        grad = gradient(g, p)
        @test all(isfinite, grad)
        # The strain scales as 1 / distance, so this derivative is known exactly.
        loss = sum(abs2, hphc(f, p, g) * 1.0e23)
        @test grad[end] ≈ -2loss / p.luminosity_distance rtol = 1.0e-8
    end

    # Smooth parameters agree with central differences at the aligned and zero-spin points.
    for g in (IMRPhenomXP(), IMRPhenomXPHM()), name in (:aligned, :zero_spin), (i, key) in (
            (1, :mass_1),
            (2, :mass_2),
            (9, :theta_jn),
        )
        p = singular[name]
        grad = gradient(g, p)
        h = 1.0e-5 * max(abs(p[key]), 1.0)
        loss(v) = sum(abs2, hphc(f, merge(p, NamedTuple{(key,)}((v,))), g) * 1.0e23)
        @test grad[i] ≈ (loss(p[key] + h) - loss(p[key] - h)) / 2h rtol = 1.0e-3
    end

    # Differentiated calls infer concrete types in the dual numbers.
    for g in (IMRPhenomXP(), IMRPhenomXPHM()), key in (:mass_1, :a_1, :tilt_1, :theta_jn)
        p = merge(
            binary,
            NamedTuple{(key,)}((ForwardDiff.Dual(Float64(binary[key]), 1.0),)),
        )
        T = Base.return_types(hphc, (typeof(f), typeof(p), typeof(g)))[1]
        @test isconcretetype(T)
    end
end

@testitem "Precession compared with LAL" tags = [:integration, :reference, :lal] setup = [
    Common,
    PrecessingBBH,
] begin
    using LALWaveforms: LALWaveformGenerator
    using LinearAlgebra
    include("lal_availability.jl")
    if !lal_available()
        if get(ENV, "CI", "") == "true" || (!isempty(ARGS) && only(ARGS) == "reference")
            error(
                "LAL is not configured: set LALWAVEFORMS_LIBDIR before selecting reference tests",
            )
        end
        @warn "Skipping LAL comparisons: set LALWAVEFORMS_LIBDIR to run them"
    else
        f = 0.0:1.0:1300.0
        cases = (
            (binary, 50.0),
            (merge(binary, (; mass_2 = 10.0)), 50.0),
            (
                merge(
                    binary,
                    (;
                        mass_1 = 54.0,
                        mass_2 = 6.75,
                        a_1 = 0.9,
                        a_2 = 0.8,
                        tilt_1 = 1.4,
                        tilt_2 = 1.7,
                    ),
                ),
                50.0,
            ),
            (merge(binary, (; tilt_1 = 0.0, tilt_2 = 0.0)), 50.0),
            (merge(binary, (; tilt_1 = Float64(π), tilt_2 = 0.0)), 50.0),
            (merge(binary, (; a_1 = 0.995, a_2 = 0.995, tilt_1 = 0.0, tilt_2 = 0.0)), 50.0),
            (merge(binary, (; a_1 = 0.0, a_2 = 0.0)), 50.0),
            (merge(binary, (; mass_2 = 36.0)), 50.0),
            (merge(binary, (; theta_jn = 0.3, phi_jl = 5.0)), 30.0),
            (binary, 30.0),
        )
        for G in (IMRPhenomXP, IMRPhenomXPHM), (p, fref) in cases
            g = G(; reference_frequency = fref)
            lal = LALWaveformGenerator(
                approximant(g);
                reference_frequency = fref,
                minimum_frequency = 20.0,
            )
            h = hphc(f, p, g)
            ref = hphc(f, p, lal)
            # LAL interpolates angles and modes in XPHM by default.
            @test norm(h - ref) / norm(ref) < (g isa IMRPhenomXP ? 1.0e-7 : 2.0e-3)
        end
    end
end
