using TestItems

@testsnippet Setup_validation begin
    using ForwardDiff
    using ForwardDiff: Dual
    using GWSourceParameters: require

    const VALID = (;
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 400.0,
        theta_jn = 0.3,
        phase = 1.0,
    )
    const NONFINITE = (NaN, Inf, -Inf)

    # The error must be an `ArgumentError` whose message names the field.
    function names_field(field, f, args...; kwargs...)
        err = try
            f(args...; kwargs...)
            nothing
        catch e
            e
        end
        return err isa ArgumentError && occursin("`$field`", err.msg)
    end

    positional(p) = CBCParameters(values(p)..., AlignedSpins(0.0, 0.0))
    keyword(p) = CBCParameters(; p...)

    # Invalid values for each component field.
    const INVALID = (;
        chi_1 = (NONFINITE..., 1.1, -1.1, nextfloat(1.0)),
        chi_2 = (NONFINITE..., 1.1, -1.1, prevfloat(-1.0)),
        a_1 = (NONFINITE..., -0.1, 1.1, nextfloat(1.0)),
        a_2 = (NONFINITE..., prevfloat(0.0), 1.1),
        tilt_1 = NONFINITE,
        tilt_2 = NONFINITE,
        phi_12 = NONFINITE,
        phi_jl = NONFINITE,
        lambda_1 = (NONFINITE..., -1.0),
        lambda_2 = (NONFINITE..., prevfloat(0.0)),
        eccentricity = (NONFINITE..., -0.1, 1.0, 1.5),
    )
end

@testitem "require" setup = [Common, Setup_validation] begin
    @test require(true, "unused") === nothing
    @test_throws ArgumentError("message") require(false, "message")
    @test require(true, DomainError, 1.0, "unused") === nothing
    @test_throws DomainError(1.0, "message") require(false, DomainError, 1.0, "message")
    @test !Base.isexported(GWSourceParameters, :require)
    @test Base.ispublic(GWSourceParameters, :require)
end

@testitem "scalar fields are checked on every path" setup = [Common, Setup_validation] begin
    invalid = (;
        mass_1 = (NONFINITE..., 0.0, -36.0),
        mass_2 = (NONFINITE..., 0.0, -29.0, 36.1),
        luminosity_distance = (NONFINITE..., 0.0, -1.0),
        theta_jn = NONFINITE,
        phase = NONFINITE,
    )
    for (field, values) in pairs(invalid), value in values
        p = merge(VALID, NamedTuple{(field,)}((value,)))
        for construct in (
                positional,
                keyword,
                CBCParameters,
                Base.Fix1(CBCParameters, Bilby()),
            )
            @test names_field(field, construct, p)
        end
    end
    # The fully parameterized constructor is checked too.
    T = typeof(positional(VALID))
    @test_throws ArgumentError T(
        1.0,
        2.0,
        1.0,
        0.0,
        0.0,
        AlignedSpins(0.0, 0.0),
        NoTides(),
        QuasiCircular(),
    )
end

@testitem "components are checked on every path" setup = [Common, Setup_validation] begin
    components = (
        (:spins, AlignedSpins, (; chi_1 = 0.0, chi_2 = 0.0)),
        (
            :spins,
            PrecessingSpins,
            (;
                a_1 = 0.1,
                a_2 = 0.1,
                tilt_1 = 0.0,
                tilt_2 = 0.0,
                phi_12 = 0.0,
                phi_jl = 0.0,
            ),
        ),
        (:tides, Tides, (; lambda_1 = 0.0, lambda_2 = 0.0)),
        (:orbit, Eccentric, (; eccentricity = 0.0)),
    )
    p = CBCParameters(VALID)
    replace_component(name, C, args) = CBCParameters(
        p;
        NamedTuple{(name,)}((C(args...),))...,
    )
    for (name, C, valid) in components
        @test replace_component(name, C, valid) isa CBCParameters
        for field in keys(valid), value in INVALID[field]
            θ = merge(valid, NamedTuple{(field,)}((value,)))
            @test names_field(field, C, θ...)
            @test names_field(field, C{Float64}, θ...)
            @test names_field(field, replace_component, name, C, θ)
            sample = merge(VALID, NamedTuple{(field,)}((value,)))
            for construct in (keyword, CBCParameters, Base.Fix1(CBCParameters, Bilby()))
                @test names_field(field, construct, sample)
            end
        end
    end
end

@testitem "boundary values are accepted" setup = [Common, Setup_validation] begin
    @test AlignedSpins(1.0, -1.0) isa AlignedSpins
    @test AlignedSpins(1, -1) isa AlignedSpins{Int}
    @test AlignedSpins(1.0f0, -1.0f0) isa AlignedSpins{Float32}
    @test AlignedSpins(big"1.0", big"-1.0") isa AlignedSpins{BigFloat}
    @test PrecessingSpins(0.0, 1.0, 7.0, -7.0, 10.0, -10.0).tilt_1 == 7.0
    @test Tides(0.0, -0.0) isa Tides
    @test Eccentric(prevfloat(1.0)) isa Eccentric
    @test_throws ArgumentError AlignedSpins(nextfloat(1.0f0), 0.0f0)
end

@testitem "mass coordinates" setup = [Common, Setup_validation] begin
    extrinsic = Base.structdiff(VALID, (; mass_1 = 0, mass_2 = 0))
    for (field, partner) in (
            :chirp_mass => (; mass_ratio = 0.8),
            :total_mass => (; mass_ratio = 0.8),
            :mass_ratio => (; chirp_mass = 28.0),
            :symmetric_mass_ratio => (; total_mass = 60.0),
            :mass_1 => (; chirp_mass = 28.0),
            :mass_2 => (; chirp_mass = 28.0),
            :mass_1_source => (; mass_2_source = 20.0, redshift = 0.1),
        ), value in (NONFINITE..., 0.0, -0.5)
        θ = merge(extrinsic, partner, NamedTuple{(field,)}((value,)))
        @test names_field(field, CBCParameters, θ)
        @test names_field(field, CBCParameters, θ; check_consistency = false)
    end
    @test names_field(
        :symmetric_mass_ratio,
        CBCParameters,
        merge(extrinsic, (; total_mass = 60.0, symmetric_mass_ratio = 0.3)),
    )
    for redshift in (NONFINITE..., -1.0, -2.0)
        θ = merge(extrinsic, (; mass_1_source = 30.0, mass_2_source = 20.0, redshift))
        @test names_field(:redshift, CBCParameters, θ)
    end
    # Unordered masses expressed through other coordinates.
    @test names_field(
        :mass_2,
        CBCParameters,
        merge(extrinsic, (; chirp_mass = 28.0, mass_ratio = 1.25)),
    )
    for chirp in (9.0, 30.0)
        @test names_field(
            :mass_2,
            CBCParameters,
            merge(extrinsic, (; mass_1 = 10.0, chirp_mass = chirp)),
        )
        @test names_field(
            :mass_2,
            CBCParameters,
            merge(
                extrinsic,
                (; mass_1_source = 10.0, chirp_mass_source = chirp, redshift = 0.1),
            ),
        )
    end
end

@testitem "equal-mass tolerance" setup = [Common, Setup_validation] begin
    spins = AlignedSpins(0.0, 0.0)
    for T in (Float32, Float64, BigFloat)
        m = T(30)
        for n in (0, 1, 16)
            mass_2 = m * (1 + n * eps(T))
            p = CBCParameters(m, mass_2, T(400), T(0), T(0), spins)
            @test p.mass_1 == m && p.mass_2 == mass_2
        end
        for mass_2 in (m * (1 + 18 * eps(T)), m * (1 + 100 * eps(T)), 2m)
            @test_throws ArgumentError CBCParameters(m, mass_2, T(400), T(0), T(0), spins)
        end
    end

    # Rounding in the conversion can leave `mass_2` slightly above `mass_1`.
    extrinsic = Base.structdiff(VALID, (; mass_1 = 0, mass_2 = 0))
    solved = map(range(1.0, 100.0; length = 1000)) do m
        θ = merge(extrinsic, (; mass_2 = m, chirp_mass = chirp_mass(m, m)))
        return convert_parameters(θ, (:mass_1, :mass_2)), CBCParameters(θ)
    end
    @test all(p.mass_1 === θ.mass_1 && p.mass_2 === θ.mass_2 for (θ, p) in solved)
    @test any(p.mass_2 > p.mass_1 for (θ, p) in solved)
end

@testitem "derivatives at the physical boundaries" setup = [Common, Setup_validation] begin
    # ForwardDiff breaks comparison ties with the partials: both directions must be accepted.
    for partial in (-1.0, 1.0)
        zero_dual, one_dual = Dual(0.0, partial), Dual(1.0, partial)
        @test AlignedSpins(zero_dual, one_dual).chi_2 === one_dual
        @test AlignedSpins(-one_dual, zero_dual).chi_1 === -one_dual
        z = zero(zero_dual)
        @test PrecessingSpins(zero_dual, one_dual, z, z, z, z).a_1 === zero_dual
        @test Tides(zero_dual, zero_dual).lambda_1 === zero_dual
        @test Eccentric(zero_dual).eccentricity === zero_dual
        # Invalid values stay invalid.
        @test_throws ArgumentError Eccentric(one_dual)
        @test_throws ArgumentError CBCParameters(
            Dual(1.0, 0.0),
            zero_dual,
            400.0,
            0.0,
            0.0,
            AlignedSpins(0.0, 0.0),
        )
        # Zero spins keep the sign of their derivative through both components.
        spins = AlignedSpins(PrecessingSpins(AlignedSpins(zero_dual, zero_dual)))
        @test ForwardDiff.partials(spins.chi_1, 1) == partial
    end

    function components(x)
        p = CBCParameters(
            Bilby(),
            (;
                mass_1 = x[1],
                mass_2 = x[2],
                chi_1 = x[3],
                chi_2 = x[4],
                lambda_1 = x[5],
                eccentricity = x[6],
                luminosity_distance = 400.0,
                theta_jn = 0.3,
                phase = 1.0,
            ),
        )
        return [
            p.mass_1,
            p.mass_2,
            p.spins.chi_1,
            p.spins.chi_2,
            p.tides.lambda_1,
            p.orbit.eccentricity,
        ]
    end
    x = [30.0, 30.0, 0.0, 0.0, 0.0, 0.0]
    @test ForwardDiff.jacobian(components, x) == [i == j for i in 1:6, j in 1:6]

    for names in (
            (:chirp_mass, :mass_ratio),
            (:total_mass, :mass_ratio),
            (:mass_1, :chirp_mass),
            (:mass_2, :chirp_mass),
        )
        equal = (;
            mass_1 = 30.0,
            mass_2 = 30.0,
            chirp_mass = chirp_mass(30.0, 30.0),
            total_mass = 60.0,
            mass_ratio = 1.0,
        )
        function masses(x)
            θ = merge(
                NamedTuple{names}(Tuple(x)),
                (; luminosity_distance = 400.0, theta_jn = 0.3, phase = 1.0),
            )
            p = CBCParameters(Bilby(), θ)
            return [p.mass_1, p.mass_2]
        end
        @test all(isfinite, ForwardDiff.jacobian(masses, collect(equal[names])))
    end
end
