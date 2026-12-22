using TestItems

@testsnippet Setup_mass_delay_quantities begin
    using Distributions
    using DynamicQuantities:
        @u_str,
        @us_str,
        DimensionError,
        Quantity,
        RealQuantity,
        dimension,
        uconvert,
        uexpand,
        ustrip
    using ForwardDiff
    using Random

    const _MDQ_MSUN = us"Constants.M_sun"
    const _MDQ_GYR = us"Gyr"

    # Dimensional fields and the remaining keywords of each mass law.
    const _MDQ_PRIMARY = (
        m_break = 35.0,
        μ1 = 10.0,
        σ1 = 2.0,
        μ2 = 35.0,
        σ2 = 6.0,
        m1_low = 5.0,
        δm1 = 4.0,
        m_high = 120.0,
    )
    const _MDQ_PRIMARY_SHAPE = (α1 = 1.5, α2 = 4.0, λ0 = 0.55, λ1 = 0.25)
    const _MDQ_PAIR = merge(_MDQ_PRIMARY, (m2_low = 4.0, δm2 = 3.0))
    const _MDQ_PAIR_SHAPE = merge(_MDQ_PRIMARY_SHAPE, (; βq = 1.2))

    _mdq_primary(fields) = DefaultBBHPrimaryMass(; _MDQ_PRIMARY_SHAPE..., fields...)
    _mdq_pair(fields) = DefaultBBHMassPair(; _MDQ_PAIR_SHAPE..., fields...)
    _mdq_gaussian(fields) = OrderedGaussianMassPair(; fields...)
    _mdq_uniform(fields) = OrderedUniformSourceMassPair(; fields...)
    _mdq_delay(fields) = PowerLawDelay(-0.8, fields.low, fields.high)

    # Evaluation points cover the interior, the tapers and both sides of the support.
    const _MDQ_GROUPS = (
        (
            build = _mdq_primary,
            fields = _MDQ_PRIMARY,
            unit = _MDQ_MSUN,
            other_unit = us"kg",
            interior = 6.0,
            points = (4.0, 6.0, 20.0, 50.0, 130.0),
        ),
        (
            build = _mdq_pair,
            fields = _MDQ_PAIR,
            unit = _MDQ_MSUN,
            other_unit = us"kg",
            interior = (6.0, 5.0),
            points = ((6.0, 5.0), (30.0, 20.0), (30.0, 3.0), (20.0, 30.0), (130.0, 20.0)),
        ),
        (
            build = _mdq_gaussian,
            fields = (mass_mean = 1.33, mass_sigma = 0.09),
            unit = _MDQ_MSUN,
            other_unit = us"kg",
            interior = (1.4, 1.3),
            points = ((1.4, 1.3), (1.6, 1.1), (1.3, 1.4)),
        ),
        (
            build = _mdq_uniform,
            fields = (low = 1.2, high = 2.0),
            unit = _MDQ_MSUN,
            other_unit = us"kg",
            interior = (1.5, 1.3),
            points = ((1.5, 1.3), (1.5, 1.1), (2.1, 1.5), (1.3, 1.5)),
        ),
        (
            build = _mdq_delay,
            fields = (low = 0.02, high = 13.0),
            unit = _MDQ_GYR,
            other_unit = us"Myr",
            interior = 0.1,
            points = (0.01, 0.1, 5.0, 14.0),
        ),
    )

    # Every stored number, looking through nested distributions.
    _mdq_numbers(x::Number) = (x,)
    _mdq_numbers(::Nothing) = ()
    function _mdq_numbers(d)
        names = fieldnames(typeof(d))
        return reduce(
            (acc, n) -> (acc..., _mdq_numbers(getfield(d, n))...),
            names;
            init = (),
        )
    end

    # Quantities in every field, then in every other field only.
    function _mdq_variants(group)
        (; fields, unit, other_unit) = group
        symbolic = map(x -> x * unit, fields)
        expanded = map(uexpand, symbolic)
        other = map(x -> uconvert(other_unit, x), expanded)
        kinds = (;
            symbolic,
            expanded,
            other,
            real_symbolic = map(RealQuantity, symbolic),
            real_expanded = map(RealQuantity, expanded),
            real_other = map(RealQuantity, other),
        )
        odd = keys(fields)[1:2:end]
        even = keys(fields)[2:2:end]
        mixed = (
            merge(fields, symbolic[odd]),
            merge(fields, other[even]),
            merge(symbolic, kinds.real_expanded[odd]),
        )
        return (kinds..., mixed...)
    end
end

@testitem "quantity masses and delays match plain numbers" setup = [
    Common,
    Setup_mass_delay_quantities,
] begin
    for group in _MDQ_GROUPS
        plain = group.build(group.fields)
        for fields in _mdq_variants(group)
            d = group.build(fields)
            @test typeof(d) === typeof(plain)
            numbers = _mdq_numbers(d)
            @test all(x -> x isa Float64, numbers)
            @test all(isapprox.(numbers, _mdq_numbers(plain); rtol = 1.0e-12))
            for x in group.points
                @test insupport(d, x) == insupport(plain, x)
                @test logpdf(d, x) isa Float64
                @test logpdf(d, x) ≈ logpdf(plain, x) rtol = 1.0e-10
            end
            draws = [rand(rng, d) for rng in map(MersenneTwister, 1:10)]
            reference = [rand(rng, plain) for rng in map(MersenneTwister, 1:10)]
            @test all(isapprox.(draws, reference; rtol = 1.0e-10))
        end
        # A quantity already in the internal unit is exact.
        same_unit = group.build(map(x -> x * group.unit, group.fields))
        @test _mdq_numbers(same_unit) == _mdq_numbers(plain)
    end
end

@testitem "support, cdf and quantile with quantity bounds" setup = [
    Common,
    Setup_mass_delay_quantities,
] begin
    for group in (first(_MDQ_GROUPS), last(_MDQ_GROUPS))
        plain = group.build(group.fields)
        for fields in _mdq_variants(group)
            d = group.build(fields)
            @test minimum(d) ≈ minimum(plain)
            @test maximum(d) ≈ maximum(plain)
        end
    end
    delay = last(_MDQ_GROUPS)
    plain = delay.build(delay.fields)
    for fields in _mdq_variants(delay)
        d = delay.build(fields)
        for q in (0.0, 0.1, 0.5, 0.9, 1.0)
            @test quantile(d, q) ≈ quantile(plain, q)
            @test cdf(d, quantile(plain, q)) ≈ q atol = 1.0e-12
        end
    end
end

@testitem "equal mass bounds given as a quantity and a number" setup = [
    Common,
    Setup_mass_delay_quantities,
] begin
    # `uconvert` rounds 3 solar masses down, so it must be skipped for the internal unit.
    @test ustrip(uconvert(_MDQ_MSUN, 3us"Constants.M_sun")) < 3
    for (m1_low, m2_low) in (
            (3us"Constants.M_sun", 3.0),
            (3.0, 3us"Constants.M_sun"),
            (RealQuantity(3us"Constants.M_sun"), 3.0),
            (3.0, RealQuantity(3us"Constants.M_sun")),
        )
        d = _mdq_pair(merge(_MDQ_PAIR, (; m1_low, m2_low)))
        @test d.primary.m1_low === 3.0
        @test d.m2_low === 3.0
    end
    @test_throws ArgumentError _mdq_pair(merge(
        _MDQ_PAIR,
        (m1_low = 3us"Constants.M_sun", m2_low = 3.1),
    ))
end

@testitem "delay bounds in Myr are stored in Gyr" setup = [
    Common,
    Setup_mass_delay_quantities,
] begin
    plain = PowerLawDelay(-1, 0.02, 13)
    d = PowerLawDelay(-1, 20us"Myr", 13)
    @test minimum(d) == minimum(plain) == 0.02
    @test logpdf(d, 1.0) == logpdf(plain, 1.0)
    # The density is per Gyr: for α = -1 it is 1 / (τ log(high / low)).
    @test pdf(d, 1.0) ≈ 1 / log(13 / 0.02)
end

@testitem "masses and delays with the wrong dimensions" setup = [
    Common,
    Setup_mass_delay_quantities,
] begin
    for group in _MDQ_GROUPS, name in keys(group.fields)
        x = group.fields[name]
        wrong = (
            x * us"km",
            x * u"km",
            x * us"km/km",
            x * u"m/m",
            RealQuantity(x * us"km"),
            RealQuantity(x * u"m/m"),
        )
        for value in wrong
            fields = merge(group.fields, NamedTuple{(name,)}((value,)))
            @test_throws DimensionError group.build(fields)
        end
    end
end

@testitem "construction from quantities is inferrable" setup = [
    Common,
    Setup_mass_delay_quantities,
] begin
    for group in _MDQ_GROUPS
        plain = @inferred group.build(group.fields)
        for fields in _mdq_variants(group)
            @test (@inferred group.build(fields)) isa typeof(plain)
        end
    end
    # Integer values give the same result type in every unit.
    for unit in (us"Constants.M_sun", us"kg")
        integers = (low = Quantity(1, dimension(unit)), high = Quantity(2, dimension(unit)))
        @test (@inferred _mdq_uniform(integers)) isa OrderedUniformSourceMassPair{Float64}
    end
end

@testitem "ForwardDiff through quantity masses and delays" setup = [
    Common,
    Setup_mass_delay_quantities,
] begin
    # The dual goes inside a `Quantity`: dual times `RealQuantity` is ambiguous.
    for group in _MDQ_GROUPS
        for name in keys(group.fields)
            x0 = group.fields[name]
            at(value) = logpdf(
                group.build(merge(group.fields, NamedTuple{(name,)}((value,)))),
                group.interior,
            )
            slope = ForwardDiff.derivative(at, x0)
            @test isfinite(slope)
            @test ForwardDiff.derivative(x -> at(x * group.unit), x0) ≈ slope atol = 1.0e-12
            @test ForwardDiff.derivative(x -> at(uexpand(x * group.unit)), x0) ≈
                slope atol = 1.0e-10
        end
    end
end

@testitem "Float32 and Int masses and delays in other units" setup = [
    Common,
    Setup_mass_delay_quantities,
] begin
    in_unit(x, unit) = Quantity(x, dimension(unit))
    solar_mass_kg = ustrip(uexpand(1.0us"Constants.M_sun"))

    for (low, high) in ((20.0f0, 13.0f3), (20, 13_000))
        for wrap in (identity, RealQuantity)
            d = @inferred PowerLawDelay(
                -1.0,
                wrap(in_unit(low, us"Myr")),
                wrap(in_unit(high, us"Myr")),
            )
            @test d isa PowerLawDelay{Float64}
            @test d.low ≈ 0.02 rtol = 1.0e-12
            @test d.high ≈ 13.0 rtol = 1.0e-12
        end
    end

    # 2e30 kg fits in `Float32` but not in `Int64`, so integers use a larger unit.
    for (low, high, unit, unit_kg) in (
            (2.0f30, 4.0f30, us"kg", 1.0),
            (2, 4, us"Constants.M_earth", ustrip(uexpand(1.0us"Constants.M_earth"))),
        )
        for wrap in (identity, RealQuantity)
            d = @inferred _mdq_uniform((
                low = wrap(in_unit(low, unit)),
                high = wrap(in_unit(high, unit)),
            ))
            @test d isa OrderedUniformSourceMassPair{Float64}
            @test d.low ≈ low * unit_kg / solar_mass_kg rtol = 1.0e-12
            @test d.high ≈ high * unit_kg / solar_mass_kg rtol = 1.0e-12
        end
    end
end
