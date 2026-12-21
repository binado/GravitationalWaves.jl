using TestItems

@testsnippet Setup_response begin
    using StaticArrays
end

@testitem "response and timing" setup = [Common, Setup_response] begin
    d = Detector((299792458, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1))
    # Fixed-GMST polarization signs; an overhead source at psi=0 has X=-y, Y=-x.
    overhead = antenna_pattern(0, π / 2, 0, 0, d)
    equatorial = antenna_pattern(0, 0, 0, 0, d)
    rotated_equatorial = antenna_pattern(0, 0, π / 4, 0, d)
    rotated_overhead = antenna_pattern(0, π / 2, π / 4, 0, d)
    @test overhead.plus ≈ -1
    @test abs(overhead.cross) < 1.0e-15
    @test equatorial.plus ≈ -0.5
    @test abs(equatorial.cross) < 1.0e-15
    @test abs(rotated_equatorial.plus) < 1.0e-15
    @test rotated_equatorial.cross ≈ 0.5
    @test abs(rotated_overhead.plus) < 1.0e-15
    @test rotated_overhead.cross ≈ 1
    @test time_delay_from_geocenter(0, 0, 0, d) == -1
    @test time_delay_from_geocenter(π, 0, 0, d) == 1
    # Shared Earth-fixed sky basis is orthonormal with unit source direction.
    for (ra, dec, gmst) in ((0.4, -0.8, 2.1), (2.5, 0.3, -1.2), (5.8, 1.4, 0.0))
        basis = GWDetectors._sky_basis(ra, dec, gmst)
        @test basis.e1 isa SVector{3}
        @test basis.e2 isa SVector{3}
        @test basis.direction isa SVector{3}
        for v in (basis.e1, basis.e2, basis.direction)
            @test sum(abs2, v) ≈ 1 atol = 2.0e-15
        end
        @test abs(sum(basis.e1 .* basis.e2)) < 2.0e-15
        @test abs(sum(basis.e1 .* basis.direction)) < 2.0e-15
        @test abs(sum(basis.e2 .* basis.direction)) < 2.0e-15
    end
    swapped = Detector(d.vertex, d.yarm, d.xarm, d.arm_lengths)
    alpha = 0.37
    c2, s2 = cos(2alpha), sin(2alpha)
    for ra in (0.0, 1.1, 6.2), dec in (-1.4, 0.1, 1.5), psi in (-0.5, 0.0, 2.0)
        f = antenna_pattern(ra, dec, psi, 2.5, d)
        period = antenna_pattern(ra, dec, psi + π, 2.5, d)
        exchange = antenna_pattern(ra, dec, psi, 2.5, swapped)
        rotated = antenna_pattern(ra, dec, psi + alpha, 2.5, d)
        @test collect(values(f)) ≈ collect(values(period)) atol = 2.0e-15
        @test collect(values(f)) ≈ -collect(values(exchange)) atol = 2.0e-15
        @test rotated.plus ≈ c2 * f.plus + s2 * f.cross atol = 2.0e-15
        @test rotated.cross ≈ c2 * f.cross - s2 * f.plus atol = 2.0e-15
        @test sum(abs2, values(f)) <= 1 + 1.0e-14
        sky = (; ra, dec, geocent_time = 1126259462.25)
        a, b = detectors.H1, detectors.L1
        @test time_delay(sky, a, b) ≈ -time_delay(sky, b, a)
        @test time_delay(sky, a, b) ≈
            time_delay_from_geocenter(sky, a) -
                time_delay_from_geocenter(sky, b) atol = 1.0e-17
        @test abs(time_delay(sky, a, b)) <= light_travel_time(a, b)
        @test light_travel_time(a, b) == light_travel_time(b, a)
        @test light_travel_time(a, a) == 0
    end
    for t in (Float32(1126259462), Float16(100))
        @test greenwich_mean_sidereal_time(t) == greenwich_mean_sidereal_time(Float64(t))
    end
    t = 1126259462.25
    rate = 2π / 86164.0905
    @test greenwich_mean_sidereal_time(t) > 2π
    @test (greenwich_mean_sidereal_time(t + 0.25) - greenwich_mean_sidereal_time(t)) /
        0.25 ≈
        rate rtol = 1.0e-6
    for leap in GWDetectors.LEAP_SECONDS
        g = greenwich_mean_sidereal_time(leap)
        @test g == greenwich_mean_sidereal_time(leap + 1)
        @test greenwich_mean_sidereal_time(leap - 1) < g
        @test g < greenwich_mean_sidereal_time(leap + 2)
        # Fractional parts of the duplicated civil second also coincide.
        for fraction in (0.25, 0.5, 0.75)
            @test greenwich_mean_sidereal_time(leap + fraction) ==
                greenwich_mean_sidereal_time(leap + 1 + fraction)
        end
    end
    # Unwrapped J2000-relative full turns: J2000 itself, both sides of it, and
    # the supported GPS endpoints.
    j2000 = 630763213.0
    @test floor(greenwich_mean_sidereal_time(j2000) / 2π) == 0
    @test floor(greenwich_mean_sidereal_time(j2000 - 86400.0) / 2π) == -1
    @test floor(greenwich_mean_sidereal_time(j2000 + 86400.0) / 2π) == 1
    @test greenwich_mean_sidereal_time(0.0) < 0
    @test greenwich_mean_sidereal_time(2147483647.0) > 0
end
