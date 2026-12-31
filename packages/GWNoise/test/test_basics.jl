using TestItems

@testitem "Spectral density interpolators" setup = [Common] begin
    curve = InterpolatedPSD([0 2; 2 6; 4 10])
    @test curve.([0, 1, 4]) == [2, 4, 10]
    @test curve.(0:2:4) == [2, 6, 10]
    @test map(c -> c(1), [curve, curve]) == [4, 4]
    @test asd(1, curve) == 2
    @test curve.([-1, 5]; outside = :zero) == [0, 0]
    @test curve.([-1, 0, 1, 4, 5]; outside = :inf) == [Inf, 2, 4, 10, Inf]
    @test asd.([-1, 0, 1, 4, 5], curve; outside = :inf) == [Inf, sqrt(2), 2, sqrt(10), Inf]
    @test asd.([-1, 5], curve; outside = :zero) == [0, 0]
    @test_throws DomainError curve(5)
    @test_throws DomainError asd(-1, curve)
    @test_throws ArgumentError curve(1; outside = :invalid)
    @test_throws ArgumentError InterpolatedPSD([1, 1], [2, 3])
    @test_throws ArgumentError InterpolatedPSD([1, 2], [2, -3])
    asd_curve = InterpolatedPSD(joinpath((@__DIR__), "data", "asd.csv"), ','; kind = :asd)
    @test asd_curve.([1, 2, 3]) == [4, 10, 16]
    @test asd.([1, 3], asd_curve) == [2, 4]
    table = [1 2; 3 4]
    copied = InterpolatedPSD(view(table, :, :))
    table .= 0
    @test copied.frequencies == [1, 3]
    @test copied.values == [2, 4]
    @test_throws ArgumentError InterpolatedPSD(zeros(2, 1))
    @test_throws ArgumentError InterpolatedPSD(zeros(2, 3))
    @test_throws ArgumentError InterpolatedPSD(zeros(0, 2))
    @test_throws ArgumentError InterpolatedPSD([1 2])
    powerlaw = InterpolatedPSD([1, 10, 100], [1, 100, 10000]; interpolation = :loglog)
    @test powerlaw.([2, 20, 50]) ≈ [4, 400, 2500]
    @test_throws ArgumentError InterpolatedPSD([0, 1], [1, 2]; interpolation = :loglog)
end

@testitem "Reading files" setup = [Common] begin
    path = joinpath((@__DIR__), "data", "psd.csv")
    curve = InterpolatedPSD(path, ',')
    @test curve.frequencies == [0, 2, 4]
    @test curve.values == [2, 6, 10]
    open(path) do io
        @test InterpolatedPSD(io, ',').values == curve.values
    end
    loglog = InterpolatedPSD(
        IOBuffer("1,1\n10,100\n100,10000\n"),
        ',';
        interpolation = :loglog,
    )
    @test loglog(2) ≈ 4
    tabs = InterpolatedPSD(IOBuffer("1\t2\n3\t4\n"), '\t')
    @test tabs.([1, 3]) == [2, 4]
    spaces = InterpolatedPSD(IOBuffer("1 2\n3 4\n"), ' ')
    @test spaces.values == [2, 4]
    @test_throws ErrorException InterpolatedPSD(path, ';')
    @test_throws ErrorException InterpolatedPSD(IOBuffer("1  2\n3  4\n"), ' ')
    @test_throws ArgumentError InterpolatedPSD(IOBuffer("1,2,3\n4,5,6\n"), ',')
    @test_throws ErrorException InterpolatedPSD(IOBuffer(""), ',')
    @test_throws ErrorException InterpolatedPSD(IOBuffer("# only a comment\n\n"), ',')
    @test_throws ErrorException InterpolatedPSD(IOBuffer("1,2\n3,abc\n"), ',')
    @test_throws ArgumentError InterpolatedPSD(IOBuffer("1,2\n3,NaN\n"), ',')
    @test_throws ArgumentError InterpolatedPSD(IOBuffer("1,2\n3,-4\n"), ',')
    @test_throws ArgumentError InterpolatedPSD(IOBuffer("1,Inf\n3,4\n"), ','; kind = :asd)
end

@testitem "smoothed PSD curves" begin
    @testset "power laws and constants" begin
        flat = InterpolatedPSD([1, 100], [3, 3])
        @test smooth_psd(flat, 5:10, 1).values ≈ fill(3, 6)
        # The mean of f² over a window of width w is f² + w²/12.
        linear = InterpolatedPSD([0, 100], [0, 100])
        smooth = smooth_psd(linear, [10, 20, 40], [2, 4, 8])
        @test smooth.frequencies == [10, 20, 40]
        @test smooth.values ≈ sqrt.([10, 20, 40].^2 .+ [2, 4, 8].^2 ./ 12)
        loglog = InterpolatedPSD([1, 100], [1, 1.0e-4]; interpolation = :loglog)
        @test smooth_psd(loglog, [10, 20], 0.5)(10) ≈
            sqrt((9.75^-3 - 10.25^-3) / 1.5) rtol = 1.0e-6
    end

    @testset "a narrow line counts wherever it lies in the window" begin
        # Triangular line of half-width 0.01 Hz and height 1000 on a constant floor of 1.
        line(center) = InterpolatedPSD(
            [1, center - 0.01, center, center + 0.01, 50],
            [1, 1, 1001, 1, 1],
        )
        expected = sqrt(1 + 0.02 * 1000 + 0.02 / 3 * 1000^2)
        for center in (9.7, 10.0, 10.3)
            @test smooth_psd(line(center), 9:11, 1).values ≈ [1, expected, 1]
        end
    end

    @testset "coverage and invalid input" begin
        curve = InterpolatedPSD([5, 20], [1, 1])
        smooth = smooth_psd(curve, 4:21, 1)
        @test smooth.frequencies == 6:19
        @test smooth(5; outside = :inf) == Inf
        @test_throws DomainError smooth(5)
        @test_throws ArgumentError smooth_psd(curve, 1:3, 1)
        @test_throws ArgumentError smooth_psd(curve, 6:8, 0)
        @test_throws ArgumentError smooth_psd(curve, 6:8, NaN)
        @test_throws DimensionMismatch smooth_psd(curve, 6:8, [1, 2])
    end

    @testset "bundled curve against a fine grid" begin
        curve = InterpolatedPSD(:ET_COBA_10km)
        bins = 5.0:1.0:200.0
        smooth = smooth_psd(curve, bins, 1.0)
        offsets = ((1:20_000) .- 0.5) ./ 20_000 .- 0.5
        reference = [sqrt(sum(abs2, curve.(f .+ offsets)) / 20_000) for f in bins]
        @test smooth.values ≈ reference rtol = 1.0e-5
        @test smooth(166.0) > 100 * curve(166.0)
    end
end
