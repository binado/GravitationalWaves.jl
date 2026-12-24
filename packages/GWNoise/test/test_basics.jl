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
