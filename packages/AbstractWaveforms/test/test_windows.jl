using TestItems

@testitem "Windows" setup = [Common] begin
    windows = (TophatWindow(), HannWindow(), SineWindow())
    n = 64
    x = (0:(n - 1)) ./ n

    @testset "weights" begin
        @test TophatWindow().(x) == ones(n)
        @test HannWindow().(x) ≈ @. (1 - cos(2π * x)) / 2
        @test SineWindow().(x) ≈ sqrt.(HannWindow().(x))
        @test HannWindow()(0.5) == SineWindow()(0.5) == 1
        for (window, mean_square) in zip(windows, (1, 3 / 8, 1 / 2))
            @test sum(abs2, window.(x)) / n ≈ mean_square
        end
    end

    @testset "support and types" begin
        for window in windows
            @test window(-0.1) == window(1) == window(1.5) == 0
            @test window(0) isa Float64
            @test @inferred(window(0.25f0)) isa Float32
            @test @inferred(window(2.0f0)) isa Float32
        end
    end

    @testset "Planck window" begin
        window = PlanckWindow(0.25, 0.125)
        @test window(0) == window(1) == 0
        @test all(isone, window.(x[0.25 .<= x .<= 0.875]))
        @test window(0.125) ≈ window(1 - 0.0625) ≈ 0.5
        @test issorted(window.(x[x .<= 0.25]))
        @test PlanckWindow(0.25, 0).(x) == PlanckWindow(0.25, 1.0e-9).(x)
        @test PlanckWindow(0, 0).(x) == TophatWindow().(x)
        @test @inferred(PlanckWindow(0.1f0, 0)(0.05f0)) isa Float32
        @test @inferred(PlanckWindow(0.1, 0.1)(2.0f0)) isa Float64
        for widths in ((-0.1, 0.0), (0.0, Inf), (NaN, 0.0))
            @test_throws "finite and nonnegative" PlanckWindow(widths...)
        end
        @test_throws "at most one" PlanckWindow(0.6, 0.5)
    end

    @testset "overlapping copies" begin
        half = x[x .< 0.5]
        overlap(window, power) = @. window(half)^power + window(half + 0.5)^power
        @test overlap(HannWindow(), 1) ≈ ones(n ÷ 2)
        @test overlap(SineWindow(), 2) ≈ ones(n ÷ 2)
        @test overlap(HannWindow(), 2) ≈ @. (3 + cos(4π * half)) / 4
        # Contiguous segments cover each instant once.
        @test TophatWindow().(x .+ 0.5) .+ TophatWindow().(x .- 0.5) == ones(n)
    end
end
