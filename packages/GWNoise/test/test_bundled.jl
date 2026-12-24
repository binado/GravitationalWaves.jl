using TestItems

@testitem "bundled PSDs" setup = [Common] begin
    @test length(available_psds()) == 12
    @test length(unique(available_psds())) == 12
    for name in available_psds()
        @test psd_path(String(name)) == psd_path(name)
        curve = InterpolatedPSD(psd_path(name), ' ')
        bundled = InterpolatedPSD(name)
        @test bundled.frequencies == curve.frequencies
        @test bundled.values == curve.values
        @test InterpolatedPSD(String(name)).values == curve.values
        @test all(>(0), curve.values)
        i = length(curve.frequencies) ÷ 2
        @test curve(curve.frequencies[i]) ≈ curve.values[i]
        @test_throws DomainError curve(last(curve.frequencies) + 1)
    end
    @test_throws ArgumentError psd_path(:unknown)
    @test_throws ArgumentError InterpolatedPSD(:unknown)
    @test_throws ArgumentError InterpolatedPSD("unknown")
    @test_throws ArgumentError psd_path("../geometry.toml")
    curve = InterpolatedPSD(:AplusDesign; kind = :asd, interpolation = :loglog)
    original = InterpolatedPSD(
        psd_path(:AplusDesign),
        ' ';
        kind = :asd,
        interpolation = :loglog,
    )
    @test curve.values == original.values
    @test curve.interpolation == :loglog
end
