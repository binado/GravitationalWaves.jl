using TestItems

@testitem "bundled PSDs" setup = [Common] begin
    @test length(available_psds()) == 12
    @test length(unique(available_psds())) == 12
    for name in available_psds()
        @test psd_path(String(name)) == psd_path(name)
        curve = TabulatedPSD(psd_path(name), ' ')
        bundled = TabulatedPSD(name)
        @test bundled.frequencies == curve.frequencies
        @test bundled.values == curve.values
        @test TabulatedPSD(String(name)).values == curve.values
        @test all(>(0), curve.values)
        i = length(curve.frequencies) ÷ 2
        @test psd(curve.frequencies[i], curve) ≈ curve.values[i]
        @test_throws DomainError psd(last(curve.frequencies) + 1, curve)
    end
    @test_throws ArgumentError psd_path(:unknown)
    @test_throws ArgumentError TabulatedPSD(:unknown)
    @test_throws ArgumentError TabulatedPSD("unknown")
    @test_throws ArgumentError psd_path("../geometry.toml")
    curve = TabulatedPSD(:AplusDesign; kind = :asd, interpolation = :loglog)
    original = TabulatedPSD(
        psd_path(:AplusDesign),
        ' ';
        kind = :asd,
        interpolation = :loglog,
    )
    @test curve.values == original.values
    @test curve.interpolation == :loglog
end
