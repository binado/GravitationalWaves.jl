using TestItems

@testitem "waveform AD keeps floating grids fixed for Mooncake" setup = [Common] begin
    using ADTypes: AutoMooncake
    using Mooncake

    struct FloatGridWaveform <: AbstractWaveformGenerator{FrequencyDomain} end
    AbstractWaveforms.spin_support(::FloatGridWaveform) = :aligned
    function AbstractWaveforms.polarizations(
        grid::AbstractRange{<:Real},
        p::NamedTuple,
        ::FloatGridWaveform,
    )
        amplitude = (p.mass_1 + p.mass_2) / p.luminosity_distance
        h = [amplitude * (1 + f / 100) * cis(p.phase + f / 100) for f in grid]
        return hcat(h, h .* 0.5)
    end

    AbstractWaveforms.waveform_parameters(::FloatGridWaveform, p::NamedTuple) = p

    g = FloatGridWaveform()
    cases = applicable_cases(g; ids = ("bbh_unequal",))
    test_waveform_ad(
        g,
        cases;
        grids = (0.0:1.0:8.0, 20.0:1.0:28.0),
        backends = (AutoForwardDiff(), AutoMooncake(; config = nothing)),
    )
end
