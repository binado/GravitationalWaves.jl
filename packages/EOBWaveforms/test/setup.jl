using TestItems

# Evaluated afresh in each test item.
@testsnippet Common begin
    using Test
    using AbstractWaveforms
    using EOBWaveforms
    # fatou-ignore unused-import: registers the FFT backend used below
    using FFTW: FFTW

    const PARAMS = (
        mass_1 = 40.0,
        mass_2 = 25.0,
        chi_1 = 0.3,
        chi_2 = -0.15,
        theta_jn = 0.7,
        phase = 0.4,
        luminosity_distance = 500.0,
    )
    const GRID = -0.15:(1 / 4096):0.02
    const GENERATOR = SEOBNRv5HM(fmin = 20.0, fref = 30.0, modes = ((2, 2),))
    # A 4 s segment sampled at 2048 Hz; the band starts above DC and below the minimum frequency.
    const SPECTRAL = 16.0:0.25:1024.0
end

@testsnippet Setup_contract begin
    using AbstractWaveformsTests
    using GWSourceParameters: CBCParameters

    const SOURCE = CBCParameters(PARAMS)
end

@testsnippet Setup_ad begin
    # fatou-ignore unused-import: used by the test items
    using ADTypes: AutoForwardDiff, AutoMooncake
    using AbstractWaveformsTests
    # fatou-ignore unused-import: loads the package extension
    using ChainRulesCore: ChainRulesCore
    # fatou-ignore unused-import: registers the AD backend
    using ForwardDiff: ForwardDiff
    # fatou-ignore unused-import: registers the AD backend
    using Mooncake: Mooncake

    const BBH_IDS = (
        "bbh_equal",
        "bbh_unequal",
        "bbh_aligned",
        "bbh_antialigned",
        "bbh_high_spin",
        "bbh_high_ratio",
    )
    # At the default tolerances the solver's steps add noise to finite differences, up to 1e-4 of the
    # gradient at high spin. Derivatives take other steps than values, and finer nodes keep the
    # interpolation between them from showing that.
    const PRECISE = SEOBNRv5HM(;
        fmin = 20.0,
        fref = 30.0,
        modes = ((2, 2),),
        reltol = 1.0e-12,
        abstol = 1.0e-13,
        refinement = 4,
    )
    binary_parameters(x) = NamedTuple{keys(PARAMS)}(Tuple(x))
end
