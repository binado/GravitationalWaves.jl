using TestItems

@testsnippet Common begin
    using Test
    using AbstractWaveforms
    using AbstractWaveformsTests
    using PythonWaveforms

    const PARAMS = (
        mass_1 = 40.0,
        mass_2 = 25.0,
        chi_1 = 0.3,
        chi_2 = -0.15,
        theta_jn = 0.7,
        phase = 0.4,
        luminosity_distance = 500.0,
    )
    const DT = 1 / 4096
end
