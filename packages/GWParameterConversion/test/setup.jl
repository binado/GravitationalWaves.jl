# fatou-ignore-file unused-import: imports serve @testitem scopes via the Common snippet
using TestItems

# Evaluated afresh in each test item.
@testsnippet Common begin
    using Test
    using GWParameterConversion
    using GWParameterConversion:
        total_mass_and_mass_ratio_to_component_masses,
        chirp_mass_and_mass_ratio_to_component_masses,
        chirp_mass_and_mass_ratio_to_total_mass,
        chirp_mass_and_total_mass_to_symmetric_mass_ratio,
        symmetric_mass_ratio_to_mass_ratio,
        mass_1_and_chirp_mass_to_mass_ratio,
        mass_2_and_chirp_mass_to_mass_ratio,
        component_masses_to_chirp_mass_and_mass_ratio,
        component_masses_to_total_mass_and_mass_ratio
end
