# fatou-ignore-file unused-import: imports serve @testitem scopes via the Common snippet
using TestItems

# Evaluated afresh in each test item.
@testsnippet Common begin
    using Test
    using GWSourceParameters
    using GWSourceParameters:
        masses_from_total,
        masses_from_chirp,
        total_from_chirp,
        symmetric_from_chirp,
        ratio_from_symmetric,
        ratio_from_m1,
        ratio_from_m2,
        chirp_and_ratio,
        total_and_ratio
end
