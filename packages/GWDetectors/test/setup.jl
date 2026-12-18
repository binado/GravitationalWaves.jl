# fatou-ignore-file unused-import: imports serve @testitem scopes via the Common snippet
using TestItems

# Evaluated afresh in each test item, including mutable fixtures and dummy types.
@testsnippet Common begin
    using Test
    using GWSeries
    using GWSeries: check_data
    using GWDetectors
    using ForwardDiff
    using LinearAlgebra
end
