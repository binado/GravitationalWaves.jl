using TestItems

# Evaluated afresh in each test item.
@testsnippet Common begin
    using Test
    using GWDistributions

    # A Madau–Dickinson rate from a tuple that may also hold cosmology parameters.
    _madau(p) = MadauDickinson(; p.γ, p.κ, p.zₚ, R₀ = get(p, :R₀, 1.0))
end
