module FDEnzymeExt

using FrequencyDomainWaveforms: xas_solve
using Enzyme: Active, Const, EnzymeRules
using Enzyme.EnzymeRules: RevConfigWidth, AugmentedReturn, needs_primal

# Differentiate A*x = b implicitly. This also avoids an Enzyme 0.13 LLVM
# assertion differentiating the 5x5 StaticArrays LU with bounds checks on.
const Solve = Const{typeof(xas_solve)}
const Input = Union{Active, Const}

function EnzymeRules.augmented_primal(
        config::RevConfigWidth{1}, ::Solve, ::Type{<:Active}, rows::Input, b::Input,
    )
    x = xas_solve(rows.val, b.val)
    return AugmentedReturn(needs_primal(config) ? x : nothing, nothing, x)
end

function EnzymeRules.reverse(
        ::RevConfigWidth{1}, ::Solve, dx::Active, x::NTuple{N}, rows::Input, b::Input,
    ) where {N}
    # A' * db = dx, dA = -db * x'. The amplitude quartic has constant rows.
    transposed = ntuple(j -> ntuple(i -> rows.val[i][j], Val(N)), Val(N))
    db = xas_solve(transposed, dx.val)
    drows = rows isa Const ? nothing : ntuple(i -> ntuple(j -> -db[i] * x[j], Val(N)), Val(N))
    return drows, b isa Const ? nothing : db
end

end
