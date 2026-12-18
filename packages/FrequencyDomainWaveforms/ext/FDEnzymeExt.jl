module FDEnzymeExt

using FrequencyDomainWaveforms: xas_solve
using Enzyme: Active, Const, EnzymeRules
using Enzyme.EnzymeRules: AugmentedReturn, RevConfigWidth, needs_primal

# Differentiate A*x = b implicitly. This also avoids an Enzyme 0.13 LLVM
# assertion differentiating the 5x5 StaticArrays LU with bounds checks on
# (retest on newer Enzyme releases before removing the rule).
# The rule is reverse mode only, at batch width 1 with an `Active` result.
# Forward mode and wider batches differentiate the StaticArrays LU directly.
const Solve = Const{typeof(xas_solve)}
const Input = Union{Active, Const}

function EnzymeRules.augmented_primal(
    config::RevConfigWidth{1},
    ::Solve,
    ::Type{<:Active},
    rows::Input,
    b::Input,
)
    x = xas_solve(rows.val, b.val)
    return AugmentedReturn(needs_primal(config) ? x : nothing, nothing, x)
end

function EnzymeRules.reverse(
    ::RevConfigWidth{1},
    ::Solve,
    dx::Active,
    x::NTuple{N},
    rows::Input,
    b::Input,
) where {N}
    # A' * db = dx, dA = -db * x'. `rows` may be `Const` (for example the
    # reciprocal-amplitude quartic) while `b` is active, or vice versa.
    transposed = ntuple(j -> ntuple(i -> rows.val[i][j], Val(N)), Val(N))
    db = xas_solve(transposed, dx.val)
    drows = rows isa Const ?
        nothing :
        ntuple(i -> ntuple(j -> -db[i] * x[j], Val(N)), Val(N))
    return drows, b isa Const ? nothing : db
end

end
