# Nested forward derivatives with a fixed order. ForwardDiff orders its own tags by a counter that
# starts anew in each session, so nested derivatives with those tags break once they are precompiled.

# Tag of one level of differentiation: a larger `N` is taken further inside.
struct Level{N} end
ForwardDiff.:≺(::Type{Level{M}}, ::Type{Level{N}}) where {M, N} = M < N
# Derivatives requested from outside, by a solver for example, enclose all of these.
ForwardDiff.:≺(::Type{<:ForwardDiff.Tag}, ::Type{<:Level}) = true
ForwardDiff.:≺(::Type{<:Level}, ::Type{<:ForwardDiff.Tag}) = false

# In order of nesting: binary parameters, time or root, second time derivative, motion along the orbit
# and gradient of the Hamiltonian.
const PARAMETERS, OUTER, INNER, ORBIT, GRADIENT = Level{1},
    Level{2},
    Level{3},
    Level{4},
    Level{5}

# Independent variables of an `N`-dimensional derivative at `x`.
function seed(::Type{L}, x::SVector{N, V}) where {L <: Level, N, V <: Real}
    return ntuple(i -> ForwardDiff.Dual{L}(x[i], ntuple(j -> V(i == j), Val(N))), Val(N))
end

partial(::Type{L}, y::Real, i) where {L} = ForwardDiff.partials(L, y, i)

function derivative(::Type{L}, f, x::Real) where {L <: Level}
    return partial.(L, f(only(seed(L, SVector(float(x))))), 1)
end

function gradient(::Type{L}, f, x::SVector{N}) where {L <: Level, N}
    y = f(seed(L, x)...)
    return SVector(ntuple(i -> partial(L, y, i), Val(N)))
end

# The value of a number without its derivatives.
primal(x::Real) = x
primal(x::ForwardDiff.Dual) = primal(ForwardDiff.value(x))
