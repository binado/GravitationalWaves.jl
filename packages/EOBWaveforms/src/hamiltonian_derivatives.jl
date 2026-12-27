# Derivatives of the Hamiltonian in `q = (r, pr, L)`. They are most of the work in the equations of
# motion, so Symbolics writes them out, with common subexpressions evaluated once. This runs while the
# package is precompiled.
function derivative_expressions()
    q = Symbolics.variables(:q, 1:3)
    dq = Symbolics.variables(:dq, 1:3)
    parameters = Symbolics.variables(:p, 1:fieldcount(AlignedHamiltonian))
    dH = Symbolics.gradient(AlignedHamiltonian(parameters...)(q...), q)
    rate = Symbolics.jacobian(dH, q) * dq
    kernel(y, arguments...) = first(Symbolics.build_function(
        SVector{3}(y),
        arguments...,
        parameters;
        cse = true,
    ))
    return Expr(:tuple, kernel(dH, q), kernel(rate, q, dq))
end
macro derivative_kernels()
    return derivative_expressions()
end
const GRADIENT_KERNEL, GRADIENT_RATE_KERNEL = @derivative_kernels

function field_values(H::AlignedHamiltonian)
    return ntuple(i -> getfield(H, i), Val(fieldcount(AlignedHamiltonian)))
end

# (dH/dr, dH/dpr, dH/dL) at `q`.
hamiltonian_gradient(H::AlignedHamiltonian, q::SVector{3}) = GRADIENT_KERNEL(
    q,
    field_values(H),
)

# Rate of change of the gradient as `q` moves with velocity `dq`.
function gradient_rate(H::AlignedHamiltonian, q::SVector{3}, dq::SVector{3})
    return GRADIENT_RATE_KERNEL(q, dq, field_values(H))
end

# The orbital frequency is dH/dL. The circular one is taken at the same r and L with pr = 0.
function orbital_frequency(H::AlignedHamiltonian, r, pr, L)
    return hamiltonian_gradient(H, SVector(r, pr, L))[3]
end
circular_frequency(H::AlignedHamiltonian, r, L) = orbital_frequency(H, r, zero(r), L)
