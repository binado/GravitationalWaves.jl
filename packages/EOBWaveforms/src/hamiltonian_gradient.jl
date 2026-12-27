# The gradient of the Hamiltonian is most of the work in the equations of motion, so Symbolics writes it
# out, with common subexpressions evaluated once. This runs while the package is precompiled.
function gradient_expression()
    q = Symbolics.variables(:q, 1:3)
    parameters = Symbolics.variables(:p, 1:fieldcount(AlignedHamiltonian))
    H = AlignedHamiltonian(parameters...)
    dH = SVector{3}(Symbolics.gradient(H(q...), q))
    return first(Symbolics.build_function(dH, q, parameters; cse = true))
end
macro gradient_kernel()
    return gradient_expression()
end
const GRADIENT_KERNEL = @gradient_kernel

# (dH/dr, dH/dpr, dH/dL) at `q = (r, pr, L)`.
function hamiltonian_gradient(H::AlignedHamiltonian, q::SVector{3})
    return GRADIENT_KERNEL(
        q,
        ntuple(i -> getfield(H, i), Val(fieldcount(AlignedHamiltonian))),
    )
end

# The orbital frequency is dH/dL. The circular one is taken at the same r and L with pr = 0.
orbital_frequency(H::AlignedHamiltonian, r, pr, L) = hamiltonian_gradient(
    H,
    SVector(r, pr, L),
)[3]
circular_frequency(H::AlignedHamiltonian, r, L) = orbital_frequency(H, r, zero(r), L)

# Rate of change of the gradient as `q` moves with velocity `dq`.
struct GradientAlong{T, Q, V}
    H::AlignedHamiltonian{T}
    q::Q
    dq::V
end
(g::GradientAlong)(s) = hamiltonian_gradient(g.H, g.q + s * g.dq)
gradient_rate(H::AlignedHamiltonian, q, dq) = derivative(
    ORBIT,
    GradientAlong(H, q, dq),
    0.0,
)
