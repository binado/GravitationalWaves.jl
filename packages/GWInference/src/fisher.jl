struct WhitenedSignal{P, M, T, N}
    model::M
    θ::T
    metric::N
end

function (s::WhitenedSignal{P})(x) where {P}
    θ = merge(s.θ, NamedTuple{P}(Tuple(x)))
    h = vec(whiten(s.model(θ), s.metric))
    return vcat(real.(h), imag.(h))
end

"""
    fisher(model, θ, metric; parameters=keys(θ), backend=AutoForwardDiff())
    fisher(ℓ::GaussianLikelihood, θ; kwargs...)

Expected Fisher information for real scalar fields of a named tuple, in the
order given by the tuple of symbols `parameters`. Other fields are held fixed.
The backend must support real Jacobians via DifferentiationInterface. This
materializes the whitened signal Jacobian and uses neither data nor priors.
"""
function fisher(model, θ::NamedTuple, metric::NoiseMetric; parameters = keys(θ), backend = AutoForwardDiff())
    x = collect(promote(values(NamedTuple{parameters}(θ))...))
    s = WhitenedSignal{parameters, typeof(model), typeof(θ), typeof(metric)}(model, θ, metric)
    J = jacobian(s, backend, x)
    # Stacking real and imaginary parts takes the real part of the Hermitian product.
    return Symmetric((4 * metric.df) .* (J' * J))
end

fisher(ℓ::GaussianLikelihood, θ; kwargs...) = fisher(ℓ.model, θ, ℓ.metric; kwargs...)
