struct WhitenedSignal{P, M, T, N}
    model::M
    θ::T
    metric::N
end

function (s::WhitenedSignal{P})(x) where {P}
    # A tuple whose length is known at compile time keeps reverse-mode Enzyme type-stable.
    θ = merge(s.θ, NamedTuple{P}(ntuple(Base.Fix1(getindex, x), Val(length(P)))))
    strain = s.model(θ)
    # Unchecked, a model with fewer channels than the metric would broadcast against it.
    check_shape(strain, s.metric)
    h = vec(parent(whiten(strain, s.metric)))
    return vcat(real.(h), imag.(h))
end

"""
    fisher(model, θ, metric; parameters=keys(θ), backend=AutoForwardDiff())
    fisher(ℓ::GaussianLikelihood, θ; kwargs...)

Expected Fisher information for real scalar fields of a named tuple, in the
order given by the tuple of symbols `parameters`. The result is a
`DimensionalData.DimArray` over `Symmetric` with `:row` and `:column` dimensions labelled by `parameters`;
`parent` returns the `Symmetric` matrix. Other fields are held fixed.
Integer fields are promoted to floating point. The backend must support real Jacobians via DifferentiationInterface. This
materializes the whitened signal Jacobian and uses neither data nor priors.
"""
function fisher(
    model,
    θ::NamedTuple,
    metric::NoiseMetric;
    parameters = keys(θ),
    backend = AutoForwardDiff(),
)
    isempty(parameters) && throw(ArgumentError("parameters must name at least one field"))
    allunique(parameters) ||
        throw(ArgumentError("parameters must not repeat a field: $parameters"))
    missing_fields = filter(!in(keys(θ)), parameters)
    isempty(missing_fields) || throw(ArgumentError("parameters not in θ: $missing_fields"))
    all(p -> getfield(θ, p) isa Number && !(getfield(θ, p) isa Complex), parameters) ||
        throw(ArgumentError("parameters must be real scalar fields of θ"))
    x = collect(promote(values(NamedTuple{parameters}(θ))...))
    s = WhitenedSignal{parameters, typeof(model), typeof(θ), typeof(metric)}(
        model,
        θ,
        metric,
    )
    J = jacobian(s, backend, x)
    # Stacking real and imaginary parts takes the real part of the Hermitian product.
    Γ = Symmetric((4 * metric.df) .* (J' * J))
    labels = DD.Categorical(collect(parameters); order = DD.Unordered())
    return DD.DimArray(Γ, (DD.Dim{:row}(labels), DD.Dim{:column}(labels)))
end

fisher(ℓ::GaussianLikelihood, θ; kwargs...) = fisher(ℓ.model, θ, ℓ.metric; kwargs...)
