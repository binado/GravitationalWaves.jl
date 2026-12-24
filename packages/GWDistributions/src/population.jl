using Distributions: NamedTupleVariate
using StructArrays: StructArray, StructArrays, StructVector

const JointLaw{K, S} = Distribution{NamedTupleVariate{K}, S}
_is_product(d) = d isa Distributions.ProductNamedTupleDistribution
colnames(::JointLaw{K}) where {K} = K

_mass_tuple(x) = (x.source_frame_mass_1, x.source_frame_mass_2)
Distributions.logpdf(d::SourceMassPairDistribution, x::NamedTuple) = logpdf(
    d,
    _mass_tuple(x),
)
Distributions.insupport(d::SourceMassPairDistribution, x::NamedTuple) = insupport(
    d,
    _mass_tuple(x),
)

"""
    Named{names}(law)

Assign one column name per coordinate of a multivariate distribution.
For example, `Named{(:x, :y)}(MvNormal(Σ))` draws named pairs.
"""
struct Named{K, S, D <: MultivariateDistribution{S}} <: JointLaw{K, S}
    law::D
    function Named{K}(law::MultivariateDistribution{S}) where {K, S}
        length(K) == length(law) && allunique(K) ||
            throw(ArgumentError("expected one unique name per coordinate"))
        new{K, S, typeof(law)}(law)
    end
end
Base.length(d::Named) = length(d.law)
Base.eltype(d::Named) = eltype(d.law)
function Random.rand(rng::AbstractRNG, d::Named{K}) where {K}
    x = rand(rng, d.law)
    return NamedTuple{K}(ntuple(Base.Fix1(getindex, x), Val(length(K))))
end
Distributions.logpdf(d::Named{K}, x::NamedTuple) where {K} = logpdf(
    d.law,
    collect(values(NamedTuple{K}(x))),
)
Distributions.insupport(d::Named{K}, x::NamedTuple) where {K} = insupport(
    d.law,
    collect(values(NamedTuple{K}(x))),
)

# Distributions.jl has no batch `rand` or `pdf` for a general named-tuple variate.
const _PackageJointLaw = Union{SourceMassPairDistribution, Named}
Random.rand(rng::AbstractRNG, d::_PackageJointLaw, n::Int) = [rand(rng, d) for _ in 1:n]
Distributions.pdf(d::_PackageJointLaw, x::NamedTuple) = exp(logpdf(d, x))

"""
    Population(joint...; name=law, ...)

Combine independent joint laws with named univariate laws. Joint columns come first.
`pop[name]` returns the law generating that column, including the entire joint law
for any of its coordinates. Use a tuple of columns to select a subpopulation in
original order. Each joint law must be selected in full or omitted.
`merge(a,b)` combines populations with disjoint columns, preserving order within
each group of laws.
"""
struct Population{J <: Tuple, U <: NamedTuple}
    joint::J
    scalar::U
    function Population(joint...; kwargs...)
        scalar = NamedTuple(kwargs)
        any(_is_product, joint) &&
            throw(ArgumentError("pass individual laws to Population"))
        joint isa Tuple{Vararg{JointLaw}} &&
            values(scalar) isa Tuple{Vararg{UnivariateDistribution}} ||
            throw(ArgumentError("expected positional joint laws and univariate keywords"))
        pop = new{typeof(joint), typeof(scalar)}(joint, scalar)
        names = colnames(pop)
        isempty(names) && throw(ArgumentError("a population needs at least one column"))
        allunique(names) || throw(ArgumentError("duplicate sample columns in $names"))
        pop
    end
end

"""Return the ordered sample columns, also available as `keys(pop)`."""
colnames(pop::Population) = (_flatten(map(colnames, pop.joint))..., keys(pop.scalar)...)
Base.keys(pop::Population) = colnames(pop)
Base.length(pop::Population) = length(keys(pop))
_laws(pop::Population) = (pop.joint..., values(pop.scalar)...)
function Base.getindex(pop::Population, name::Symbol)
    for law in pop.joint
        name in colnames(law) && return law
    end
    haskey(pop.scalar, name) || throw(KeyError(name))
    pop.scalar[name]
end
function Base.getindex(pop::Population, names::Tuple{Vararg{Symbol}})
    issubset(names, keys(pop)) || throw(ArgumentError("unknown columns in $names"))
    joint = filter(Base.Fix1(_selected, names), pop.joint)
    scalar = NamedTuple{filter(in(names), keys(pop.scalar))}(pop.scalar)
    Population(joint...; scalar...)
end
function _selected(names, law)
    cols = colnames(law)
    isdisjoint(cols, names) && return false
    issubset(cols, names) || throw(ArgumentError("select all columns of $cols"))
    true
end
function Base.merge(a::Population, b::Population)
    isdisjoint(keys(a), keys(b)) || throw(ArgumentError("populations share columns"))
    Population(a.joint..., b.joint...; a.scalar..., b.scalar...)
end

_row(x, i) = x[i, :]
_matrix_columns(names, x) = ntuple(Base.Fix1(_row, x), Val(length(names)))
_draw(rng, n, d::Named) = _matrix_columns(colnames(d), rand(rng, d.law, n))
_draw(rng, n, d::JointLaw) = values(StructArrays.components(StructArray([
    rand(rng, d)
    for _ in 1:n
])))
_draw(rng, n, d::UnivariateDistribution) = (rand(rng, d, n),)
_flatten(::Tuple{}) = ()
_flatten(blocks) = (first(blocks)..., _flatten(Base.tail(blocks))...)
_batch(pop, blocks) = StructArray(NamedTuple{keys(pop)}(_flatten(blocks)))

"""Draw a batch as a StructVector of named events, in column order."""
function Random.rand(rng::AbstractRNG, pop::Population, n::Integer)
    n >= 0 || throw(ArgumentError("n must be nonnegative"))
    laws = _laws(pop)
    _batch(pop, _draw.(Ref(rng), Int(n), laws))
end
Random.rand(pop::Population, n::Integer) = rand(Random.default_rng(), pop, n)
"""Draw one named event using the same stream as a batch of size one."""
Random.rand(rng::AbstractRNG, pop::Population) = only(rand(rng, pop, 1))
Random.rand(pop::Population) = rand(Random.default_rng(), pop)

function _scores(d::JointLaw{K}, columns) where {K}
    rows = StructArray(NamedTuple{K}(columns))
    [logpdf(d, row) for row in rows]
end
_scores(d::Named{K}, columns) where {K} = logpdf(
    d.law,
    stack(values(NamedTuple{K}(columns)); dims = 1),
)
_scores(d::UnivariateDistribution, column) = logpdf.(Ref(d), column)

"""Score one event or a batch (StructVector or named columns), ignoring extra fields."""
Distributions.logpdf(
    pop::Population,
    events::StructVector{<:NamedTuple, <:NamedTuple},
) = logpdf(pop, StructArrays.components(events))
function Distributions.logpdf(pop::Population, x::NamedTuple)
    names = keys(pop)
    issubset(names, keys(x)) ||
        throw(ArgumentError("missing fields: $(setdiff(names, keys(x)))"))
    _logpdf_fields(pop, NamedTuple{names}(x))
end
function _logpdf_fields(
    pop,
    columns::NamedTuple{K, <:Tuple{AbstractVector, Vararg{AbstractVector}}},
) where {K}
    joint = _scores.(pop.joint, Ref(columns))
    scalar = map(_scores, values(pop.scalar), values(NamedTuple{keys(pop.scalar)}(columns)))
    sum((joint..., scalar...))
end
_logpdf_fields(pop, event::NamedTuple{K, <:Tuple{Real, Vararg{Real}}}) where {K} = only(
    _logpdf_fields(pop, map(vcat, event)),
)

"""
    unit_transform(law, U::AbstractMatrix{<:Real}) -> AbstractMatrix

Map points of the unit hypercube to samples of `law`. `U` has `length(law)` rows and one
column per point, and the result has the same size.

The methods for built-in laws are in the package extension that loads with `QuasiMonteCarlo`.
Add a method for a custom joint law to use it in quasi-Monte Carlo sampling of a
[`Population`](@ref):

    GWDistributions.unit_transform(law::MyLaw, U::AbstractMatrix{<:Real}) = ...
"""
function unit_transform end
unit_transform(d::Named, U::AbstractMatrix{<:Real}) = unit_transform(d.law, U)
