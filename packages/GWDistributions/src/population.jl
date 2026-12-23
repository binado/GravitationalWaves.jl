using Distributions
using Random
using StructArrays: StructArray, StructArrays, StructVector

_colnames(name::Symbol, ::UnivariateDistribution) = (name,)
_colnames(name::Symbol, law::MultivariateDistribution) = Tuple(
    Symbol.(name, :_, 1:length(law)),
)
_colnames(name::Symbol, law) = throw(ArgumentError(
    "entry $name must be a univariate or multivariate distribution, got $(typeof(law))",
))

function _colnames(laws::NamedTuple)
    names = Tuple(Iterators.flatten(map(_colnames, keys(laws), values(laws))))
    isempty(names) && throw(ArgumentError("a population needs at least one column"))
    return names
end

_colnames(dist::Distributions.ProductNamedTupleDistribution) = _colnames(dist.dists)

"""
    Population(; name = law, ...)
    Population(entries::NamedTuple)
    Population(dist::Distributions.ProductNamedTupleDistribution)

A population of independent univariate or multivariate laws, one per named entry. It wraps
a `Distributions.ProductNamedTupleDistribution` in the field `dist`.

Samples have flat fields, listed by [`colnames`](@ref). A univariate entry `k` gives the
field `k`, and a `d`-dimensional entry `k` gives `k_1` through `k_d`. Fields follow the
entry order.

- `rand([rng], pop)` draws one event as a `NamedTuple`.
- `rand([rng], pop, n)` draws `n` events as a `StructVector` of `NamedTuple`s.
- `logpdf(pop, x)` scores events.
- `pop[name]` is the law of one entry. `pop[names]`, with a tuple of names, is the
  population of those entries in their original order.
- `merge(a, b)` is the population with the entries of `a`, then those of `b`.
- `keys(pop)` lists the entries, and `length(pop)` counts the scalar coordinates.

An `ArgumentError` is thrown for duplicate fields, an empty population, entries that are
neither univariate nor multivariate, empty or unknown selections, and merges of populations
that share an entry.

# Examples

```julia
pop = Population(;
    source_frame_mass = OrderedUniformSourceMassPair(; low = 1.0, high = 2.5),
    inclination = UniformCosine(),
)
events = rand(pop, 1024)
events.source_frame_mass_1                     # one column
logpdf(pop[(:source_frame_mass,)], events)     # joint mass log densities
```
"""
struct Population{D <: Distributions.ProductNamedTupleDistribution}
    dist::D
    function Population(dist::D) where {D <: Distributions.ProductNamedTupleDistribution}
        names = _colnames(dist)
        allunique(names) || throw(ArgumentError("duplicate sample columns in $names"))
        return new{D}(dist)
    end
end

function Population(entries::NamedTuple)
    # `product_distribution` has no method for empty or unsupported entries.
    _colnames(entries)
    return Population(product_distribution(entries))
end

Population(; entries...) = Population(NamedTuple(entries))

_laws(pop::Population) = pop.dist.dists

"""
    colnames(pop::Population) -> Tuple{Vararg{Symbol}}

Field names of a sample of `pop`, in order: `k` for a univariate entry `k`, and `k_1` through
`k_d` for a `d`-dimensional one.
"""
colnames(pop::Population) = _colnames(pop.dist)

Base.keys(pop::Population) = keys(_laws(pop))
Base.length(pop::Population) = length(colnames(pop))
Base.getindex(pop::Population, name::Symbol) = _laws(pop)[name]

function Base.getindex(pop::Population, names::Tuple{Vararg{Symbol}})
    isempty(names) && throw(ArgumentError("select at least one entry"))
    unknown = setdiff(names, keys(pop))
    isempty(unknown) || throw(ArgumentError("unknown entries: $(join(unknown, ", "))"))
    return Population(NamedTuple{filter(in(names), keys(pop))}(_laws(pop)))
end

function Base.merge(a::Population, b::Population)
    shared = intersect(keys(a), keys(b))
    isempty(shared) ||
        throw(ArgumentError("populations share entries: $(join(shared, ", "))"))
    return Population(merge(_laws(a), _laws(b)))
end

_block_columns(block::AbstractVector) = (block,)
_block_columns(block::AbstractMatrix) = Tuple(collect.(eachrow(block)))

# Batch of events from one block per entry, in entry order. A block is a vector of `n` draws
# or a `length(law) × n` matrix.
function _batch(pop::Population, blocks)
    columns = Tuple(Iterators.flatten(map(_block_columns, blocks)))
    return StructArray(NamedTuple{colnames(pop)}(columns))
end

"""
    rand([rng], pop::Population, n::Integer) -> StructVector

Draw `n` independent events from `pop` as a `StructVector` of `NamedTuple`s with the fields
[`colnames(pop)`](@ref colnames). Entries are drawn in declaration order. A negative `n`
throws an `ArgumentError`.
"""
function Random.rand(rng::AbstractRNG, pop::Population, n::Integer)
    n >= 0 || throw(ArgumentError("n must be nonnegative, got $n"))
    return _batch(pop, [rand(rng, law, Int(n)) for law in values(_laws(pop))])
end

Random.rand(pop::Population, n::Integer) = rand(Random.default_rng(), pop, n)

"""
    rand([rng], pop::Population) -> NamedTuple

Draw one event from `pop`. It equals `only(rand(rng, pop, 1))` for the same RNG state.
"""
Random.rand(rng::AbstractRNG, pop::Population) = only(rand(rng, pop, 1))
Random.rand(pop::Population) = rand(Random.default_rng(), pop)

function _select_columns(pop::Population, fields::NamedTuple)
    names = colnames(pop)
    absent = setdiff(names, keys(fields))
    isempty(absent) || throw(ArgumentError("missing fields: $(join(absent, ", "))"))
    return NamedTuple{names}(fields)
end

_entry_logpdf(name::Symbol, law::UnivariateDistribution, columns::NamedTuple) = logpdf.(
    Ref(law),
    columns[name],
)
function _entry_logpdf(name::Symbol, law::MultivariateDistribution, columns::NamedTuple)
    points = stack(values(columns[_colnames(name, law)]); dims = 1)
    scores = logpdf(law, points)
    # Distributions returns a `Vector{Any}` for an empty batch of a product of mixed law
    # types. Score one dummy point to get the element type of a non-empty batch.
    isempty(scores) &&
        !isconcretetype(eltype(scores)) &&
        isconcretetype(eltype(points)) || return scores
    return typeof(logpdf(law, zeros(eltype(points), length(law))))[]
end

"""
    logpdf(pop::Population, events::StructVector{<:NamedTuple}) -> Vector
    logpdf(pop::Population, columns::NamedTuple) -> Vector
    logpdf(pop::Population, event::NamedTuple) -> Real

Log density of each event under `pop`, in event order. Events can be a `StructVector`, as
returned by `rand(pop, n)`, or a `NamedTuple` of vectors. A `NamedTuple` of numbers is one
event and gives a number.

Each law is scored once per event, a joint law with its joint density. Fields that `pop`
does not have are ignored, so `logpdf(pop[names], events)` scores some of the entries. An
`ArgumentError` is thrown when a field of `pop` is missing.
"""
function Distributions.logpdf(
    pop::Population,
    events::StructVector{<:NamedTuple, <:NamedTuple},
)
    columns = _select_columns(pop, StructArrays.components(events))
    laws = _laws(pop)
    return sum(_entry_logpdf.(keys(laws), values(laws), Ref(columns)))
end

Distributions.logpdf(pop::Population, x::NamedTuple) = _logpdf_fields(
    pop,
    _select_columns(pop, x),
)

_logpdf_fields(
    pop::Population,
    columns::NamedTuple{<:Any, <:Tuple{AbstractVector, Vararg{AbstractVector}}},
) = logpdf(pop, StructArray(columns))
_logpdf_fields(
    pop::Population,
    event::NamedTuple{<:Any, <:Tuple{Real, Vararg{Real}}},
) = only(logpdf(pop, StructArray(map(vcat, event))))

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
