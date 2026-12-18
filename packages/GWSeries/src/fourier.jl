function check_fourier_domain(s::TimeSeries)
    nsamples(s) >= 2 || throw(ArgumentError("FFT needs at least two time samples"))
    return nothing
end
function check_fourier_domain(s::FrequencySeries; nsamples::Integer)
    inverse_length(s, nsamples)
    iszero(minimum_frequency(s)) ||
        throw(ArgumentError("inverse real FFT needs DC; use pad to restore missing bins"))
    nsamples >= 2 && size(s, 1) == nsamples ÷ 2 + 1 ||
        throw(ArgumentError(
            "inverse real FFT needs N÷2+1 bins; use pad to restore missing bins",
        ))
    return nothing
end

# AbstractFFTs only defines the interface; without a backend its generic fallbacks recurse
# (a StackOverflowError for rfft) or raise an unhelpful MethodError. Detect that on the host.
function backend_loaded(f, types::Type{<:Tuple})
    hasmethod(f, types) || return false
    return parentmodule(which(f, types)) !== AbstractFFTs
end
function require_backend(a::AbstractArray, inverse::Bool)
    loaded = if inverse
        backend_loaded(AbstractFFTs.plan_brfft, Tuple{typeof(a), Int, Int})
    else
        backend_loaded(AbstractFFTs.plan_rfft, Tuple{typeof(a), Int})
    end
    loaded ||
        throw(ArgumentError(
            "no AbstractFFTs backend is loaded for $(typeof(a)); load one, for example `using FFTW` for CPU arrays",
        ))
    return nothing
end

fft_dim_query(d) = d
fft_dim_query(::Val{D}) where {D} = fft_dim_query(D)
fft_dim_query(::Type{Val{D}}) where {D} = fft_dim_query(D)
fft_dim_query(d::Union{Tuple, AbstractVector}) = map(fft_dim_query, Tuple(d))

function transform_dims(s::AbstractSeries, dims)
    normalized = dimnum(s, fft_dim_query(dims))
    (normalized == 1 || normalized == (1,)) ||
        throw(ArgumentError("series FFTs transform only the sample dimension (1)"))
    return 1
end

function fourier_metadata(s::TimeSeries)
    return (;
        start_time = start_time(s),
        reference_time = reference_time(s),
        frequency_spacing = inv(fft_period(s)),
        minimum_frequency = zero(sampling_interval(s)),
        channel_metadata(s)...,
        time_samples = nsamples(s),
    )
end

# The recorded length fixes the even/odd ambiguity of the inverse (N and N+1 can share a bin count).
function inverse_length(s::FrequencySeries, n)
    known = time_samples(s)
    n === nothing &&
        known === nothing &&
        throw(ArgumentError("the original time length is not recorded; pass it explicitly"))
    n === nothing && return known
    known === nothing ||
        known == n ||
        throw(ArgumentError(
            "requested time length $n differs from the recorded length $known",
        ))
    return Int(n)
end
function inverse_metadata(s::FrequencySeries, n)
    return (;
        start_time = start_time(s),
        reference_time = reference_time(s),
        sampling_interval = inv(n * frequency_spacing(s)),
        channel_metadata(s)...,
    )
end

# Array boundary for optional AD extensions. Metadata stays outside the primitive.
function physical_rfft(a::AbstractVecOrMat{<:Real}, dt::Real)
    require_backend(a, false)
    return AbstractFFTs.rfft(a, 1) .* dt
end
function physical_irfft(a::AbstractVecOrMat{<:Complex}, n::Integer, scale::Real)
    require_backend(a, true)
    samples = AbstractFFTs.irfft(a, n, 1)
    samples .*= scale
    return samples
end

# Plan scales follow the storage precision, so a Float32 plan does not widen to Float64 and
# narrow again on every application. Other metadata types (dual numbers) pass through.
scale_like(a, x) = x isa AbstractFloat ? convert(float(real(eltype(a))), x) : x

"""
Physical `dt * rfft` along the samples: the discrete Fourier transform scaled by the sampling
interval, so spectra carry units of amplitude per Hz. The loaded AbstractFFTs backend owns execution.
"""
function AbstractFFTs.rfft(s::TimeSeries{<:Real}, dims = 1)
    transform_dims(s, dims)
    check_fourier_domain(s)
    a = physical_rfft(parent(s), sampling_interval(s))
    return FrequencySeries(a, fourier_metadata(s), Validated())
end
AbstractFFTs.rfft(s::TimeSeries, dims = 1) = throw(ArgumentError(
    "wrapped forward transforms require real samples",
))

"""
Physical `n*df * irfft`: the inverse transform (with its `1/n` normalisation) scaled by `n` times the
frequency spacing, the inverse of [`rfft`](@ref) on a series. `n` defaults to the recorded time length.
"""
AbstractFFTs.irfft(s::FrequencySeries) = AbstractFFTs.irfft(s, inverse_length(s, nothing))
function AbstractFFTs.irfft(s::FrequencySeries, n::Integer, dims = 1)
    transform_dims(s, dims)
    check_fourier_domain(s; nsamples = n)
    a = physical_irfft(complex.(parent(s)), n, n * frequency_spacing(s))
    return TimeSeries(a, inverse_metadata(s, n), Validated())
end
# DimensionalData's AbstractFFTs methods apply an absolute-epoch phase and drop the series
# metadata. Where DD defines a method, the rejections below mirror its fixed arities, since a
# `Vararg` method would be ambiguous with it rather than more specific.
const TWO_SIDED = "use parent(series) for complex or two-sided transforms"
AbstractFFTs.rfft(s::FrequencySeries, dims = 1) = throw(ArgumentError(
    "the series is already a spectrum; use irfft or to_timedomain",
))
AbstractFFTs.irfft(s::TimeSeries, n::Integer, dims = 1) = throw(ArgumentError(
    "the series is in the time domain; use rfft or to_frequencydomain",
))
for f in (:fft, :ifft, :plan_fft, :plan_ifft)
    @eval AbstractFFTs.$f(s::AbstractSeries, dims = 1; kwargs...) = throw(ArgumentError(
        TWO_SIDED,
    ))
end
# DD defines none of these, so any arity is rejected.
for f in (:bfft, :plan_bfft)
    @eval AbstractFFTs.$f(s::AbstractSeries, args...; kwargs...) = throw(ArgumentError(
        TWO_SIDED,
    ))
end
for f in (:fft!, :ifft!, :bfft!, :plan_fft!, :plan_ifft!, :plan_bfft!)
    @eval AbstractFFTs.$f(s::AbstractSeries, args...; kwargs...) = throw(ArgumentError(
        "in-place FFTs cannot change a series type; use plan_rfft/plan_irfft or parent(series)",
    ))
end
for f in (:fftshift, :ifftshift)
    @eval AbstractFFTs.$f(s::AbstractSeries, dims = 1) = throw(ArgumentError(
        "shifting bins changes series coordinates; use parent(series) or the physical FFT methods",
    ))
end

"""Transform a time series with physical normalization (real FFT for real samples)."""
to_frequencydomain(s::TimeSeries{<:Real}) = AbstractFFTs.rfft(s)
to_frequencydomain(s::TimeSeries) = throw(ArgumentError(
    "wrapped forward transforms require real samples",
))
"""Invert a physical one-sided spectrum; `nsamples` is required unless the spectrum records its time length."""
to_timedomain(
    s::FrequencySeries;
    nsamples::Union{Nothing, Integer} = nothing,
) = AbstractFFTs.irfft(s, inverse_length(s, nsamples))

struct Forward end
struct Inverse end

"""
    SeriesFFTPlan <: AbstractFFTs.Plan

Reusable physical real-FFT plan on a series, with private scratch storage; not reentrant.
Build one with `plan_rfft(x)` (time series to spectrum, scaled by `dt`) or
`plan_irfft(h, n)` (spectrum to time series, scaled by `n*df`), apply it with `p * x` or
`mul!(out, p, x)`, and invert it with `inv(p)`. Arguments may be series, which are checked
against the grids the plan was prepared for, or raw arrays of the prepared shape.
`size(p)` is the input and `AbstractFFTs.output_size(p)` the output storage size.
"""
struct SeriesFFTPlan{K <: Union{Forward, Inverse}, T, P, I, W, IM, OM, S} <:
    AbstractFFTs.Plan{T}
    fft::P
    input::I
    work::W
    input_metadata::IM
    output_metadata::OM
    scale::S
end
function SeriesFFTPlan{K}(
    fft::P,
    input::I,
    work::W,
    input_metadata::IM,
    output_metadata::OM,
    scale::S,
) where {K, P, I, W, IM, OM, S}
    return SeriesFFTPlan{K, eltype(input), P, I, W, IM, OM, S}(
        fft,
        input,
        work,
        input_metadata,
        output_metadata,
        scale,
    )
end
grid_metadata(p::SeriesFFTPlan) = p.output_metadata
Base.size(p::SeriesFFTPlan) = size(p.input)
AbstractFFTs.output_size(p::SeriesFFTPlan) = size(p.work)
AbstractFFTs.fftdims(::SeriesFFTPlan) = (1,)
input_type(::SeriesFFTPlan{Forward}) = TimeSeries
input_type(::SeriesFFTPlan{Inverse}) = FrequencySeries
output_type(::SeriesFFTPlan{Forward}) = FrequencySeries
output_type(::SeriesFFTPlan{Inverse}) = TimeSeries
Base.show(io::IO, p::SeriesFFTPlan{K}) where {K} = print(
    io,
    "physical ",
    K === Forward ? "rfft" : "irfft",
    " plan for ",
    size(p),
    " samples",
)

"""
    plan_rfft(x::TimeSeries[, dims = 1]; kwargs...)

Prepare the physical forward transform `dt * rfft`, with the grid of `rfft(x)` as output.
Backend-specific keywords pass to AbstractFFTs. Only the sample dimension is transformed.
"""
function AbstractFFTs.plan_rfft(s::TimeSeries{<:Real}, dims = 1; kwargs...)
    transform_dims(s, dims)
    check_fourier_domain(s)
    input = copy(parent(s))
    require_backend(input, false)
    fft = AbstractFFTs.plan_rfft(input, 1; kwargs...)
    shape = (nsamples(s) ÷ 2 + 1, Base.tail(size(s))...)
    work = similar(input, Complex{real(eltype(input))}, shape)
    return SeriesFFTPlan{Forward}(
        fft,
        input,
        work,
        grid_metadata(s),
        fourier_metadata(s),
        scale_like(input, sampling_interval(s)),
    )
end
AbstractFFTs.plan_rfft(s::TimeSeries, dims = 1; kwargs...) = throw(ArgumentError(
    "wrapped forward transforms require real samples",
))
AbstractFFTs.plan_rfft(s::FrequencySeries, dims = 1; kwargs...) = throw(ArgumentError(
    "the series is already a spectrum; use plan_irfft",
))

"""
    plan_irfft(h::FrequencySeries, n[, dims = 1]; kwargs...)
    plan_irfft(h::FrequencySeries)

Prepare the physical inverse transform `n*df * irfft` to a time series of `n` samples; `n` may be
left out when the spectrum records its time length. The plan does not change `h`.
"""
function AbstractFFTs.plan_irfft(s::FrequencySeries, n::Integer, dims = 1; kwargs...)
    transform_dims(s, dims)
    n = inverse_length(s, n)
    check_fourier_domain(s; nsamples = n)
    input = complex.(parent(s))
    require_backend(input, true)
    fft = AbstractFFTs.plan_irfft(input, n, 1; kwargs...)
    work = similar(input, real(eltype(input)), (n, Base.tail(size(s))...))
    return SeriesFFTPlan{Inverse}(
        fft,
        input,
        work,
        grid_metadata(s),
        inverse_metadata(s, n),
        scale_like(work, n * frequency_spacing(s)),
    )
end
AbstractFFTs.plan_irfft(s::FrequencySeries; kwargs...) = AbstractFFTs.plan_irfft(
    s,
    inverse_length(s, nothing);
    kwargs...,
)
AbstractFFTs.plan_irfft(s::TimeSeries, n::Integer, dims = 1; kwargs...) = throw(
    ArgumentError("the series is in the time domain; use plan_rfft"),
)

"""
    inv(p::SeriesFFTPlan)

The plan of the opposite kind between the same grids: scale `n*df` for the inverse of a forward
plan and `dt` for the inverse of an inverse plan. It reuses the backend plan's own inverse.
"""
function Base.inv(p::SeriesFFTPlan{Forward})
    output = p.output_metadata
    return SeriesFFTPlan{Inverse}(
        inv(p.fft),
        similar(p.work),
        similar(p.input),
        output,
        p.input_metadata,
        scale_like(p.input, size(p.input, 1) * output.frequency_spacing),
    )
end
function Base.inv(p::SeriesFFTPlan{Inverse})
    output = p.output_metadata
    recorded = merge(p.input_metadata, (; time_samples = size(p.work, 1)))
    return SeriesFFTPlan{Forward}(
        inv(p.fft),
        similar(p.work),
        similar(p.input),
        output,
        recorded,
        scale_like(p.work, output.sampling_interval),
    )
end
AbstractFFTs.plan_inv(p::SeriesFFTPlan) = inv(p)

function transform_storage!(
    destination::AbstractArray,
    p::SeriesFFTPlan,
    input::AbstractArray,
)
    Base.mightalias(destination, input) &&
        throw(ArgumentError("transform destination must not alias its input"))
    size(input) == size(p.input) && size(destination) == size(p.work) ||
        throw(DimensionMismatch("transform storage does not match the prepared shapes"))
    copyto!(p.input, input)
    mul!(p.work, p.fft, p.input)
    destination .= p.work .* p.scale
    return destination
end

# The plan's metadata is already validated, so compare grids through the trusted constructor.
function check_plan_series(::Type{S}, s::S, meta, role, shape) where {S <: AbstractSeries}
    # Univariate and matrix series differ in their metadata keys, so compare the rank first.
    ndims(s) == length(shape) ||
        throw(DimensionMismatch(
            "transform $role was prepared for $(length(shape))-dimensional storage, got a series with $(ndims(s)) dimension(s)",
        ))
    check_same_grid(reconstruct(s, parent(s), meta), s)
    return nothing
end
check_plan_series(::Type, s, meta, role, shape) = throw(ArgumentError(
    "series kind does not match transform $role",
))
check_plan_input(p::SeriesFFTPlan, s::AbstractSeries) = check_plan_series(
    input_type(p),
    s,
    p.input_metadata,
    "input",
    size(p.input),
)
check_plan_input(::SeriesFFTPlan, ::AbstractArray) = nothing
check_plan_destination(p::SeriesFFTPlan, s::AbstractSeries) = check_plan_series(
    output_type(p),
    s,
    grid_metadata(p),
    "output",
    size(p.work),
)
check_plan_destination(::SeriesFFTPlan, ::AbstractArray) = nothing
storage(s::AbstractSeries) = parent(s)
storage(a::AbstractArray) = a

"""Apply the plan into `destination`; series arguments are checked against the grids it was prepared for."""
function LinearAlgebra.mul!(
    destination::AbstractArray,
    p::SeriesFFTPlan,
    input::AbstractArray,
)
    check_plan_input(p, input)
    check_plan_destination(p, destination)
    transform_storage!(storage(destination), p, storage(input))
    return destination
end
function Base.:*(p::SeriesFFTPlan, s::AbstractSeries)
    check_plan_input(p, s)
    return output_type(p)(
        transform_storage!(similar(p.work), p, parent(s)),
        grid_metadata(p),
        Validated(),
    )
end
Base.:*(p::SeriesFFTPlan, a::AbstractArray) = transform_storage!(similar(p.work), p, a)
