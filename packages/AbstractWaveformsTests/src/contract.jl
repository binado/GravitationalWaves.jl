using Test
using AbstractWaveforms:
    AlignedSpinQuadrupolarWaveformGenerator,
    amplitude_phase,
    amplitude_phase!,
    frequency_bounds,
    polarizations,
    polarizations!

# Every contract evaluates three forms of one binary: the named tuple `params`, the same binary
# as the `source` value the backend accepts (`CBCParameters` for the CBC backends), and the value
# `waveform_parameters` prepares from `params`. All three must give the same samples.

# Check preparation of both raw forms and return the inputs that must match `params`. `other` is
# the same type of generator with one setting changed, so it must reject what `g` prepared.
function test_preparation(g, params, source, other)
    prepared = waveform_parameters(g, params)
    @test waveform_parameters(g, prepared) === prepared
    from_source = waveform_parameters(g, source)
    @test waveform_parameters(g, from_source) === from_source
    @test_throws ArgumentError waveform_parameters(other, prepared)
    @test_throws ArgumentError waveform_parameters(other, from_source)
    return (; source, prepared)
end

# A prepared value holds no grid: it serves another valid grid, and an incompatible grid or
# destination still fails without spoiling it. `expected` is the waveform on the range `x`.
function test_prepared_grids(
    compare,
    expected,
    x::AbstractRange,
    params,
    prepared,
    g;
    kwargs...,
)
    @testset "prepared value on several grids" begin
        shorter = x[begin:(end - 2)]
        @test compare(
            parent(hphc(shorter, prepared, g; kwargs...)),
            parent(hphc(shorter, params, g; kwargs...)),
        )
        uneven = collect(float(x))
        uneven[2] = (uneven[1] + uneven[2]) / 2
        other_domain = domain(g) == FrequencyDomain ?
            TimeGrid(0.0:1.0:4.0) :
            SpectralGrid(0.0:1.0:4.0)
        out = similar(expected)
        for grid in (uneven, other_domain)
            @test_throws ArgumentError hphc(grid, prepared, g; kwargs...)
            @test_throws ArgumentError hphc!(
                similar(expected, length(grid), 2),
                grid,
                prepared,
                g;
                kwargs...,
            )
        end
        if domain(g) == FrequencyDomain
            negative = range(-step(x); step = step(x), length = length(x))
            @test_throws ArgumentError hphc(negative, prepared, g; kwargs...)
            @test_throws ArgumentError hphc!(out, negative, prepared, g; kwargs...)
        end
        @test_throws DimensionMismatch hphc!(out, shorter, prepared, g; kwargs...)
        @test compare(parent(hphc(x, prepared, g; kwargs...)), expected)
    end
    return nothing
end

# Whether the bilby parameters describe spins along the orbital angular momentum.
is_aligned(g, params) = spin_support(g) !== :precessing ||
    (
        is_aligned_spin(get(params, :a_1, 0), get(params, :tilt_1, 0)) &&
            is_aligned_spin(get(params, :a_2, 0), get(params, :tilt_2, 0))
    )
is_aligned_spin(a, tilt) = iszero(a) || iszero(tilt) || tilt ≈ π

"""
    test_generator_contract(g; params, source, other, f)

Shared checks for a frequency-domain generator `g`, evaluated through `hphc` and `hphc!`.

- `params`: a named tuple valid for `g`.
- `source`: the same binary as the source value the backend accepts, such as `CBCParameters`.
  It must give the same samples as `params`, as must the value `waveform_parameters` prepares.
- `other`: a generator of the same type as `g` with one setting changed, such as the reference
  frequency. It must reject values prepared by `g` with an `ArgumentError`.
- `f`: a valid frequency range. The support of `g` must lie inside `f` with some of it strictly
  inside, so the masking can be checked on both sides.

Aligned-spin quadrupole generators are also checked with [`test_amplitude_phase_contract`](@ref).
"""
function test_generator_contract(g; params, source, other, f)
    return @testset "contract: $(sprint(show, g))" begin
        @testset "accessors" begin
            @test approximant(g) isa String
            @test reference_frequency(g) isa Real
            @test minimum_frequency(g) isa Real
            @test maximum_frequency(g) isa Union{Nothing, Real}
            @test spin_support(g) in (:none, :aligned, :precessing)
            @test domain(g) == FrequencyDomain
            @test supports_tides(g) isa Bool
            @test is_differentiable(g) isa Bool
            @test occursin(approximant(g), sprint(show, g))
        end

        if g isa AlignedSpinQuadrupolarWaveformGenerator
            test_amplitude_phase_contract(g; params, source, other, f)
        end

        @testset "output" begin
            h = test_frequency_output(g, params, source, other, f)

            f_min, f_max = frequency_bounds(g, f)
            outside = [!(f_min <= fi <= f_max) for fi in f]
            inside = .!outside
            @test any(outside) && any(inside)
            for x in (h[:, 1], h[:, 2])
                @test all(iszero, x[outside])
                @test any(!iszero, x[inside])
                @test all(isfinite, x)
            end
        end
    end
end

function test_frequency_output(g, params, source, other, f)
    inputs = test_preparation(g, params, source, other)
    h = test_frequency_grid(g, params, inputs, f)
    test_prepared_grids(==, parent(h), f, params, inputs.prepared, g)
    if eltype(f) !== Float32
        f32 = range(Float32(first(f)); step = Float32(step(f)), length = length(f))
        f32_as_f64 = range(
            Float64(first(f32));
            step = Float64(step(f32)),
            length = length(f32),
        )
        h32 = test_frequency_grid(g, params, inputs, f32)
        @test parent(h32) ≈ parent(hphc(f32_as_f64, params, g))
    end
    return h
end

function test_frequency_grid(g, params, inputs, f)
    h = hphc(f, params, g)
    @test domain(g) == FrequencyDomain
    @test h isa FrequencySeries
    @test size(h) == (length(f), 2)
    @test eltype(h) <: Complex
    @test channels(h) == (:plus, :cross)
    @test frequencies(h) == f
    @test eltype(frequencies(h)) === eltype(f)
    @test epoch(h) == 0
    for p in (params, inputs...)
        @test hphc(f, p, g) == h
        @test hphc(collect(f), p, g) ≈ h
        test_polarizations(parent(h), f, p, g)
        test_hphc_matrix!(==, parent(h), f, p, g)
        test_hphc_series!(==, parent(h), similar(h), p, g)
    end
    return h
end

# The matrix form, allocating and in place.
function test_polarizations(expected, x, params, g; kwargs...)
    @test polarizations(x, params, g; kwargs...) == expected
    out = fill!(similar(expected), unwritten(eltype(expected)))
    @test polarizations!(out, x, params, g; kwargs...) === out
    @test out == expected
    return nothing
end

# A destination row the call does not write keeps its NaN and fails the comparison.
unwritten(::Type{T}) where {T <: Real} = T(NaN)
unwritten(::Type{Complex{T}}) where {T <: Real} = Complex{T}(NaN, NaN)

# `hphc!` into a NaN-prefilled matrix destination, evaluated on the coordinates `x`, or
# into a NaN-prefilled series destination `out`: it returns that destination, and `compare`
# (`==` or `isapprox`) relates every written row to the allocating result `expected`.
function test_hphc_matrix!(compare, expected::AbstractMatrix, x, params, g; kwargs...)
    out = fill!(similar(expected), unwritten(eltype(expected)))
    @test hphc!(out, x, params, g; kwargs...) === out
    @test compare(out, expected)
    return out
end

function test_hphc_series!(
    compare,
    expected::AbstractMatrix,
    out::Union{TimeSeries, FrequencySeries},
    params,
    g;
    kwargs...,
)
    fill!(parent(out), unwritten(eltype(parent(out))))
    @test hphc!(out, params, g; kwargs...) === out
    @test compare(parent(out), expected)
    return out
end

"""
    test_amplitude_phase_contract(g; params, source, other, f)

Check the optional aligned-spin quadrupole interface, including `amplitude_phase!` where `g`
defines it. The keywords are those of [`test_generator_contract`](@ref).
"""
function test_amplitude_phase_contract(g; params, source, other, f)
    return @testset "amplitude/phase contract" begin
        inputs = test_preparation(g, params, source, other)
        a = amplitude_phase(f, params, g)
        for p in inputs
            @test amplitude_phase(f, p, g) == a
        end
        buffers = map(similar, a)
        # The in-place form is optional, but where it exists it takes every input.
        if hasmethod(amplitude_phase!, typeof((buffers..., f, params, g)))
            for p in (params, inputs...)
                foreach(x -> fill!(x, unwritten(eltype(x))), buffers)
                written = amplitude_phase!(buffers..., f, p, g)
                @test written.amplitude === buffers.amplitude
                @test written.phase === buffers.phase
                @test written == a
            end
        end
        @test keys(a) == (:amplitude, :phase)
        @test a.amplitude isa AbstractVector{<:Real}
        @test a.phase isa AbstractVector{<:Real}
        @test length(a.amplitude) == length(a.phase) == length(f)
        @test all(isfinite, a.amplitude) && all(isfinite, a.phase)
        @test all(>=(0), a.amplitude)
        iszero(first(f)) && @test iszero(a.amplitude[1]) && iszero(a.phase[1])
        @test all(iszero, a.phase[iszero.(a.amplitude)])
        f_min, f_max = frequency_bounds(g, f)
        outside = [!(f_min <= fi <= f_max) for fi in f]
        @test all(iszero, a.amplitude[outside]) && all(iszero, a.phase[outside])
        face = amplitude_phase(f, merge(params, (; theta_jn = 0.0)), g)
        @test a.amplitude == face.amplitude
        @test a.phase == face.phase
        h = hphc(f, params, g)
        strain = a.amplitude .* cis.(a.phase)
        c = cos(params.theta_jn)
        @test h[:, 1] ≈ ((1 + c * c) / 2) .* strain
        @test h[:, 2] ≈ (-im * c) .* strain
        if eltype(f) !== Float32
            f32 = range(Float32(first(f)); step = Float32(step(f)), length = length(f))
            f32_as_f64 = range(
                Float64(first(f32));
                step = Float64(step(f32)),
                length = length(f32),
            )
            a32 = amplitude_phase(f32, params, g)
            a32_64 = amplitude_phase(f32_as_f64, params, g)
            for p in inputs
                @test amplitude_phase(f32, p, g) == a32
            end
            @test a32.amplitude isa AbstractVector{<:Real} &&
                a32.phase isa AbstractVector{<:Real}
            @test length(a32.amplitude) == length(a32.phase) == length(f32)
            @test all(isfinite, a32.amplitude) && all(isfinite, a32.phase)
            @test all(>=(0), a32.amplitude)
            f32_min, f32_max = frequency_bounds(g, f32)
            outside32 = [!(f32_min <= fi <= f32_max) for fi in f32]
            @test all(iszero, a32.amplitude[outside32]) && all(iszero, a32.phase[outside32])
            @test a32.amplitude ≈ a32_64.amplitude
            @test a32.phase ≈ a32_64.phase
        end
    end
end

"""
    test_modes_td_contract(g; params, source, other, viewing_params, dt)
    test_modes_td_contract(g; params, source, other, viewing_params, times)

Check time-domain modes, their explicit signed labels and the polarizations they sum to, on the
model's own span or at `times`. `params`, `source` and `other` are those of
[`test_generator_contract`](@ref).

`viewing_params` is `params` at another viewing angle, by default `theta_jn = 0.2`. The modes must
not depend on it. This is checked for aligned sources only: bilby's precessing angles tie the
spins to the line of sight.
"""
function test_modes_td_contract(
    g;
    params,
    source,
    other,
    viewing_params = merge(params, (; theta_jn = 0.2)),
    kwargs...,
)
    return @testset "TD mode contract" begin
        @test domain(g) == TimeDomain
        @test spin_support(g) in (:none, :aligned, :precessing)
        @test supports_tides(g) isa Bool
        modes(p) = haskey(kwargs, :times) ?
            spherical_modes(kwargs[:times], p, g) :
            spherical_modes(p, g; kwargs...)
        inputs = test_preparation(g, params, source, other)
        r = modes(params)
        for p in inputs
            @test modes(p) == r
        end
        @test r.mode_indices isa Tuple
        @test !isempty(r.mode_indices)
        @test all(label -> label isa Tuple{Integer, Integer}, r.mode_indices)
        @test all(((l, m),) -> 2 <= l <= 5 && abs(m) <= l, r.mode_indices)
        @test allunique(r.mode_indices)
        @test r.t isa AbstractVector{<:Real}
        @test r.modes isa AbstractMatrix{<:Complex}
        @test size(r.modes) == (length(r.t), length(r.mode_indices))
        @test all(isfinite, r.t) && all(isfinite, r.modes)
        is_aligned(g, params) && @test r == modes(viewing_params)
        theta, phi = AbstractWaveforms.mode_angles(inputs.prepared, g)
        h = AbstractWaveforms.mode_sum(r.modes, r.mode_indices, theta, phi)
        call_kwargs = Base.structdiff(NamedTuple(kwargs), (; dt = nothing, times = nothing))
        # Explicit times use hphc when uniform and the matrix form otherwise;
        # without them, the generator chooses its own span.
        t, out = if haskey(kwargs, :times)
            t = kwargs[:times]
            evaluate = t isa AbstractRange ? hphc : polarizations
            h_t = evaluate(t, params, g; call_kwargs...)
            for p in inputs
                @test evaluate(t, p, g; call_kwargs...) == h_t
            end
            (t, h_t)
        else
            span = hphc(params, g; kwargs...)
            @test span isa TimeSeries
            @test channels(span) == (:plus, :cross)
            for p in inputs
                @test hphc(p, g; kwargs...) == span
            end
            (times(span), parent(span))
        end
        @test out isa AbstractMatrix{<:Real}
        @test size(out) == (length(t), 2)
        @test collect(t) ≈ r.t
        @test out[:, 1] ≈ real.(h)
        @test out[:, 2] ≈ -imag.(h)
        if t isa AbstractRange
            sub, expected = length(t) >= 3 ?
                (t[2:(end - 1)], out[2:(end - 1), :]) :
                (t, out)
            explicit = hphc(sub, params, g; call_kwargs...)
            @test explicit isa TimeSeries
            @test parent(explicit) ≈ expected
            @test channels(explicit) == (:plus, :cross)
            @test times(explicit) == sub
            for p in (params, inputs...)
                @test hphc(sub, p, g; call_kwargs...) == explicit
                if length(sub) >= 2
                    @test hphc(collect(sub), p, g; call_kwargs...) ≈ explicit
                end
                test_polarizations(parent(explicit), sub, p, g; call_kwargs...)
                test_hphc_matrix!(==, parent(explicit), sub, p, g; call_kwargs...)
                test_hphc_series!(
                    ==,
                    parent(explicit),
                    similar(explicit),
                    p,
                    g;
                    call_kwargs...,
                )
            end
            if length(sub) >= 5
                test_prepared_grids(
                    ==,
                    parent(explicit),
                    sub,
                    params,
                    inputs.prepared,
                    g;
                    call_kwargs...,
                )
            end
        end
        if length(t) >= 3
            # Irregular times reach the matrix form directly: drop the second sample.
            kept = [firstindex(t); (firstindex(t) + 2):lastindex(t)]
            irregular = polarizations(collect(t)[kept], params, g; call_kwargs...)
            @test irregular isa AbstractMatrix{<:Real}
            @test irregular ≈ out[kept, :]
            for p in inputs
                @test polarizations(collect(t)[kept], p, g; call_kwargs...) == irregular
            end
        end
    end
end

"""
    test_modes_fd_contract(g; params, source, other, f, viewing_params)

Check frequency-domain modes on both frequency branches, their explicit signed labels and the
polarizations on `f`. `params`, `source` and `other` are those of
[`test_generator_contract`](@ref) and `viewing_params` that of [`test_modes_td_contract`](@ref).
"""
function test_modes_fd_contract(
    g;
    params,
    source,
    other,
    f,
    viewing_params = merge(params, (; theta_jn = 0.2)),
)
    return @testset "FD mode contract" begin
        @test domain(g) == FrequencyDomain
        @test supports_tides(g) isa Bool
        check_frequency_grid(f; require_dc = false)
        inputs = test_preparation(g, params, source, other)
        r = spherical_modes(f, params, g)
        for p in inputs
            @test spherical_modes(f, p, g) == r
        end
        @test r.mode_indices isa Tuple
        @test !isempty(r.mode_indices)
        @test all(label -> label isa Tuple{Integer, Integer}, r.mode_indices)
        @test all(((l, m),) -> 2 <= l <= 5 && abs(m) <= l, r.mode_indices)
        @test allunique(r.mode_indices)
        @test r.positive isa AbstractMatrix{<:Complex}
        @test r.negative isa AbstractMatrix{<:Complex}
        @test size(r.positive) == size(r.negative) == (length(f), length(r.mode_indices))
        iszero(first(f)) && @test r.positive[1, :] == r.negative[1, :]
        lo, hi = AbstractWaveforms.frequency_bounds(g, f)
        outside = [!(lo <= fi <= hi) for fi in f]
        for branch in (r.positive, r.negative)
            @test all(isfinite, branch)
            @test all(iszero, branch[outside, :])
        end
        is_aligned(g, params) && @test r == spherical_modes(f, viewing_params, g)
        test_frequency_output(g, params, source, other, f)
    end
end

"""
    test_fourier_transformed_contract(w; params, source, other, grid, kwargs...)

Check the output of a `FourierTransformed` wrapper on uniform coordinates and both destination
forms. `params` and `source` are those of [`test_generator_contract`](@ref). `other` is a wrapper
around the inner generator with one setting changed: prepared values belong to the inner
generator, so changing only the taper is not enough. Extra keywords, such as `time_samples`, go to
`hphc`.
"""
function test_fourier_transformed_contract(w; params, source, other, grid, kwargs...)
    return @testset "Fourier-transformed contract: $(sprint(show, w))" begin
        @test approximant(w) isa String
        @test occursin(approximant(w), sprint(show, w))
        @test domain(w) != domain(w.generator)
        @test is_differentiable(w) isa Bool
        inputs = test_preparation(w, params, source, other)
        # The wrapper prepares for the generator it wraps.
        @test waveform_parameters(w.generator, inputs.prepared) === inputs.prepared
        h = hphc(grid, params, w; kwargs...)
        @test size(h) == (length(grid), 2)
        @test channels(h) == (:plus, :cross)
        @test all(isfinite, h)
        @test any(!iszero, h)
        if domain(w) == FrequencyDomain
            @test h isa FrequencySeries
            @test eltype(h) <: Complex
            @test frequencies(h) == grid
            @test epoch(h) == 0
            lo, hi = frequency_bounds(w, grid)
            outside = [!(lo <= fi <= hi) for fi in grid]
            @test all(iszero, parent(h)[outside, :])
        else
            @test h isa TimeSeries
            @test eltype(h) <: Real
            @test times(h) == grid
        end
        for p in (params, inputs...)
            @test hphc(grid, p, w; kwargs...) ≈ h
            test_hphc_matrix!(isapprox, parent(h), grid, p, w; kwargs...)
            test_hphc_series!(isapprox, parent(h), similar(h), p, w)
        end
        test_prepared_grids(
            isapprox,
            parent(h),
            grid,
            params,
            inputs.prepared,
            w;
            kwargs...,
        )
    end
end
