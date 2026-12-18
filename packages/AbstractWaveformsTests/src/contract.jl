using Test
using AbstractWaveforms:
    AlignedSpinQuadrupolarWaveformGenerator,
    amplitude_phase_fd,
    frequency_bounds

# Shared checks for frequency-domain generators, evaluated through `hphc` and `hphc!`.
#
# `params` must be valid for `g`, `f` a valid frequency range, and the support of `g` must lie
# inside `f` with some of it strictly inside, so the masking can be checked on both sides.
function test_generator_contract(g; params, f)
    return @testset "contract: $(sprint(show, g))" begin
        @testset "accessors" begin
            @test approximant(g) isa String
            @test reference_frequency(g) isa Real
            @test minimum_frequency(g) isa Real
            @test maximum_frequency(g) isa Union{Nothing, Real}
            @test spin_support(g) in (:none, :aligned, :precessing)
            @test supports_mode_array(g) isa Bool
            @test supports_frequency_domain(g) === true
            @test !supports_time_domain(g)
            @test supports_tides(g) isa Bool
            @test supports_amplitude_phase(g) isa Bool
            @test is_differentiable(g) isa Bool
            @test occursin(approximant(g), sprint(show, g))
        end

        @testset "parameter validation" begin
            @test validate_parameters(f, params, g) === nothing
            @test_throws ArgumentError validate_parameters(
                f,
                merge(params, (; not_a_parameter = 1.0)),
                g,
            )
            if eltype(f) !== Float32
                f32 = range(Float32(first(f)); step = Float32(step(f)), length = length(f))
                @test validate_parameters(f32, params, g) === nothing
            end
        end

        if g isa AlignedSpinQuadrupolarWaveformGenerator
            test_amplitude_phase_fd_contract(g; params, f)
        end

        @testset "output" begin
            h = test_frequency_output(g, params, f)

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

function test_frequency_output(g, params, f)
    h = hphc(f, params, g)
    @test domain(g) == FrequencyDomain
    @test h isa FrequencySeries
    @test size(h) == (length(f), 2)
    @test eltype(h) <: Complex
    @test channels(h) == (:plus, :cross)
    @test frequencies(h) == f
    @test eltype(frequencies(h)) === eltype(f)
    @test epoch(h) == 0
    @test hphc(collect(f), params, g) ≈ h
    test_hphc_matrix!(==, parent(h), f, params, g)
    test_hphc_series!(==, parent(h), similar(h), params, g)
    if eltype(f) !== Float32
        f32 = range(Float32(first(f)); step = Float32(step(f)), length = length(f))
        f32_as_f64 = range(
            Float64(first(f32));
            step = Float64(step(f32)),
            length = length(f32),
        )
        h32 = hphc(f32, params, g)
        @test h32 isa FrequencySeries
        @test size(h32) == (length(f32), 2)
        @test eltype(h32) <: Complex
        @test frequencies(h32) == f32
        @test eltype(frequencies(h32)) === Float32
        @test hphc(collect(f32), params, g) ≈ h32
        test_hphc_matrix!(==, parent(h32), f32, params, g)
        test_hphc_series!(==, parent(h32), similar(h32), params, g)
        @test parent(h32) ≈ parent(hphc(f32_as_f64, params, g))
    end
    return h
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

# Additional contract for the optional aligned-spin quadrupole interface.
function test_amplitude_phase_fd_contract(g; params, f)
    return @testset "amplitude/phase contract" begin
        @test supports_amplitude_phase(g) === true
        a = amplitude_phase_fd(f, params, g)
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
        face = amplitude_phase_fd(f, merge(params, (; theta_jn = 0.0)), g)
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
            a32 = amplitude_phase_fd(f32, params, g)
            a32_64 = amplitude_phase_fd(f32_as_f64, params, g)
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

# Domain-specific contracts: modes in both domains have explicit, ordered signed labels.
# Backends choose alternate viewing parameters through `viewing_params` when necessary.
function test_modes_td_contract(
    g;
    params,
    viewing_params = merge(params, (; theta_jn = 0.2)),
    kwargs...,
)
    return @testset "TD mode contract" begin
        @test domain(g) == TimeDomain
        @test !supports_frequency_domain(g)
        @test supports_tides(g) isa Bool
        @test supports_amplitude_phase(g) isa Bool
        @test supports_mode_array(g) === true
        r = AbstractWaveforms.waveform_modes_td(g, params; kwargs...)
        @test r.mode_indices isa Tuple
        @test !isempty(r.mode_indices)
        @test all(label -> label isa Tuple{Integer, Integer}, r.mode_indices)
        @test all(((l, m),) -> 2 <= l <= 5 && abs(m) <= l, r.mode_indices)
        @test allunique(r.mode_indices)
        @test r.t isa AbstractVector{<:Real}
        @test r.modes isa AbstractMatrix{<:Complex}
        @test size(r.modes) == (length(r.t), length(r.mode_indices))
        @test all(isfinite, r.t) && all(isfinite, r.modes)
        other = AbstractWaveforms.waveform_modes_td(g, viewing_params; kwargs...)
        @test r == other
        theta, phi = AbstractWaveforms.mode_angles(params, g)
        h = AbstractWaveforms.mode_sum(r.modes, r.mode_indices, theta, phi)
        call_kwargs = Base.structdiff(NamedTuple(kwargs), (; dt = nothing, times = nothing))
        # Explicit times use hphc when uniform and the qualified hook otherwise;
        # without them, the generator chooses its own span.
        t, out = if haskey(kwargs, :times)
            t = kwargs[:times]
            (
                t,
                t isa AbstractRange ?
                    hphc(t, params, g; call_kwargs...) :
                    AbstractWaveforms.hphc_td(t, params, g; call_kwargs...),
            )
        else
            span = hphc(params, g; kwargs...)
            @test span isa TimeSeries
            @test channels(span) == (:plus, :cross)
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
            if length(sub) >= 2
                @test hphc(collect(sub), params, g; call_kwargs...) ≈ explicit
            end
            test_hphc_matrix!(==, parent(explicit), sub, params, g; call_kwargs...)
            test_hphc_series!(
                ==,
                parent(explicit),
                similar(explicit),
                params,
                g;
                call_kwargs...,
            )
        end
        if length(t) >= 3
            # Irregular times reach the backend hook directly: drop the second sample.
            kept = [firstindex(t); (firstindex(t) + 2):lastindex(t)]
            irregular = AbstractWaveforms.hphc_td(
                collect(t)[kept],
                params,
                g;
                call_kwargs...,
            )
            @test irregular isa AbstractMatrix{<:Real}
            @test irregular ≈ out[kept, :]
        end
    end
end

function test_modes_fd_contract(
    g;
    params,
    f,
    viewing_params = merge(params, (; theta_jn = 0.2)),
)
    return @testset "FD mode contract" begin
        @test supports_frequency_domain(g) === true
        @test !supports_time_domain(g)
        @test supports_tides(g) isa Bool
        @test supports_amplitude_phase(g) isa Bool
        @test supports_mode_array(g) === true
        check_frequency_grid(f; require_dc = false)
        r = AbstractWaveforms.waveform_modes_fd(f, params, g)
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
        @test r == AbstractWaveforms.waveform_modes_fd(f, viewing_params, g)
        test_frequency_output(g, params, f)
    end
end

"""
    test_fourier_transformed_contract(w; params, grid, kwargs...)

Check the transformed output on uniform coordinates and both destination forms.
"""
function test_fourier_transformed_contract(w; params, grid, kwargs...)
    return @testset "Fourier-transformed contract: $(sprint(show, w))" begin
        @test approximant(w) isa String
        @test occursin(approximant(w), sprint(show, w))
        @test domain(w) != domain(w.generator)
        @test !supports_mode_array(w) && !supports_amplitude_phase(w)
        @test is_differentiable(w) isa Bool
        @test validate_parameters(grid, params, w) === nothing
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
        test_hphc_matrix!(isapprox, parent(h), grid, params, w; kwargs...)
        test_hphc_series!(isapprox, parent(h), similar(h), params, w)
    end
end
