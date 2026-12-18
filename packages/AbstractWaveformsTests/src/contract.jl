using Test
using AbstractWaveforms: AlignedSpinQuadrupolarWaveformGenerator, amplitude_phase_fd, frequency_bounds

# Shared checks for every `AbstractWaveformGenerator`, evaluated through `hphc` and `hphc!`.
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
            @test supports_time_domain(g) isa Bool
            @test supports_tides(g) isa Bool
            @test supports_amplitude_phase(g) isa Bool
            @test is_differentiable(g) isa Bool
            @test occursin(approximant(g), sprint(show, g))
        end

        @testset "parameter validation" begin
            @test validate_parameters(f, params, g) === nothing
            @test_throws ArgumentError validate_parameters(f, merge(params, (; not_a_parameter = 1.0)), g)
        end

        if g isa AlignedSpinQuadrupolarWaveformGenerator
            test_amplitude_phase_fd_contract(g; params, f)
        end

        @testset "output" begin
            grid = SpectralGrid(f)
            h = hphc(grid, params, g)
            @test h isa Matrix
            @test size(h) == (length(f), 2)
            @test eltype(h) <: Complex
            series = FrequencySeries(zeros(length(f), 1), SpectralGrid(f; start = 1126259460.0), (:H1,))
            wrapped = hphc(series, params, g)
            @test wrapped isa FrequencySeries
            @test channels(wrapped) == (:plus, :cross)
            @test frequencies(wrapped) == f
            @test epoch(wrapped) == 0
            @test parent(wrapped) == h
            later = FrequencySeries(parent(series), SpectralGrid(f; start = 1126259461.0), (:H1,))
            @test parent(hphc(later, params, g)) == h
            @test_throws ArgumentError hphc(collect(f), params, g)
            if !supports_time_domain(g)
                @test_throws ArgumentError hphc(TimeGrid(0.0:1.0:3.0), params, g)
            end

            f_min = minimum_frequency(g)
            f_max = something(maximum_frequency(g), Float64(last(f)))
            outside = [!(f_min <= fi <= f_max) for fi in f]
            inside = .!outside
            @test any(outside) && any(inside)
            for x in (h[:, 1], h[:, 2])
                @test all(iszero, x[outside])
                @test any(!iszero, x[inside])
                @test all(isfinite, x)
            end
        end

        @testset "mutating output" begin
            grid = SpectralGrid(f)
            h = hphc(grid, params, g)
            test_hphc_matrix!(==, h, grid, params, g)
            test_hphc_matrix!(==, h, FrequencySeries(zeros(length(f), 1), SpectralGrid(f; start = 1126259460.0), (:H1,)), params, g)
            test_hphc_series!(==, h, FrequencySeries(zeros(eltype(h), size(h)), grid, (:plus, :cross)), params, g)
        end
    end
end

# A destination row the call does not write keeps its NaN and fails the comparison.
unwritten(::Type{T}) where {T <: Real} = T(NaN)
unwritten(::Type{Complex{T}}) where {T <: Real} = Complex{T}(NaN, NaN)

# `hphc!` into a NaN-prefilled matrix destination, evaluated on the grid or series `x`, or
# into a NaN-prefilled series destination `out`: it returns that destination, and `compare`
# (`==` or `isapprox`) relates every written row to the allocating result `expected`.
function test_hphc_matrix!(compare, expected::AbstractMatrix, x, params, g; kwargs...)
    out = fill!(similar(expected), unwritten(eltype(expected)))
    @test hphc!(out, x, params, g; kwargs...) === out
    @test compare(out, expected)
    return out
end

function test_hphc_series!(compare, expected::AbstractMatrix, out::Union{TimeSeries, FrequencySeries}, params, g; kwargs...)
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
        f_min = minimum_frequency(g)
        f_max = something(maximum_frequency(g), Float64(last(f)))
        outside = [!(f_min <= fi <= f_max) for fi in f]
        @test all(iszero, a.amplitude[outside]) && all(iszero, a.phase[outside])
        face = amplitude_phase_fd(f, merge(params, (; theta_jn = 0.0)), g)
        @test a.amplitude == face.amplitude
        @test a.phase == face.phase
        h = hphc(SpectralGrid(f), params, g)
        strain = a.amplitude .* cis.(a.phase)
        c = cos(params.theta_jn)
        @test h[:, 1] ≈ ((1 + c * c) / 2) .* strain
        @test h[:, 2] ≈ (-im * c) .* strain
    end
end

# Domain-specific contracts: modes in both domains have explicit, ordered signed labels.
# Backends choose alternate viewing parameters through `viewing_params` when necessary.
function test_modes_td_contract(g; params, viewing_params = merge(params, (; theta_jn = 0.2)), kwargs...)
    return @testset "TD mode contract" begin
        @test supports_time_domain(g) === true
        @test supports_frequency_domain(g) isa Bool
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
        # Explicit times select a typed grid when uniform and the qualified hook otherwise;
        # without them, the generator chooses its own span.
        t, out = if haskey(kwargs, :times)
            t = kwargs[:times]
            (t, t isa AbstractRange ? hphc(TimeGrid(t), params, g; call_kwargs...) : AbstractWaveforms.hphc_td(t, params, g; call_kwargs...))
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
            sub, expected = length(t) >= 3 ? (t[2:(end - 1)], out[2:(end - 1), :]) : (t, out)
            grid = TimeGrid(sub)
            explicit = hphc(grid, params, g; call_kwargs...)
            @test explicit isa Matrix
            @test explicit ≈ expected
            series = TimeSeries(zeros(length(sub), 1), TimeGrid(sub; reference = 1126259460.0), (:H1,))
            wrapped = hphc(series, params, g; call_kwargs...)
            @test wrapped isa TimeSeries
            @test channels(wrapped) == (:plus, :cross)
            @test times(wrapped) == times(series)
            @test reference_time(wrapped) == reference_time(series)
            @test parent(wrapped) == explicit
            test_hphc_matrix!(==, explicit, grid, params, g; call_kwargs...)
            test_hphc_matrix!(==, explicit, series, params, g; call_kwargs...)
            test_hphc_series!(==, explicit, TimeSeries(zeros(size(explicit)), grid, (:plus, :cross)), params, g; call_kwargs...)
        end
        if length(t) >= 3
            # Irregular times reach the backend hook directly: drop the second sample.
            kept = [firstindex(t); (firstindex(t) + 2):lastindex(t)]
            irregular = AbstractWaveforms.hphc_td(collect(t)[kept], params, g; call_kwargs...)
            @test irregular isa AbstractMatrix{<:Real}
            @test irregular ≈ out[kept, :]
        end
        @test_throws ArgumentError hphc(collect(t), params, g)
        if !supports_frequency_domain(g)
            @test_throws ArgumentError hphc(SpectralGrid(0.0:1.0:4.0), params, g)
        end
    end
end

function test_modes_fd_contract(g; params, f, viewing_params = merge(params, (; theta_jn = 0.2)))
    return @testset "FD mode contract" begin
        @test supports_frequency_domain(g) === true
        @test supports_time_domain(g) isa Bool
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
        grid = SpectralGrid(f)
        h = hphc(grid, params, g)
        @test h isa Matrix
        series = FrequencySeries(zeros(length(f), 1), SpectralGrid(f; start = 1126259460.0), (:H1,))
        wrapped = hphc(series, params, g)
        @test wrapped isa FrequencySeries
        @test channels(wrapped) == (:plus, :cross)
        @test frequencies(wrapped) == f
        @test epoch(wrapped) == 0
        @test parent(wrapped) == h
        test_hphc_matrix!(==, h, grid, params, g)
        test_hphc_series!(==, h, FrequencySeries(zeros(eltype(h), size(h)), grid, (:plus, :cross)), params, g)
        if !supports_time_domain(g)
            @test_throws ArgumentError hphc(TimeGrid(0.0:1.0:3.0), params, g)
        end
    end
end

"""
    test_fourier_transformed_contract(w; params, grid)

Checks for a wrapper `w` that evaluates its generator in the generator's native domain and
transforms to the domain of the output `grid`, using only [`hphc`](@ref), [`hphc!`](@ref)
and the generic capability queries. `params` must be valid for `w`.

A `SpectralGrid` (with the time length the wrapped model needs) runs the frequency-domain
assertions: finite values, zeros outside `frequency_bounds(w, parent(grid))` and some
signal inside, and series results with channels `(:plus, :cross)` and epoch zero whatever
the input epoch. A `TimeGrid` of peak-relative times runs the time-domain assertions:
finite real values sampled on exactly those times, and series results that keep the
input's times and reference. Both check that `hphc!` matches `hphc`, returns its
destination and overwrites every row.
"""
function test_fourier_transformed_contract(w; params, grid)
    return @testset "Fourier-transformed contract: $(sprint(show, w))" begin
        @testset "accessors" begin
            @test approximant(w) isa String
            @test occursin(approximant(w), sprint(show, w))
            @test supports_frequency_domain(w) === true
            @test supports_time_domain(w) === true
            @test supports_mode_array(w) === false
            @test supports_amplitude_phase(w) === false
            @test is_differentiable(w) isa Bool
        end
        test_transformed_output(w, params, grid)
    end
end

function test_transformed_output(w, params, grid::SpectralGrid)
    return @testset "frequency-domain output" begin
        f = parent(grid)
        h = hphc(grid, params, w)
        @test h isa Matrix
        @test size(h) == (length(f), 2)
        @test eltype(h) <: Complex
        @test all(isfinite, h)
        lo, hi = frequency_bounds(w, f)
        outside = [!(lo <= fi <= hi) for fi in f]
        @test all(iszero, h[outside, :])
        @test any(!iszero, h[.!outside, :])
        shifted = SpectralGrid(f; start = start_time(grid) + 1.0, reference = 1126259460.0, time_samples = time_samples(grid))
        series = FrequencySeries(zeros(length(f), 1), shifted, (:H1,))
        wrapped = hphc(series, params, w)
        @test wrapped isa FrequencySeries
        @test channels(wrapped) == (:plus, :cross)
        @test frequencies(wrapped) == f
        @test start_time(wrapped) == 0
        @test reference_time(wrapped) == 0
        @test epoch(wrapped) == 0
        @test parent(wrapped) ≈ h
        destination = FrequencySeries(zeros(eltype(h), size(h)), SpectralGrid(f; time_samples = time_samples(grid)), (:plus, :cross))
        test_hphc_matrix!(isapprox, h, grid, params, w)
        test_hphc_matrix!(isapprox, h, series, params, w)
        test_hphc_series!(isapprox, h, destination, params, w)
    end
end

function test_transformed_output(w, params, grid::TimeGrid)
    return @testset "time-domain output" begin
        t = parent(grid)
        h = hphc(grid, params, w)
        @test h isa Matrix
        @test size(h) == (length(t), 2)
        @test eltype(h) <: Real
        @test all(isfinite, h)
        @test any(!iszero, h)
        series = TimeSeries(zeros(length(t), 1), TimeGrid(t; reference = reference_time(grid) + 1126259460.0), (:H1,))
        wrapped = hphc(series, params, w)
        @test wrapped isa TimeSeries
        @test channels(wrapped) == (:plus, :cross)
        @test times(wrapped) == t
        @test reference_time(wrapped) == reference_time(series)
        @test parent(wrapped) ≈ h
        destination = TimeSeries(zeros(eltype(h), size(h)), grid, (:plus, :cross))
        test_hphc_matrix!(isapprox, h, grid, params, w)
        test_hphc_matrix!(isapprox, h, series, params, w)
        test_hphc_series!(isapprox, h, destination, params, w)
    end
end
