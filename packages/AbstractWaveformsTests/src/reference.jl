# Peak-normalized error avoids division by tiny individual samples. Zero outputs
# are checked exactly instead of normalizing by zero.
function check_pointwise(actual, expected; rtol, exact_support = false)
    @test size(actual) == size(expected)
    @test all(isfinite, actual)
    @test all(isfinite, expected)
    peak = maximum(abs, expected)
    @test iszero(peak) ?
        all(iszero, actual) :
        maximum(abs, actual .- expected) <= rtol * peak
    exact_support && @test iszero.(actual) == iszero.(expected)
    return nothing
end

# FD generators are evaluated on `grid` (frequencies); TD generators on a time grid, then
# `prepare(::TimeSeries)` (window, padding, ...) and the physical rfft bring them to FD.
function evaluate_polarizations(g, params, grid, prepare)
    h = hphc(grid, params, g)
    spectrum = domain(g) == FrequencyDomain ? h : to_frequencydomain(prepare(h))
    return parent(spectrum), frequencies(spectrum)
end

# Intersection of the two generators' supported bands, clipped to the grid.
function default_band(f, gs...)
    low = max(first(f), maximum(minimum_frequency, gs))
    highs = filter(!isnothing, map(maximum_frequency, gs))
    high = min(last(f), highs...)
    return low, high
end

resolve_whitening(W::AbstractArray, f, nchannels, gs) = W
resolve_whitening(whitening, f, nchannels, gs) = whitening(f)
function resolve_whitening(::Nothing, f, nchannels, gs)
    low, high = default_band(f, gs...)
    return flat_whitening(f; nchannels, minimum_frequency = low, maximum_frequency = high)
end

"""
    test_reference(target, reference, cases = applicable_cases(target, reference); grid, max_mismatch,
        parameters = fd_parameters,
        prepare = identity, whitening = nothing, maximize = :time_phase, max_shift = 0.05,
        rtol = nothing, exact_support = false)

Compare a `target` generator with a trusted `reference` generator (for example `LALWaveforms` or the
PyCall `gwsurrogate` adapter) on every case, requiring `mismatch <= max_mismatch`.

`cases` are `(id, case)` pairs and `parameters` maps a case to the generators' parameter `NamedTuple`.
`grid` is the frequency grid for FD generators, or the time grid (a uniform range) for TD generators;
a time-domain result goes through `prepare` and the physical rfft, and both sides must end on the same
frequency grid. `whitening` is `nothing` (flat PSD over the generators' common band), a
whitening-factor array `W` on that grid, or a function of the frequency grid returning one.

When `rtol` is set, each polarization must additionally agree pointwise to `rtol` relative to the
reference peak; `exact_support` also requires identical zero patterns. This keeps strong tests for
ports meant to reproduce the reference bit-for-bit-ish, since mismatch is quadratic in the error.
"""
function test_reference(
    target,
    reference,
    cases = applicable_cases(target, reference);
    grid,
    max_mismatch,
    parameters = fd_parameters,
    prepare = identity,
    whitening = nothing,
    maximize::Symbol = :time_phase,
    max_shift = 0.05,
    rtol = nothing,
    exact_support::Bool = false,
)
    isempty(cases) && throw(ArgumentError("no cases are supported by both generators"))
    return @testset "reference: $(approximant(target)) vs $(approximant(reference))" begin
        for (id, case) in cases
            @testset "$id" begin
                params = parameters(case)
                h_target, f_target = evaluate_polarizations(target, params, grid, prepare)
                h_reference, f_reference = evaluate_polarizations(
                    reference,
                    params,
                    grid,
                    prepare,
                )
                @test size(h_target) == size(h_reference)
                @test all(isfinite, h_target) && all(isfinite, h_reference)
                @test collect(f_target) ≈ collect(f_reference)
                W = resolve_whitening(
                    whitening,
                    f_target,
                    size(h_target, 2),
                    (target, reference),
                )
                @test mismatch(h_target, h_reference, W, f_target; maximize, max_shift) <=
                    max_mismatch
                if rtol !== nothing
                    for channel in axes(h_target, 2)
                        check_pointwise(
                            h_target[:, channel],
                            h_reference[:, channel];
                            rtol,
                            exact_support,
                        )
                    end
                end
            end
        end
    end
end

"""
    test_td_reference(target, reference, cases = applicable_cases(target, reference);
        dt, max_mismatch, parameters = case -> waveform_parameters(target, case),
        skip_first = 1, rtol = nothing, whitening = nothing, maximize = :time_phase,
        max_shift = 0.05, inclinations = nothing, phases = nothing)

Compare TD waveforms on the reference generator's own span. The original case angles are
always tested, followed by the Cartesian product of any supplied angle overrides. Pointwise
errors are normalized by one peak shared by both reference polarizations. Mismatch uses
the FFT of the trimmed time series and the same whitening and maximization as `test_reference`.
`dt` must be finite and positive, and `skip_first` must be nonnegative and leave at
least two reference samples for the FFT.
"""
function test_td_reference(
    target::AbstractWaveformGenerator{TimeDomain},
    reference::AbstractWaveformGenerator{TimeDomain},
    cases = applicable_cases(target, reference);
    dt::Real,
    max_mismatch::Real,
    parameters = case -> waveform_parameters(target, case),
    skip_first::Int = 1,
    rtol::Union{Nothing, Real} = nothing,
    whitening = nothing,
    maximize::Symbol = :time_phase,
    max_shift::Real = 0.05,
    inclinations = nothing,
    phases = nothing,
)
    isempty(cases) && throw(ArgumentError("no cases are supported by both generators"))
    isfinite(dt) && dt > 0 || throw(ArgumentError("dt must be finite and positive"))
    skip_first >= 0 || throw(ArgumentError("skip_first must be nonnegative"))
    return @testset "TD reference: $(approximant(target)) vs $(approximant(reference))" begin
        for (id, case) in cases
            @testset "$id" begin
                params = parameters(case)
                test_td_reference_case(
                    target,
                    reference,
                    params;
                    dt,
                    max_mismatch,
                    skip_first,
                    rtol,
                    whitening,
                    maximize,
                    max_shift,
                )
                if inclinations !== nothing || phases !== nothing
                    angles = inclinations === nothing ? (params.theta_jn,) : inclinations
                    offsets = phases === nothing ? (params.phase,) : phases
                    for inclination in angles, phase in offsets
                        overridden = merge(params, (; theta_jn = inclination, phase))
                        test_td_reference_case(
                            target,
                            reference,
                            overridden;
                            dt,
                            max_mismatch,
                            skip_first,
                            rtol,
                            whitening,
                            maximize,
                            max_shift,
                        )
                    end
                end
            end
        end
    end
end

function test_td_reference_case(
    target,
    reference,
    params;
    dt,
    max_mismatch,
    skip_first,
    rtol,
    whitening,
    maximize,
    max_shift,
)
    h_ref = hphc(params, reference; dt)
    skip_first <= nsamples(h_ref) - 2 ||
        throw(ArgumentError("skip_first must leave at least two reference samples"))
    h_span = hphc(params, target; dt)
    @test abs(start_time(h_span) - start_time(h_ref)) < dt
    @test abs(nsamples(h_span) - nsamples(h_ref)) <= 1
    grid = times(h_ref)[(1 + skip_first):end]
    expected = parent(h_ref)[(1 + skip_first):end, :]
    h_actual = hphc(grid, params, target)
    actual = parent(h_actual)
    if rtol !== nothing
        check_pointwise(actual, expected; rtol)
    end
    h_expected = TimeSeries(
        expected;
        start_time = first(grid),
        sampling_interval = step(grid),
        channels = channels(h_ref),
    )
    actual_fd = to_frequencydomain(h_actual)
    expected_fd = to_frequencydomain(h_expected)
    f = frequencies(expected_fd)
    @test size(actual_fd) == size(expected_fd)
    @test all(isfinite, parent(actual_fd)) && all(isfinite, parent(expected_fd))
    @test collect(frequencies(actual_fd)) ≈ collect(f)
    W = resolve_whitening(whitening, f, size(expected_fd, 2), (target, reference))
    @test mismatch(parent(actual_fd), parent(expected_fd), W, f; maximize, max_shift) <=
        max_mismatch
    return nothing
end
