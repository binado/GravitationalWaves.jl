using TestItems

# Evaluated afresh in each test item, including mutable fixtures and dummy types.
@testsnippet Common begin
    using Test
    using GWSeries
    using TimeDomainWaveforms
    using AbstractWaveforms
    # fatou-ignore unused-import: registers the FFT backend used below
    using FFTW: FFTW
end

@testsnippet Setup_contract begin
    using AbstractWaveformsTests
    using GWSourceParameters

    const PARAMS = (
        mass_1 = 40.0,
        mass_2 = 25.0,
        chi_1 = 0.3,
        chi_2 = -0.15,
        theta_jn = 0.7,
        phase = 0.4,
        luminosity_distance = 500.0,
    )
    const GRID = -0.15:(1 / 4096):0.05
    const GENERATOR = IMRPhenomT(reference_frequency = 30.0)
    const HIGHER = IMRPhenomTHM(reference_frequency = 30.0)
    # Same models at another reference frequency: values prepared for one do not fit the other.
    const OTHER = IMRPhenomT(reference_frequency = 35.0)
    const OTHER_HIGHER = IMRPhenomTHM(reference_frequency = 35.0)
    const SOURCE = CBCParameters(PARAMS)
    # A 4 s segment sampled at 2048 Hz; the band starts above DC and below the minimum frequency.
    const SPECTRAL = 16.0:0.25:1024.0

    # TD → FD spelled out with GWSeries: model span, optional Planck taper, zero padding,
    # physical rfft, band slice, phases referenced to merger and zeros outside the support.
    function explicit_band(w, grid, params)
        f, n = grid, 8192
        ht = hphc(params, w.generator; dt = inv(n * step(f)))
        if w.taper !== nothing
            ht = apply_window(
                PlanckWindow(ht; start_width = w.taper[1], end_width = w.taper[2]),
                ht,
            )
        end
        spectrum = to_frequencydomain(pad(ht; after = n - nsamples(ht)))
        rows = round(Int, first(f) / step(f)) .+ eachindex(f)
        @test frequencies(spectrum)[rows] ≈ f
        lo, hi = AbstractWaveforms.frequency_bounds(w, f)
        return parent(spectrum)[rows, :] .*
            cis.(-2π .* f .* start_time(ht)) .*
            (lo .<= f .<= hi)
    end
end

@testsnippet Setup_ad begin
    using AbstractWaveformsTests
    using ForwardDiff: ForwardDiff
    using ADTypes: AutoForwardDiff, AutoMooncake
    # fatou-ignore unused-import: registers the Mooncake backend used below
    using Mooncake: Mooncake

    const AD_PARAMS = (
        mass_1 = 40.0,
        mass_2 = 25.0,
        chi_1 = 0.3,
        chi_2 = -0.15,
        theta_jn = 0.7,
        phase = 0.4,
        luminosity_distance = 500.0,
    )
    const AD_GRID = -0.15:(1 / 4096):0.05
    const PHENOM_T = IMRPhenomT(reference_frequency = 30.0)
    const PHENOM_THM = IMRPhenomTHM(reference_frequency = 30.0)

    function binary_parameters(x)
        return (;
            mass_1 = x[1],
            mass_2 = x[2],
            chi_1 = x[3],
            chi_2 = x[4],
            theta_jn = x[5],
            phase = x[6],
            luminosity_distance = x[7],
        )
    end

    function strain(x, g = PHENOM_T)
        return vec(AbstractWaveforms.polarizations(
            [-0.12, -0.04, -0.01, 0.003],
            binary_parameters(x),
            g,
        )) *
            1.0e21
    end

    higher_sum(x) = sum(strain(x, PHENOM_THM))
    strain_sum(x) = sum(strain(x))
end

@testsnippet Setup_reference begin
    using AbstractWaveforms:
        approximant,
        maximum_frequency,
        minimum_frequency,
        reference_frequency
    using AbstractWaveformsTests
    using LALWaveforms

    # The LAL-backed `LALWaveformGenerator` is the reference generator. It needs the LAL
    # shared libraries (`LALWAVEFORMS_LIBDIR` or a saved preference). Missing libraries
    # warn-skip locally in default `Pkg.test()` and fail in CI or explicit
    # `just test-reference-td-waveforms` selections.
    include("lal_availability.jl")

    function lal_configured()
        lal_available() && return true
        if get(ENV, "CI", "") == "true" || "reference" in ARGS || "all" in ARGS
            error(
                "LAL is not configured: set LALWAVEFORMS_LIBDIR before selecting reference tests",
            )
        end
        @warn "Skipping LAL comparisons: set LALWAVEFORMS_LIBDIR to run them"
        return false
    end

    const DT = 1 / 4096
    const MAX_MISMATCH = 2.0e-8
    const POINTWISE_RTOL = 5.0e-4
    const BBH_IDS = (
        "bbh_equal",
        "bbh_unequal",
        "bbh_aligned",
        "bbh_antialigned",
        "bbh_high_spin",
        "bbh_high_ratio",
    )
    const THM_INCLINATIONS = (0.0, 0.4, 1.1, Float64(π / 2))
    const THM_PHASES = (0.0, 0.7, 1.9)

    function lal_twin(g)
        return LALWaveformGenerator{TimeDomain}(
            approximant(g);
            reference_frequency = reference_frequency(g),
            minimum_frequency = minimum_frequency(g),
        )
    end

    function td_measurement(g, twin, params; dt = DT, skip_first = 1, max_shift = 0.05)
        h_ref = hphc(params, twin; dt)
        h_span = hphc(params, g; dt)
        grid = times(h_ref)[(1 + skip_first):end]
        expected = parent(h_ref)[(1 + skip_first):end, :]
        h_actual = hphc(grid, params, g)
        actual = parent(h_actual)
        peak = maximum(abs, expected)
        pointwise = iszero(peak) ? zero(peak) : maximum(abs, actual .- expected) / peak
        h_expected = TimeSeries(
            expected;
            start_time = first(grid),
            sampling_interval = step(grid),
            channels = channels(h_ref),
        )
        actual_fd = to_frequencydomain(h_actual)
        expected_fd = to_frequencydomain(h_expected)
        f = frequencies(expected_fd)
        low = max(first(f), maximum(minimum_frequency, (g, twin)))
        highs = filter(!isnothing, map(maximum_frequency, (g, twin)))
        high = isempty(highs) ? last(f) : min(last(f), highs...)
        W = AbstractWaveformsTests.flat_whitening(
            f;
            nchannels = 2,
            minimum_frequency = low,
            maximum_frequency = high,
        )
        mm = mismatch(
            parent(actual_fd),
            parent(expected_fd),
            W,
            f;
            maximize = :time_phase,
            max_shift,
        )
        return (
            mismatch = mm,
            pointwise,
            start_offset = abs(start_time(h_span) - start_time(h_ref)),
            sample_difference = abs(nsamples(h_span) - nsamples(h_ref)),
        )
    end
end

@testsnippet Setup_quality begin
    using AbstractWaveformsTests
    using Aqua
    using JET
    import AbstractWaveforms
end
