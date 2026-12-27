using TestItems

# IMRPhenomT and IMRPhenomTHM. Evaluated afresh in each test item.
@testsnippet PhenomT begin
    using Test
    using PhenomWaveforms
    using AbstractWaveforms
    # fatou-ignore unused-import: registers the FFT backend used below
    using FFTW: FFTW, rfft
end

@testsnippet Setup_phenomt_contract begin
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
    const GENERATOR = IMRPhenomT(fref = 30.0)
    const HIGHER = IMRPhenomTHM(fref = 30.0)
    # Same models at another reference frequency: values prepared for one do not fit the other.
    const OTHER = IMRPhenomT(fref = 35.0)
    const OTHER_HIGHER = IMRPhenomTHM(fref = 35.0)
    const SOURCE = CBCParameters(PARAMS)
    # A 4 s segment sampled at 2048 Hz; the band starts above DC and below the minimum frequency.
    const SPECTRAL = 16.0:0.25:1024.0

    # TD → FD spelled out: model span, optional Planck taper, zero padding,
    # physical rfft, band slice, phases referenced to merger and zeros outside the support.
    function explicit_band(w, grid, params)
        f, n = grid, 8192
        dt = inv(n * step(f))
        (; t, h) = hphc(params, w.generator; dt)
        if w.taper !== nothing
            (start_width, end_width) = w.taper
            h = AbstractWaveforms.planck_window(length(t), dt; start_width, end_width) .* h
        end
        spectrum = dt .* rfft(vcat(h, zeros(n - length(t), 2)), 1)
        rows = round(Int, first(f) / step(f)) .+ eachindex(f)
        lo, hi = AbstractWaveforms.frequency_bounds(w, f)
        return spectrum[rows, :] .* cis.(-2π .* f .* first(t)) .* (lo .<= f .<= hi)
    end
end

@testsnippet Setup_phenomt_ad begin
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
    const PHENOM_T = IMRPhenomT(fref = 30.0)
    const PHENOM_THM = IMRPhenomTHM(fref = 30.0)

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

@testsnippet Setup_phenomt_reference begin
    using AbstractWaveforms: approximant, fmax, fmin, fref
    using AbstractWaveformsTests
    using LALWaveforms

    # The LAL-backed `LALWaveformGenerator` is the reference generator. It needs the LAL
    # shared libraries (`LALWAVEFORMS_LIBDIR` or a saved preference). Missing libraries
    # warn-skip locally in default `Pkg.test()` and fail in CI or explicit
    # `just test-reference-phenom-waveforms` selections.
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
    # LAL's root solver for the time at `fref` can stop early: moving `fref` by 1e-3 Hz, or changing
    # the math library, moves its reference orbital phase by up to 3.1e-3 rad. The native value
    # agrees with BigFloat to 1e-10. So the phase is fitted, bounded here, and removed before the
    # waveforms are compared.
    const MAX_PHASE_OFFSET = 1.0e-2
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
            fref = fref(g),
            fmin = fmin(g),
        )
    end

    function shifted_strain(offset, params, g, grid)
        return hphc(grid, merge(params, (; phase = params.phase + offset)), g)
    end

    # Least-squares orbital phase offset of `expected` from the native waveform, by Gauss-Newton.
    function orbital_phase_offset(expected, params, g, grid; step = 1.0e-5)
        offset = 0.0
        for _ in 1:4
            residual = expected .- shifted_strain(offset, params, g, grid)
            slope = (
                shifted_strain(offset + step, params, g, grid) .-
                    shifted_strain(offset - step, params, g, grid)
            ) ./
                (2 * step)
            offset += sum(slope .* residual) / sum(abs2, slope)
        end
        return offset
    end

    function td_measurement(g, twin, params; dt = DT, skip_first = 1, max_shift = 0.05)
        h_ref = hphc(params, twin; dt)
        h_span = hphc(params, g; dt)
        grid = h_ref.t[(1 + skip_first):end]
        expected = h_ref.h[(1 + skip_first):end, :]
        phase_offset = orbital_phase_offset(expected, params, g, grid)
        actual = shifted_strain(phase_offset, params, g, grid)
        peak = maximum(abs, expected)
        pointwise = iszero(peak) ? zero(peak) : maximum(abs, actual .- expected) / peak
        actual_fd, _ = AbstractWaveformsTests.physical_spectrum(actual, step(grid))
        expected_fd, f = AbstractWaveformsTests.physical_spectrum(expected, step(grid))
        low = max(first(f), maximum(fmin, (g, twin)))
        highs = filter(!isnothing, map(fmax, (g, twin)))
        high = isempty(highs) ? last(f) : min(last(f), highs...)
        W = AbstractWaveformsTests.flat_whitening(f; nchannels = 2, fmin = low, fmax = high)
        mm = mismatch(actual_fd, expected_fd, W, f; maximize = :time_phase, max_shift)
        return (
            mismatch = mm,
            pointwise,
            phase_offset,
            start_offset = abs(first(h_span.t) - first(h_ref.t)),
            sample_difference = abs(length(h_span.t) - length(h_ref.t)),
        )
    end
end
