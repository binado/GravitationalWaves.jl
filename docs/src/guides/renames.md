# Renamed functions and keywords

## Physics API migration

| Previous API | Current API |
|---|---|
| `hphc`, `hphc!` | `polarizations`, `polarizations!` (old names remain aliases) |
| Unchecked backend `polarizations`, `polarizations!` | `raw_polarizations`, `raw_polarizations!` |
| `inner(a, b, metric)` | `inner(a, metric, b)` |
| `matched_filter_snr` | `complex_snr` |
| `AbstractSourceFrameDensity`, `TimeDelayed` | `AbstractRateDensity`, `DelayConvolvedRate` |
| `source_frame_density(model, z, Λ)` | `rate_density(model, z, Λ)` |
| `source_frame_density(d, z, Λ)` | `rate_density(d, z)` at the parameters of `d`. For other parameters, evaluate the model: `rate_density(d.source_frame, z, Λ)`. |
| `differential_merger_rate(z, Rₘ, dVcdz)` | `differential_merger_rate(d, z)` |
| `observer_merger_rate(z, weights, rates, cosmology)` | `observer_merger_rate(solve(cosmology; grid = z), weights, rates)` |
| `merger_rate(d, z)`, `total_merger_rate(d)` | `rate_density(d, z)`, `observer_merger_rate(d)` |
| Surrogate parameter `mass_ratio` | `Q = inverse_mass_ratio(m₁, m₂)`. The shared source coordinate remains `q = mass_ratio(m₁, m₂)`. |

## Earlier changes

These names changed in one breaking release of every package. The old names were removed
without deprecations: a deprecated function cannot forward a renamed keyword or field.
Results are unchanged, except for the array types, the `NoiseMetric` constructor and `DetectorSignal` below.

## Waveform packages by model family

`FrequencyDomainWaveforms` and `TimeDomainWaveforms` were merged into `PhenomWaveforms`, which has
a new UUID. Generators keep their names and results; `domain(generator)` tells the domain.

| Before | After |
|---|---|
| `using FrequencyDomainWaveforms`, `using TimeDomainWaveforms` | `using PhenomWaveforms` |

## Plain arrays instead of series

`GWSeries` was removed. Every function takes and returns plain arrays; see
[Arrays and FFTs](arrays.md) for layouts and conventions.

| Before | After |
|---|---|
| `parent(hphc(x, θ, g))` | `hphc(x, θ, g)` |
| `hphc!(series, θ, g)` | `hphc!(matrix, x, θ, g)` |
| `h = hphc(θ, g; dt)` | `(; t, h) = hphc(θ, g; dt)` |
| `hphc(f, θ, FourierTransformed(g); ntimes)` | `hphc(f, θ, FourierTransformed(g; ntimes))` |
| `project(series, θ, network; start_time)` | `project(matrix, θ, network; frequencies, start_time)` |
| `NoiseMetric((; H1 = S₁, L1 = S₂), df)` | `NoiseMetric((S₁, S₂), df)` |
| `metric[:H1]` | `metric[1]` |
| `fisher(...)[row = At(:mass_1), column = At(:phase)]` | Position in `parameters`, such as `Γ[1, 2]` |
| `rfft(series)`, `irfft(series)` | `dt .* rfft(x, 1)`, `irfft(h, n, 1) ./ dt` |
| `taper(PlanckWindow(x; start_width, end_width), x)` | `AbstractWaveforms.planck_window(n, dt; start_width, end_width) .* x` |

## Noise metric constructor

| Before | After |
|---|---|
| `NoiseMetric(W, df)` | `NoiseMetric(; W, df)`, or `NoiseMetric(S, df)` from the PSD |

The positional argument is now the one-sided PSD `S`. A real whitening factor passed
positionally does not throw: it is read as a PSD and gives wrong results.

## Detector signal models

`GWInference.DetectorSignal` was removed. Pass any callable `θ -> strain` instead, for example one
that calls `project(hphc(f, θ, generator), θ, network; frequencies = f, start_time)`; see
[Inference](inference.md).

## Removed in favour of an existing function

| Before | After |
|---|---|
| `complex_inner_product(a, b, metric)` | `dot(a, metric, b)` |
| `complex_inner_product(a, b, W, df)` | `dot(a, NoiseMetric(; W, df), b)` |
| `time_delay_from_geocenter(sky, d)` | `time_delay(sky, d)` |
| `load_surrogate`, `load_dynamics`, `load_coorbital` | `PrecessingSurrogate`, `DynamicsSurrogate`, `CoorbitalSurrogate` |
| `year_to_second(t)`, `second_to_year(t)` | `t * JULIAN_YEAR_SEC`, `t / JULIAN_YEAR_SEC` |

## Functions, fields and keywords

| Before | After |
|---|---|
| `minimum_frequency`, `maximum_frequency`, `reference_frequency` | `fmin`, `fmax`, `fref` |
| `time_samples` | `ntimes` |
| `ell_max` | `ℓmax` |

## Functions

| Before | After |
|---|---|
| `noise_weighted_inner_product` | `inner` |
| `optimal_snr_squared` | `optimal_snr²` |
| `greenwich_mean_sidereal_time` | `gmst` |
| `project_fd`, `project_fd!` | `project`, `project!` |
| `is_differentiable`, `is_aligned` | `isdifferentiable`, `isaligned` |
| `wigner_D`, `wigner_D_element` | `wignerD`, `wignerD_element` |
| `source_to_detector_mass(m, z)` | `detector_mass(m, z)` |
| `detector_to_source_mass(m, z)` | `source_mass(m, z)` |

## Mass conversions

The argument order is unchanged.

| Before | After |
|---|---|
| `chirp_mass_and_mass_ratio_to_component_masses` | `masses_from_chirp(ℳ, q)` |
| `total_mass_and_mass_ratio_to_component_masses` | `masses_from_total(M, q)` |
| `component_masses_to_chirp_mass_and_mass_ratio` | `chirp_and_ratio(m₁, m₂)` |
| `component_masses_to_total_mass_and_mass_ratio` | `total_and_ratio(m₁, m₂)` |
| `symmetric_mass_ratio_to_mass_ratio` | `ratio_from_symmetric(η)` |
| `chirp_mass_and_mass_ratio_to_total_mass` | `total_from_chirp(ℳ, q)` |
| `chirp_mass_and_total_mass_to_symmetric_mass_ratio` | `symmetric_from_chirp(ℳ, M)` |
| `mass_1_and_chirp_mass_to_mass_ratio` | `ratio_from_m1(m₁, ℳ)` |
| `mass_2_and_chirp_mass_to_mass_ratio` | `ratio_from_m2(m₂, ℳ)` |

Sample keys and fields keep bilby's names, such as `mass_1` and `theta_jn`.

## Population parameters

| Before | After |
|---|---|
| `α1`, `α2`, `μ1`, `μ2`, `σ1`, `σ2` | `α₁`, `α₂`, `μ₁`, `μ₂`, `σ₁`, `σ₂` |
| `λ0`, `λ1`, `λ2` | `λ₀`, `λ₁`, `λ₂` |
| `δm1`, `δm2`, `m1_low`, `m2_low` | `δm₁`, `δm₂`, `m₁_low`, `m₂_low` |

In the REPL, type `\ell`, `\_0` or `\^2` and press Tab for these symbols.
`distance_ratio` and the propagation keys `xi_0` and `xi_n` were removed. `RedshiftDistribution` ignores
such keys in `params`; multiply Hubble's luminosity distance by your own ratio instead.
