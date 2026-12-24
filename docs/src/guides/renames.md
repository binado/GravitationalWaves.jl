# Renamed functions and keywords

These names changed in one breaking release of every package. The old names were removed
without deprecations: a deprecated function cannot forward a renamed keyword or field.
Results are unchanged, except for the `NoiseMetric` constructor and `DetectorSignal` below.

## Noise metric constructor

| Before | After |
|---|---|
| `NoiseMetric(W, df)` | `NoiseMetric(; W, df)`, or `NoiseMetric(S, df)` from the PSD |

The positional argument is now the one-sided PSD `S`. A real whitening factor passed
positionally does not throw: it is read as a PSD and gives wrong results.

`metric.W` is now a `DimArray` labelled with the known frequencies and channel names. Use
`parent(metric.W)` for the plain array.

## Detector signal models

`GWInference.DetectorSignal` was removed. Pass any callable `θ -> strain` instead, for example one
that calls `project(hphc(f, θ, generator), θ, network; start_time)`; see
[Inference](inference.md). With a `NamedTuple`
network the strain is a `FrequencySeries` rather than a plain matrix; use `parent(h)` where you need
the array.

## Removed in favour of an existing function

| Before | After |
|---|---|
| `complex_inner_product(a, b, metric)` | `dot(a, metric, b)` |
| `complex_inner_product(a, b, W, df)` | `dot(a, NoiseMetric(; W, df), b)` |
| `sampling_interval(x)` | `step(x)` or `samplingperiod(x)` |
| `sampling_frequency(x)` | `samplingrate(x)` |
| `frequency_spacing(h)` | `step(h)` |
| `time_delay_from_geocenter(sky, d)` | `time_delay(sky, d)` |
| `load_surrogate`, `load_dynamics`, `load_coorbital` | `PrecessingSurrogate`, `DynamicsSurrogate`, `CoorbitalSurrogate` |
| `year_to_second(t)`, `second_to_year(t)` | `t * JULIAN_YEAR_SEC`, `t / JULIAN_YEAR_SEC` |

The series constructors still take the keywords `sampling_interval`, `sampling_frequency` and
`frequency_spacing`.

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
| `apply_window`, `apply_window!` | `taper`, `taper!` |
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
