# GWDistributions agent guidance

GWDistributions provides Distributions.jl population models following astrogwb.distributions behavior.

- Treat `astrogwb.distributions` as the behavioral reference.
  `test/test_astrogwb_reference.jl` pins JAX x64 values; regenerate from astrogwb's
  environment when semantics change.
- Follow Distributions.jl naming, omitting a `Distribution` suffix where it does.
- Keep Hubble external via the `[sources]` URL in `Project.toml`;
  do not add other cosmology dependencies.
- Preserve `params` as a NamedTuple combining Hubble keys (`H₀`, `Ωₘ`,
  optional `w0`, `wa`) with model keys, so `cosmology(params)` constructs the model.
- Tabulate each redshift distribution's luminosity distance and all-sky volume with
  one `solve(_numeric_cosmology(params); grid = z)`. Use `Hubble.luminosity_distance(sol)`
  and `4π .* comoving_volume_element(sol)`. Off-grid queries stay linear in the table
  (astrogwb `jnp.interp`) and clamp outside the grid.
- `H₀` may be a plain number in km/s/Mpc or a DynamicQuantities quantity; no other field
  supports quantities. `_numeric_cosmology` converts it before numerical work, so tables,
  probabilities and rates stay numeric. Units attach after interpolation, only to
  `luminosity_distance`, `gw_luminosity_distance` and `differential_comoving_volume`.
- Keep the original `params` on the distribution and pass it to rate callbacks. Never pass
  them the converted tuple.
- Keep time-delay lookback on an `AbstractCosmology` and scalar `lookback_time` /
  `age`. Formation redshifts lie above the merger grid, and the reference pins that
  quadrature. Do not pass a `CosmologySolution` into that inversion.
- Use fixed-order Gauss–Legendre quadrature and fixed iteration counts so
  ForwardDiff duals propagate. Adaptive QuadGK is a test-only reference.

See the [README](README.md) for distribution conventions and cosmology usage.
