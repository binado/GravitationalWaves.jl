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
- Tabulate each redshift distribution's all-sky volume with one
  `solve(ustrip(cosmology(params)); grid = z)` and `4π .* comoving_volume_element(sol)`.
- Distances are Hubble's job. This package adds only the modified-propagation factor,
  `distance_ratio`; do not wrap Hubble's distance or volume functions.
- `H₀` may be a plain number in km/s/Mpc or a DynamicQuantities quantity; no other field
  supports quantities. `ustrip(cosmology(params))` converts it before numerical work, and every
  result of this package is a plain number.
- Keep the original `params` on the distribution and pass it to rate callbacks. Never pass
  them the converted tuple.
- Compute time-delay lookback with Hubble's scalar `lookback_time` on the cosmology. Formation
  redshifts lie above the merger grid, and the reference pins that quadrature. Invert with
  `redshift_at_lookback_time(sol, t)`, where the solution only supplies the cached age.
- Use fixed-order Gauss–Legendre quadrature so ForwardDiff duals propagate. Adaptive
  QuadGK is a test-only reference.

See the [README](README.md) for distribution conventions and cosmology usage.
