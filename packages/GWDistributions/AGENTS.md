# GWDistributions agent guidance

GWDistributions provides Distributions.jl population models following astrogwb.distributions behavior.

- Treat `astrogwb.distributions` as the behavioral reference.
  `test/test_astrogwb_reference.jl` pins JAX x64 values; regenerate from astrogwb's
  environment when semantics change.
- Follow Distributions.jl naming, omitting a `Distribution` suffix where it does.
- Keep BackgroundCosmology external via the `[sources]` URL in `Project.toml`;
  do not add other cosmology dependencies.
- Preserve `params` as a NamedTuple combining BackgroundCosmology keys (`H₀`, `Ωₘ`,
  optional `w0`, `wa`) with model keys, so `cosmology(params)` constructs the model.
- Tabulate each redshift distribution's luminosity distance and all-sky volume with
  `solve(cosmology(params); grid = z)` and `distance_and_volume_grid` of that
  solution. Off-grid queries stay linear in those tabulated values (astrogwb
  `jnp.interp`) and clamp outside the grid.
- Keep time-delay lookback on an `AbstractCosmology` and scalar `lookback_time` /
  `age`. Formation redshifts lie above the merger grid, and the reference pins that
  quadrature. Do not pass a `CosmologySolution` into that inversion.
- Use fixed-order Gauss–Legendre quadrature and fixed iteration counts so
  ForwardDiff duals propagate. Adaptive QuadGK is a test-only reference.

See the [README](README.md) for distribution conventions and cosmology usage.
