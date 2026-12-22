# SurrogateWaveforms agent guidance

Differentiable time-domain port of the NRSur7dq4 family with upstream `gwsurrogate` as reference.

- Intentionally retain the corrected natural spline in the final interval of short knot windows; do not copy `gwsurrogate`'s `hunt` last-interval bug.
- Store model data in flat integer-indexed vectors read with plain loops (no `Dict`, closures, or generators over loaded arrays) for AD performance and rule compilation.
- Avoid branches on differentiated values inside recurrences, use `element_type` (not `eltype`) for mixed dual/float spin tuples (`eltype` yields an abstract `Union`), preserve `guarded_sqrt` zero-spin guards, and keep `t_ref` fixed for gradients (`t_ref_from_omega` is only C⁰).
- Preserve LAL source-frame inertial modes, with viewing angles `(iota, π/2 - phase)`. Precessing modes depend on `theta_jn` and `phase` through bilby's spin angles; aligned modes do not.
- `PrecessingGenerator` takes CBC parameters only. Keep the ratio (`mass_1 / mass_2`) and spin-frame conversion in `src/parameters.jl`, keep rejecting the old Cartesian keys there, and leave Cartesian spins to the dimensionless kernels and private test helpers. Test fixtures must not convert frames with `GWSourceParameters`.
