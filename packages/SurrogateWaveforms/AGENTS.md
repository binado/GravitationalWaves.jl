# SurrogateWaveforms agent guidance

Differentiable time-domain port of the NRSur7dq4 family with upstream `gwsurrogate` as reference.

- The goal is a small mismatch with `gwsurrogate` in ET and CE noise, not pointwise parity.
- The model is fitted at fixed nodes. Keep the solver steps on them: evaluations elsewhere cost four times as much. Keep `conserve_spins`, without which the spin magnitudes drift out of the trained range.
- AD backends must not differentiate through the solver in reverse: everything it needs goes through `evolve`, and its derivatives through `evolve_jacobian`.
- Mooncake cannot differentiate FastInterpolations: splines on the waveform path go through `spline_columns` and `spline_root`, which have rules in the extension. The rules treat the knots as constants.
- Intentionally retain the corrected natural spline in the final interval of short knot windows; do not copy `gwsurrogate`'s `hunt` last-interval bug.
- Store model data in flat integer-indexed vectors read with plain loops (no `Dict`, closures, or generators over loaded arrays) for AD performance and rule compilation.
- Avoid branches on differentiated values inside recurrences, use `element_type` (not `eltype`) for mixed dual/float spin tuples (`eltype` yields an abstract `Union`), and preserve `guarded_sqrt` zero-spin guards.
- Preserve LAL source-frame inertial modes, with viewing angles `(iota, π/2 - phase)`. Precessing modes depend on `theta_jn` and `phase` through bilby's spin angles; aligned modes do not.
- `PrecessingGenerator` takes CBC parameters only. Keep the ratio (`mass_1 / mass_2`) and spin-frame conversion in `src/parameters.jl`, keep rejecting the old Cartesian keys there, and leave Cartesian spins to the dimensionless kernels and private test helpers. Test fixtures must not convert frames with `GWSourceParameters`.
