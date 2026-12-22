# GWNoise agent guidance

One-sided PSD/ASD tables and stationary Gaussian noise sampling on plain arrays.

- Keep numerical APIs on plain arrays with no `GWSeries` dependency.
- Represent inactive bins as zeros on full-length grids, never sliced bands.
- Preserve `band_psd` zeroing DC and the last bin (even-length transform assumption; odd-length transforms also drop their last real bin).
- Square ASD before interpolation; reject out-of-coverage evaluation unless explicit fill (`:zero` or `:inf`) is requested.
- Draw random numbers for every bin (including inactive zero-PSD bins) so RNG streams stay aligned across bands. Never reseed caller RNGs.
