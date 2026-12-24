# GWNoise agent guidance

One-sided PSD/ASD interpolators and stationary Gaussian noise sampling on plain arrays.

- Keep numerical APIs on plain arrays with no `GWSeries` dependency.
- Keep `InterpolatedPSD` callable (`curve(f; outside = :error)`), immutable, and broadcastable as a scalar.
- Callers control the frequency band via `f` (or zero inactive bins, DC, and Nyquist on full-length FFT grids).
- Square ASD before interpolation; reject out-of-coverage evaluation unless explicit fill (`:zero` or `:inf`) is requested.
- Draw random numbers for every bin (including inactive zero-PSD bins) so RNG streams stay aligned across zero masks on the same grid. Never reseed caller RNGs.
