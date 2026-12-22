# GWDetectors agent guidance

MIT-licensed interferometer geometry, antenna factors, arrival delays, and FD projection.

- Keep shipped code, tables, and fixtures strictly free of LAL-derived implementations, copied LAL constants, and LAL-generated references (MIT relicensing, issue #182). Bilby comparisons are interoperability checks only, never oracles (its timing and delay share LAL ancestry). Independent oracles use Astropy (`IAU1982`, `delta_ut1_utc = 0`, network downloads disabled) and plain NumPy/math.
- K1 provenance gap: primary source JGW-G1503824 is access-restricted and unverified; built-in K1 uses secondary compilation LIGO-T970130-v4 App. D. Never claim primary confirmation or invent citations.
- Do not renormalize Cartesian arm vectors. Arm lengths are metadata only and never enter the long-wavelength response tensor.
- Keep whole and fractional GPS seconds separate in GMST, and subtract destination `reference_time` / `start_time` before adding small arrival delays or source epochs to preserve sub-microsecond precision at GPS-scale epochs.
- Keep metadata, frequency, and epoch configuration fixed for AD. `check=false` bypasses geometry value validation for prevalidated differentiated inputs while retaining size/type checks. Test GPS derivatives away from integer-second rounding boundaries and leap transitions.
