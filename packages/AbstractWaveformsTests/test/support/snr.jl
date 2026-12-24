# Shared optimal-SNR setup for tagged package acceptance tests. Needs AbstractWaveformsTests,
# GWNoise and GWMatchedFiltering in the including environment.
using AbstractWaveformsTests: detector_whitening
using GWNoise, GWMatchedFiltering

const PSD_NAMES = (:ET_000A_18_ETD_hlf, :cosmic_explorer_strain)
# A fixed response with both polarizations observable; geometry is not differentiated.
project_strain(h) = 0.7 .* h[:, 1] .+ 0.3 .* h[:, 2]

# One-sided PSDs in strain²/Hz read through GWNoise with log-log interpolation. The analysis band is
# 20–512 Hz intersected with table and grid coverage; only active bins are interpolated, and bins
# outside the band, including DC, and the last bin are zero.
#
# Returns the `(nf, 1)` whitening factor; the caller passes `step(f)` alongside it.
function snr_whitening(f, name)
    curve = InterpolatedPSD(psd_path(name), ' '; interpolation = :loglog)
    return detector_whitening(
        f,
        curve;
        nchannels = 1,
        fmin = 20.0,
        fmax = min(512.0, last(f)),
    )
end
