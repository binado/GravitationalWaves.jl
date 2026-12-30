"""
    PythonWaveforms

Reference waveforms evaluated by upstream Python packages through PythonCall, behind the
`AbstractWaveforms` interface. See [`PySEOBNRGenerator`](@ref) and
[`PyGWSurrogateGenerator`](@ref).
"""
module PythonWaveforms

using AbstractWaveforms: HigherModesWaveformGenerator, TimeDomain, hphc
import AbstractWaveforms:
    approximant,
    fmax,
    fmin,
    fref,
    isdifferentiable,
    mode_angles,
    spherical_modes,
    spin_support
using GWSourceParameters: inverse_mass_ratio
using GWSourceParameters:
    AlignedSpins,
    Bilby,
    CBCParameters,
    NoTides,
    PrecessingSpins,
    QuasiCircular,
    isaligned,
    require,
    spins_to_lal_frame
using PythonCall: Py, pyconvert, pydict, pyimport, pylist

using AbstractWaveforms: polarizations, polarizations!
export polarizations, polarizations!
export PyGWSurrogateGenerator, PySEOBNRGenerator, hphc, spherical_modes

include("gwsurrogate.jl")
include("seobnr.jl")

end
