"""
    PythonWaveforms

Reference waveforms evaluated by upstream Python packages through PythonCall, behind the
`AbstractWaveforms` interface. See [`PySEOBNRGenerator`](@ref).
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
using GWSourceParameters:
    AlignedSpins,
    CBCParameters,
    NoTides,
    QuasiCircular,
    source_parameters
using PythonCall: Py, pyconvert, pydict, pyimport, pylist

export PySEOBNRGenerator, hphc, spherical_modes

include("seobnr.jl")

end
