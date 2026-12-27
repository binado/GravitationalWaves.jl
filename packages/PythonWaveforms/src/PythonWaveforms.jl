"""
    PythonWaveforms

Reference waveforms evaluated by upstream Python packages through PythonCall, behind the
`AbstractWaveforms` interface. See [`PySEOBNRGenerator`](@ref).
"""
module PythonWaveforms

using AbstractWaveforms:
    AbstractPreparedParameters,
    HigherModesWaveformGenerator,
    TimeDomain,
    hphc
import AbstractWaveforms:
    approximant,
    fmax,
    fmin,
    fref,
    isdifferentiable,
    mode_angles,
    spherical_modes,
    spin_support,
    waveform_parameters
using GWSourceParameters:
    AlignedSpins,
    CBCParameters,
    NoTides,
    QuasiCircular,
    source_parameters
using PythonCall: Py, pyconvert, pydict, pyimport, pylist

export PySEOBNRGenerator, hphc, spherical_modes, waveform_parameters

include("seobnr.jl")

end
