"""
    LALWaveforms

Frequency- and time-domain compact-binary waveforms from LALSimulation, called directly
through `ccall` with bilby's parameter names, units and parameter conversions. A
[`LALWaveformGenerator`](@ref) implements the `AbstractWaveforms` interface shared with
`FrequencyDomainWaveforms`.

The LAL shared libraries are not bundled: point the package at them with the
`LALWAVEFORMS_LIBDIR` environment variable, [`set_libdir!`](@ref) or
[`set_libdir_from_python!`](@ref).
"""
module LALWaveforms

using GWSourceParameters:
    MSUN_SI,
    PC_SI,
    aligned_spins_to_lal_frame,
    isaligned,
    require,
    source_parameters
using GWSourceParameters:
    AbstractOrbit,
    AbstractSpins,
    AbstractTides,
    AlignedSpins,
    CBCParameters,
    Eccentric,
    NoTides,
    PrecessingSpins,
    QuasiCircular,
    Tides
using AbstractWaveforms:
    AbstractDomain,
    AbstractPreparedParameters,
    AbstractWaveformGenerator,
    FourierTransformed,
    check_frequency_grid,
    frequency_bounds,
    hphc!
import AbstractWaveforms: FrequencyDomain, TimeDomain, domain
import AbstractWaveforms:
    approximant,
    fmax,
    fmin,
    fref,
    hphc,
    isdifferentiable,
    polarizations,
    spin_support,
    supports_tides,
    waveform_parameters
using Libdl
using Preferences

export domain, TimeDomain, FrequencyDomain
export LALWaveformGenerator, LALError, set_libdir!, set_libdir_from_python!
export AbstractWaveformGenerator, hphc, hphc!, FourierTransformed, waveform_parameters
export approximant, fref, fmin, fmax
export spin_support, supports_tides, isdifferentiable
export CBCParameters,
    AbstractSpins,
    AlignedSpins,
    PrecessingSpins,
    AbstractTides,
    NoTides,
    Tides,
    AbstractOrbit,
    QuasiCircular,
    Eccentric

include("types.jl")
include("library.jl")
include("errors.jl")
include("generator.jl")
include("parameters.jl")
include("conversion.jl")
include("fd.jl")
include("td.jl")

end
