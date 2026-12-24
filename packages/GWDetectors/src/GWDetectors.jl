module GWDetectors

import TOML
import GWSeries
using GWSeries: FrequencySeries, channels, frequencies, grid_metadata

using LinearAlgebra: cross, dot
using StaticArrays: SVector

export Detector,
    detectors,
    sensitivities,
    detector_tensor,
    gmst,
    antenna_pattern,
    time_delay,
    light_travel_time,
    project,
    project!

const C_SI = 299792458

include("geometry.jl")
include("builtins.jl")
include("sensitivity.jl")
include("sidereal.jl")
include("response.jl")

end
