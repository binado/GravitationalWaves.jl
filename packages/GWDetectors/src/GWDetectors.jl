module GWDetectors

import TOML
import GWSeries
using GWSeries: FrequencySeries, channels, epoch, frequencies, grid_metadata

using LinearAlgebra: cross, dot
using StaticArrays: @SMatrix, SVector

export Detector,
    detectors,
    sensitivities,
    detector_tensor,
    greenwich_mean_sidereal_time,
    antenna_pattern,
    time_delay_from_geocenter,
    time_delay,
    light_travel_time,
    project_fd,
    project_fd!

const C_SI = 299792458

include("geometry.jl")
include("builtins.jl")
include("sensitivity.jl")
include("sidereal.jl")
include("response.jl")

end
