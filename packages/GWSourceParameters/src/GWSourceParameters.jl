"""
    GWSourceParameters

Conversions between gravitational-wave source parameters (masses, spins, frames),
following bilby's names and conventions. Everything is generic over `Number`, so the
functions work with automatic differentiation. StaticArrays is the only dependency.
Physical inputs must be real-valued; accepting Number accommodates traced real scalars.

Masses follow bilby's convention `mass_1 ≥ mass_2` and `mass_ratio = mass_2 / mass_1 ≤ 1`.
"""
module GWSourceParameters

using StaticArrays: @SMatrix, SVector

export inverse_mass_ratio
export chirp_mass, total_mass, mass_ratio, symmetric_mass_ratio, reduced_mass
public masses_from_total,
    masses_from_chirp,
    total_from_chirp,
    symmetric_from_chirp,
    ratio_from_symmetric,
    ratio_from_m1,
    ratio_from_m2
export detector_mass, source_mass
public chirp_and_ratio, total_and_ratio
export effective_spin,
    effective_precessing_spin,
    isaligned,
    aligned_spins_to_lal_frame,
    transform_precessing_initial_conditions,
    spins_to_lal_frame
export convert_parameters, InconsistentParametersError
export Bilby, Catalog, Symbolic
public require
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

include("constants.jl")
include("require.jl")
include("masses.jl")
include("mass_coordinates.jl")
include("spins.jl")
include("frames.jl")
include("convert.jl")
include("parameters.jl")
include("conventions.jl")

end
