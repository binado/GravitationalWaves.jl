"""Read one-sided spectral densities, sample stationary Gaussian noise and window data segments."""
module GWNoise

using DelimitedFiles: readdlm
using LinearAlgebra: Hermitian, LowerTriangular, PosDefException, cholesky, ishermitian
using Random: AbstractRNG, default_rng, randn
import Random: rand, rand!

export available_psds, psd_path
export InterpolatedPSD, asd
export GaussianNoise, whitening_factor
export AbstractWindow, TophatWindow, HannWindow, SineWindow
public window_weight

include("psd.jl")
include("bundled.jl")
include("arrays.jl")
include("windows.jl")

end
