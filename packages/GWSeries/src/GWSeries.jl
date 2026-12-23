"""Uniform sampled DimensionalData matrices with reconstructible grids and physical AbstractFFTs transforms."""
module GWSeries

import AbstractFFTs
using AbstractFFTs: irfft, rfft
import TimeseriesBase: Timeseries, freqs, times
using TimeseriesBase: AbstractToolsArray, duration, samplingperiod, samplingrate
using TimeseriesBase: Var, 𝑓, 𝑡
import DimensionalData as DD
using DimensionalData: AbstractDimArray, DimArray, Dimension, dimnum, dims, lookup, rebuild
using DimensionalData: var"..", At, Dimensions, Near, NoMetadata, NoName
using DimensionalData.Lookups:
    Categorical,
    ForwardOrdered,
    Points,
    Regular,
    Sampled,
    Unordered
using LinearAlgebra: Adjoint, LinearAlgebra, Transpose, mul!

export AbstractSeries, TimeSeries, FrequencySeries, grid_metadata, flatten
export 𝑡, 𝑓, Var, TimeGrid, SpectralGrid
# DimensionalData selectors, so `x[Var = At(:H1)]` needs no extra import.
export At, Near, var".."
export epoch,
    start_time,
    reference_time,
    timeshift,
    channels,
    nsamples,
    times,
    frequencies,
    sampling_interval,
    sampling_frequency,
    frequency_spacing,
    time_samples
# Re-exported from TimeseriesBase, which defines `duration` as `last(times) - first(times)`.
export duration, samplingrate, samplingperiod
public fft_period
public check_data,
    check_same_grid,
    check_same_frequency_grid,
    check_compatible,
    check_fourier_domain
export minimum_frequency, maximum_frequency, frequency_bins, crop, pad
# Re-exported from AbstractFFTs, so transforming a series needs only a loaded backend.
export rfft, irfft
export PlanckWindow, apply_window, apply_window!

# Construction helpers that dependent packages build prepared objects from.
public time_metadata,
    frequency_metadata,
    metadata_value,
    channel_order,
    check_coordinate,
    ChannelNames

include("grid_common.jl")
include("grids.jl")
include("dims.jl")
include("series.jl")
include("dd_compat.jl")
include("grid_operations.jl")
include("windows.jl")
include("fourier.jl")

end
