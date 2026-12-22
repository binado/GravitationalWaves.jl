"""
    HigherModesWaveformGenerator{D <: AbstractDomain} <: AbstractWaveformGenerator{D}

Generator that provides [`spherical_modes`](@ref) in domain `D` and inherits
[`polarizations`](@ref), H = Σ ₋₂Yₗₘ hₗₘ = hplus - im * hcross, at the angles of
[`mode_angles`](@ref).
The inherited methods accept whatever [`waveform_parameters`](@ref) accepts, prepare once, and
pass the prepared value to `spherical_modes` and `mode_angles`. Labels and matrix dimensions are
assumed to satisfy the `spherical_modes` contract and are not revalidated. Backends document
their frame and reference phase.
"""
abstract type HigherModesWaveformGenerator{D <: AbstractDomain} <:
    AbstractWaveformGenerator{D} end

"""
    spherical_modes(t, params, generator) -> (; t, mode_indices, modes)
    spherical_modes(params, generator; dt) -> (; t, mode_indices, modes)
    spherical_modes(f, params, generator) -> (; mode_indices, positive, negative)

Complex spin-weight -2 spherical-harmonic modes hₗₘ of the strain, in a fixed inertial frame,
normalized by luminosity distance. Summed at [`mode_angles`](@ref) they give the polarizations
of the same `params`.
The generator's [`domain`](@ref) determines the units of the coordinates and the result.
`mode_indices` is a nonempty ordered tuple of unique signed `(l,m)` labels with `2 ≤ l ≤ 5`, and
matrices have shape `(sample, mode)`.

Time domain: `t` holds peak-relative seconds and may be irregular, or `dt` samples the model's
own span. A generator with `hphc(params, generator; dt)` needs the second form.

Frequency domain: `positive[i,j]` is h̃ⱼ(f[i]) and `negative[i,j]` is h̃ⱼ(-f[i]) on the nonnegative
uniform grid `f`, in the same row order. Both are needed because the modes are complex in time.
DC entries agree. Both branches vanish outside configured frequency bounds and intrinsic model
support.

Reference phase belongs in the modes by default; a backend may override [`mode_angles`](@ref).
The modes exclude the observer's inclination, so one evaluation serves many viewing angles,
provided the parameters describe the source without reference to the line of sight. Where they do
not, as for precessing binaries whose `phase` is measured from the line of sight, the modes may
depend on it and the backend documents this.
"""
function spherical_modes end

"""
    mode_angles(params, generator) -> (theta, phi)

Observer angles in the mode frame. Defaults to `(params.theta_jn, 0)`; the reference
phase is included in the modes. Backends may override this convention, and must do so when their
prepared parameters have no `theta_jn` property. Aligned-spin quadrupole assembly uses `theta`
as the inclination and ignores `phi`.
"""
mode_angles(
    params,
    ::Union{HigherModesWaveformGenerator, AlignedSpinQuadrupolarWaveformGenerator},
) = (params.theta_jn, zero(params.theta_jn))

"""
    mode_sum(modes, mode_indices, theta, phi)

Assemble complex strain H = Σ ₋₂Yₗₘ(theta,phi) hₗₘ from `(sample, mode)` complex
modes. Compute angles once and accumulate without weighted-array intermediates.
Mode labels and matrix dimensions are assumed to satisfy the waveform mode contract.
The azimuth `phi` is the actual mode-frame viewing angle.
"""
function mode_sum(modes::AbstractMatrix, labels, theta, phi)
    theta, phi = promote(float(theta), float(phi))
    coefficients = mode_coefficients(labels, theta, phi)
    return sum_modes(modes, coefficients)
end

function sum_modes(modes, coefficients)
    T = promote_type(eltype(modes), eltype(coefficients))
    h = zeros(T, size(modes, 1))
    for j in eachindex(coefficients)
        y = coefficients[j]
        for k in eachindex(h)
            h[k] += y * modes[k, j]
        end
    end
    return h
end

function polarizations(
    t::AbstractVector{<:Real},
    params,
    g::HigherModesWaveformGenerator{TimeDomain},
)
    t isa Union{TimeSeries, FrequencySeries} &&
        throw(ArgumentError(
            "polarizations expects raw time coordinates; pass times(series)",
        ))
    p = waveform_parameters(g, params)
    return assemble_td(spherical_modes(t, p, g), p, g)
end

function assemble_td(r, params, g)
    theta, phi = mode_angles(params, g)
    h = sum_modes(r.modes, mode_coefficients(r.mode_indices, theta, phi))
    return hcat(real.(h), -imag.(h))
end

function hphc(params, g::HigherModesWaveformGenerator{TimeDomain}; dt)
    isfinite(dt) && dt > 0 || throw(ArgumentError("dt must be finite and positive"))
    p = waveform_parameters(g, params)
    r = spherical_modes(p, g; dt)
    return TimeSeries(
        assemble_td(r, p, g);
        start_time = first(r.t),
        sampling_interval = dt,
        channels = (:plus, :cross),
    )
end

function polarizations(
    f::AbstractRange{<:Real},
    params,
    g::HigherModesWaveformGenerator{FrequencyDomain},
)
    p = waveform_parameters(g, params)
    r = spherical_modes(f, p, g)
    theta, phi = mode_angles(p, g)
    coefficients = mode_coefficients(r.mode_indices, theta, phi)
    hp = sum_modes(r.positive, coefficients)
    hn = sum_modes(r.negative, coefficients)
    return hcat((hp .+ conj.(hn)) ./ 2, (im .* (hp .- conj.(hn))) ./ 2)
end
