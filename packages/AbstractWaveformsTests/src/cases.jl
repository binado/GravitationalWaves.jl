const FIELDS = (
    :mass_1_msun,
    :mass_2_msun,
    :spin_1x,
    :spin_1y,
    :spin_1z,
    :spin_2x,
    :spin_2y,
    :spin_2z,
    :distance_mpc,
    :inclination_rad,
    :phase_rad,
    :lambda_1,
    :lambda_2,
)
const SURROGATE_FIELDS = FIELDS[1:11]

"""
    load_cases(path = <bundled parameters.csv>)

Read the shared physical-parameter table as `Dict(id => NamedTuple)`. Masses are solar masses,
distances Mpc, angles radians, and spins dimensionless Cartesian components in the LAL source frame.
"""
function load_cases(path = joinpath((@__DIR__), "..", "data", "parameters.csv"))
    lines = readlines(path)
    split(first(lines), ',') == ["id"; string.(FIELDS)...] ||
        error("unexpected waveform CSV schema")
    cases = Dict{String, NamedTuple{FIELDS, NTuple{13, Float64}}}()
    for line in lines[2:end]
        row = split(line, ',')
        length(row) == 14 || error("expected 14 columns")
        id = String(row[1])
        isempty(id) && error("empty case ID")
        haskey(cases, id) && error("duplicate case ID: $id")
        p = NamedTuple{FIELDS}(Tuple(parse.(Float64, row[2:end])))
        all(isfinite, p) || error("nonfinite case: $id")
        p.mass_1_msun >= p.mass_2_msun > 0 || error("unordered masses: $id")
        p.distance_mpc > 0 || error("nonpositive distance: $id")
        sum(abs2, (p.spin_1x, p.spin_1y, p.spin_1z)) <= 1 || error("invalid spin: $id")
        sum(abs2, (p.spin_2x, p.spin_2y, p.spin_2z)) <= 1 || error("invalid spin: $id")
        p.lambda_1 >= 0 && p.lambda_2 >= 0 || error("negative tides: $id")
        cases[id] = p
    end
    return cases
end

const DEFAULT_CASES = Ref{Dict{String, NamedTuple{FIELDS, NTuple{13, Float64}}}}()

"""The bundled cases, loaded once on first use."""
function default_cases()
    isassigned(DEFAULT_CASES) || (DEFAULT_CASES[] = load_cases())
    return DEFAULT_CASES[]
end

has_transverse_spin(p) = !all(iszero, (p.spin_1x, p.spin_1y, p.spin_2x, p.spin_2y))
has_spin(p) = has_transverse_spin(p) || !iszero(p.spin_1z) || !iszero(p.spin_2z)

function supports_case(g, p)
    support = spin_support(g)
    support === :precessing && return true
    support === :aligned && return !has_transverse_spin(p)
    return !has_spin(p)
end

"""
    applicable_cases(generators..., cases = default_cases(); ids = nothing)

Sorted `(id, case)` pairs that every given generator supports, judged by `spin_support`:
`:none` keeps only non-spinning rows, `:aligned` drops rows with transverse spin. Generators do not
declare a valid parameter range, so pass `ids` to restrict the rows to those a model covers
(a surrogate calibrated for mass ratios up to 4 cannot evaluate a neutron-star row).
"""
applicable_cases(g::AbstractWaveformGenerator, gs...; kwargs...) = applicable_cases(
    (g, gs...),
    default_cases();
    kwargs...,
)
applicable_cases(
    g::AbstractWaveformGenerator,
    cases::AbstractDict;
    kwargs...,
) = applicable_cases((g,), cases; kwargs...)
function applicable_cases(gs::Tuple, cases::AbstractDict = default_cases(); ids = nothing)
    ids === nothing ||
        (missing_ids = setdiff(ids, keys(cases))) |> isempty ||
        throw(ArgumentError("unknown case IDs: $(sort!(collect(missing_ids)))"))
    return [
        (id, p)
        for (id, p) in sort!(collect(cases); by = first)
        if (ids === nothing || id in ids) && all(g -> supports_case(g, p), gs)
    ]
end

"""Aligned-spin parameters with bilby names; throws for rows with transverse spin."""
function fd_parameters(p)
    has_transverse_spin(p) &&
        throw(ArgumentError("FD fixtures must have no transverse spins"))
    return (
        mass_1 = p.mass_1_msun,
        mass_2 = p.mass_2_msun,
        a_1 = abs(p.spin_1z),
        a_2 = abs(p.spin_2z),
        tilt_1 = p.spin_1z < 0 ? Float64(π) : 0.0,
        tilt_2 = p.spin_2z < 0 ? Float64(π) : 0.0,
        luminosity_distance = p.distance_mpc,
        theta_jn = p.inclination_rad,
        phase = p.phase_rad,
    )
end

"""Surrogate parameters: total mass, q = m1/m2, Cartesian spins, inclination and reference phase."""
function surrogate_parameters(p)
    return (
        total_mass = p.mass_1_msun + p.mass_2_msun,
        mass_ratio = p.mass_1_msun / p.mass_2_msun,
        spin_1 = (p.spin_1x, p.spin_1y, p.spin_1z),
        spin_2 = (p.spin_2x, p.spin_2y, p.spin_2z),
        luminosity_distance = p.distance_mpc,
        inclination = p.inclination_rad,
        phi_ref = p.phase_rad,
    )
end

"""
    scaled_coordinates(p; precessing = false) -> (x, scales)

Dimensionless coordinates for differentiation: masses and distance are divided by their fixture
values, spins and angles are untouched. This avoids polar spin-coordinate singularities at zero spin.
"""
function scaled_coordinates(p; precessing = false)
    x = precessing ?
        collect(values(p))[1:11] :
        [
            p.mass_1_msun,
            p.mass_2_msun,
            p.spin_1z,
            p.spin_2z,
            p.distance_mpc,
            p.inclination_rad,
            p.phase_rad,
        ]
    scales = ones(length(x))
    scales[1:2] .= x[1:2]
    scales[end - 2] = p.distance_mpc
    return x ./ scales, scales
end

"""Map scaled aligned-spin coordinates to bilby parameters. Tilt is fixed at preparation so the differentiated amplitude is smooth through zero."""
function fd_adapter(p, scales)
    s1 = p.spin_1z < 0 ? -1.0 : 1.0
    s2 = p.spin_2z < 0 ? -1.0 : 1.0
    return z -> begin
        x = z .* scales
        (
            mass_1 = x[1],
            mass_2 = x[2],
            a_1 = s1 * x[3],
            a_2 = s2 * x[4],
            tilt_1 = s1 < 0 ? Float64(π) : 0.0,
            tilt_2 = s2 < 0 ? Float64(π) : 0.0,
            luminosity_distance = x[5],
            theta_jn = x[6],
            phase = x[7],
        )
    end
end
"""Map scaled full-spin coordinates to surrogate parameters."""
surrogate_adapter(scales) = z -> surrogate_parameters(NamedTuple{SURROGATE_FIELDS}(Tuple(
    z .* scales,
)))

"""Map a supported fixture to bilby parameters; precessing angles are synthetic, not a frame inversion."""
function waveform_parameters(g::AbstractWaveformGenerator, p::NamedTuple)
    supports_case(g, p) || throw(ArgumentError("case has unsupported spins"))
    support = spin_support(g)
    base = (;
        mass_1 = p.mass_1_msun,
        mass_2 = p.mass_2_msun,
        luminosity_distance = p.distance_mpc,
        theta_jn = p.inclination_rad,
        phase = p.phase_rad,
    )
    if support === :aligned
        base = merge(base, fd_parameters(p))
    elseif support === :precessing
        a1 = hypot(p.spin_1x, p.spin_1y, p.spin_1z)
        a2 = hypot(p.spin_2x, p.spin_2y, p.spin_2z)
        tilt1 = iszero(a1) ? 0.0 : acos(clamp(p.spin_1z / a1, -1.0, 1.0))
        tilt2 = iszero(a2) ? 0.0 : acos(clamp(p.spin_2z / a2, -1.0, 1.0))
        az1 = iszero(p.spin_1x) && iszero(p.spin_1y) ? 0.0 : atan(p.spin_1y, p.spin_1x)
        az2 = iszero(p.spin_2x) && iszero(p.spin_2y) ? 0.0 : atan(p.spin_2y, p.spin_2x)
        base = merge(
            base,
            (;
                a_1 = a1,
                a_2 = a2,
                tilt_1 = tilt1,
                tilt_2 = tilt2,
                phi_12 = mod(az2 - az1, 2π),
                phi_jl = 0.0,
            ),
        )
    end
    return supports_tides(g) ?
        merge(base, (; lambda_1 = p.lambda_1, lambda_2 = p.lambda_2)) :
        base
end

function coordinate_names(g)
    support = spin_support(g)
    spins = support === :aligned ?
        (:a_1, :a_2) :
        support === :precessing ? (:a_1, :a_2, :tilt_1, :tilt_2, :phi_12, :phi_jl) : ()
    tides = supports_tides(g) ? (:lambda_1, :lambda_2) : ()
    return (:mass_1, :mass_2, spins..., tides..., :luminosity_distance, :theta_jn, :phase)
end

function coordinates(g, p::NamedTuple)
    names = coordinate_names(g)
    values = Float64[getproperty(p, name) for name in names]
    scales = ones(length(values))
    for name in (:mass_1, :mass_2, :luminosity_distance, :lambda_1, :lambda_2)
        i = findfirst(==(name), names)
        i === nothing || iszero(values[i]) || (scales[i] = abs(values[i]))
    end
    return values ./ scales, scales
end

"""Dimensionless coordinates for a generator and supported fixture."""
scaled_coordinates(g::AbstractWaveformGenerator, p::NamedTuple) = coordinates(
    g,
    waveform_parameters(g, p),
)

struct WaveformAdapter{N, P, S}
    names::N
    parameters::P
    scales::S
end
function (adapter::WaveformAdapter)(z)
    values = z .* adapter.scales
    return merge(adapter.parameters, NamedTuple{adapter.names}(Tuple(values)))
end

"""Reconstruct bilby parameters from scaled coordinates, retaining fixed tilts."""
function waveform_adapter(
    g::AbstractWaveformGenerator,
    p::NamedTuple,
    scales::AbstractVector{<:Real},
)
    return WaveformAdapter(coordinate_names(g), waveform_parameters(g, p), scales)
end
