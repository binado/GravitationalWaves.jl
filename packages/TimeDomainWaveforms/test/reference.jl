using FFTW

# Each LAL call owns its start time. Bind its samples to that exact grid
# before asking the shared TD comparison to evaluate the Julia generator.
struct LALSamples <: AbstractWaveformGenerator
    data::Matrix{Float64}
end
AbstractWaveforms.approximant(::LALSamples) = "LALSimulation"
AbstractWaveforms.minimum_frequency(::LALSamples) = 20.0
AbstractWaveforms.maximum_frequency(::LALSamples) = nothing
AbstractWaveforms.domain(::LALSamples) = AbstractWaveforms.TimeDomain
AbstractWaveforms.hphc(
    ::Type{TimeDomain},
    t::AbstractVector,
    p::NamedTuple,
    g::LALSamples,
) = g.data

function compare_lal(g, id, case)
    project = joinpath((@__DIR__), "../../../python")
    script = joinpath((@__DIR__), "reference.py")
    args = [
        case.mass_1_msun,
        case.mass_2_msun,
        case.spin_1z,
        case.spin_2z,
        minimum_frequency(g),
        reference_frequency(g),
        case.distance_mpc,
        case.inclination_rad,
        case.phase_rad,
    ]
    lines = readlines(`uv run --project $project python $script $(approximant(g)) $args`)
    start = parse(Float64, first(lines))
    dt = 1 / 4096
    p = fd_parameters(case)
    s = hphc(p, g; dt)
    @test abs(first(times(s)) - start) < dt
    @test abs(length(times(s)) - (length(lines) - 1)) <= 1
    # Skip the first sample because LAL rounds epochs and stops its frequency
    # inversion at finite tolerance. Keep the original phase and time origin.
    samples = permutedims(reduce(
        hcat,
        [parse.(Float64, split(line)) for line in lines[3:end]],
    ))
    ref = LALSamples(samples[:, 1:2])
    t = range(start + dt; step = dt, length = size(ref.data, 1))
    @test hphc(t, p, g) ≈ ref.data rtol = 2.0e-4
    if g isa IMRPhenomTHM
        r = spherical_modes(t, p, g)
        for j in 1:2:length(r.mode_indices)
            expected = complex.(samples[:, j + 2], samples[:, j + 3])
            @test r.modes[:, j] ≈ expected rtol = 6.0e-4
        end
    end
    return test_reference(
        g,
        ref,
        [(id, case)];
        grid = t,
        max_mismatch = 2.0e-8,
        rtol = 5.0e-4,
    )
end

const BBH_IDS = (
    "bbh_equal",
    "bbh_unequal",
    "bbh_aligned",
    "bbh_antialigned",
    "bbh_high_spin",
    "bbh_high_ratio",
)
@testset "LALSimulation polarizations" begin
    for g in (generator, higher), (id, case) in applicable_cases(g; ids = BBH_IDS)
        @testset "$(approximant(g)) $id" begin
            compare_lal(g, id, case)
        end
    end
end
