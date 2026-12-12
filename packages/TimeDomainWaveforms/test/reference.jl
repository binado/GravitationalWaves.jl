using FFTW

# Each LAL call owns its start time. Bind its samples to that exact grid
# before asking the shared TD comparison to evaluate the Julia generator.
struct LALSamples <: AbstractWaveformGenerator
    data::Matrix{Float64}
end
AbstractWaveforms.approximant(::LALSamples) = "LALSimulation"
AbstractWaveforms.minimum_frequency(::LALSamples) = 20.0
AbstractWaveforms.maximum_frequency(::LALSamples) = nothing
AbstractWaveforms.hphc_td(t::AbstractVector, p::NamedTuple, g::LALSamples) = g.data

function compare_lal(g, id, case)
    project = joinpath(@__DIR__, "../../../python")
    script = joinpath(@__DIR__, "reference.py")
    args = [
        case.mass_1_msun, case.mass_2_msun, case.spin_1z, case.spin_2z,
        minimum_frequency(g), reference_frequency(g), case.distance_mpc, case.inclination_rad, case.phase_rad,
    ]
    lines = readlines(`uv run --project $project python $script $args`)
    start = parse(Float64, first(lines))
    dt = 1 / 4096
    p = fd_parameters(case)
    s = hphc_td(g, p; dt)
    @test abs(first(times(s)) - start) < dt
    @test abs(length(times(s)) - (length(lines) - 1)) <= 1
    # Skip the first sample because LAL rounds epochs and stops its frequency
    # inversion at finite tolerance. Keep the original phase and time origin.
    ref = LALSamples(permutedims(reduce(hcat, [parse.(Float64, split(line)) for line in lines[3:end]])))
    t = range(start + dt; step = dt, length = size(ref.data, 1))
    @test g(t, p) ≈ ref.data rtol = 2.0e-4
    return test_reference(g, ref, [(id, case)]; grid = t, target_domain = :td, max_mismatch = 2.0e-8, rtol = 5.0e-4)
end

const BBH_IDS = ("bbh_equal", "bbh_unequal", "bbh_aligned", "bbh_antialigned", "bbh_high_spin", "bbh_high_ratio")
@testset "LALSimulation polarizations" begin
    for (id, case) in applicable_cases(generator; ids = BBH_IDS)
        @testset "$id" begin
            compare_lal(generator, id, case)
        end
    end
end
