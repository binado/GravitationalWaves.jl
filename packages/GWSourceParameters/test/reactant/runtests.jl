using GWSourceParameters
using GWSourceParameters: require
using Reactant
using Test

Reactant.set_default_backend("cpu")

function components(θ)
    p = CBCParameters(Bilby(), θ)
    return (p.mass_1, p.mass_2, p.luminosity_distance, p.spins.chi_1, p.spins.chi_2)
end

# Narrow precessing coordinates with exactly aligned spins inside compiled code.
function narrowed(θ)
    p = CBCParameters(Bilby(), θ)
    spins = AlignedSpins(p.spins)
    NoTides(p.tides)
    QuasiCircular(p.orbit)
    return (spins.chi_1, spins.chi_2)
end

host(x) = map(Float64, x)

const SAMPLE = (;
    chirp_mass = 28.0,
    mass_ratio = 0.8,
    luminosity_distance = 400.0,
    theta_jn = 0.3,
    phase = 1.0,
)

@testset "traced sources" begin
    θ = merge(SAMPLE, (; chi_1 = 0.2, chi_2 = -0.1, ra = 1.2))
    traced = Reactant.to_rarray(θ; track_numbers = true)
    @test all(host(@jit components(traced)) .≈ components(θ))

    # Redundant coordinates: the consistency check is skipped for traced values.
    redundant = merge(θ, (; total_mass = 65.0))
    traced = Reactant.to_rarray(redundant; track_numbers = true)
    @test all(host(@jit components(traced)) .≈ components(θ))
end

@testset "traced narrowing" begin
    θ = merge(
        SAMPLE,
        (;
            a_1 = 0.3,
            a_2 = 0.2,
            tilt_1 = Float64(π),
            tilt_2 = 0.0,
            lambda_1 = 0.0,
            eccentricity = 0.0,
        ),
    )
    traced = Reactant.to_rarray(θ; track_numbers = true)
    @test host(@jit narrowed(traced)) == narrowed(θ) == (-0.3, 0.2)
end

@testset "host values are still checked" begin
    @test_throws ArgumentError require(false, "message")
    @test_throws ArgumentError AlignedSpins(1.5, 0.0)
    @test_throws ArgumentError AlignedSpins(Reactant.ConcreteRNumber(1.5), 0.0)
end
