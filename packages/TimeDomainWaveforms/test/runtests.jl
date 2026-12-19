using Test
using TimeDomainWaveforms
using AbstractWaveforms
using GWParameterConversion
using GWSeries
using ForwardDiff
using AbstractWaveformsTests
using ADTypes: AutoForwardDiff, AutoMooncake
# fatou-ignore unused-import: registers the FFT backend used below
using FFTW: FFTW
# fatou-ignore unused-import: registers the Mooncake backend used below
using Mooncake: Mooncake

const params = (
    mass_1 = 40.0,
    mass_2 = 25.0,
    chi_1 = 0.3,
    chi_2 = -0.15,
    theta_jn = 0.7,
    phase = 0.4,
    luminosity_distance = 500.0,
)
const grid = -0.15:(1 / 4096):0.05
const generator = IMRPhenomT(reference_frequency = 30.0)

@testset "Early inspiral frequency inversion" begin
    td = TimeDomainWaveforms
    p = merge(params, (; mass_1 = 5.0, mass_2 = 5.0, chi_1 = 0.0, chi_2 = 0.0))
    model = td.model(td.binary(p), IMRPhenomT(minimum_frequency = 20.0))
    @test td.frequency(model.start, model.ph) / (2pi * model.seconds) ≈ 20.0

    # Straddle the first TaylorT3 collocation point at fixed peak time.
    early = -5 / (model.ph.eta * td.THETA_CP[1]^8)
    f = td.frequency(early, model.ph) / (2pi * model.seconds)
    below = IMRPhenomT(reference_frequency = f - 1.0e-9)
    above = IMRPhenomT(reference_frequency = f + 1.0e-9)
    @test AbstractWaveforms.hphc(TimeDomain, [0.0], p, below) ≈
        AbstractWaveforms.hphc(TimeDomain, [0.0], p, above) rtol = 1.0e-6
end

@testset "IMRPhenomT interface" begin
    g = generator
    test_modes_td_contract(g; params, times = grid)
    @test domain(g) == TimeDomain
    @test is_differentiable(g)
    @test validate_parameters(grid, params, g) === nothing
    @test_throws ArgumentError validate_parameters(
        grid,
        merge(params, (lambda_1 = 1.0,)),
        g,
    )
    grid32 = range(Float32(first(grid)); step = Float32(step(grid)), length = length(grid))
    @test validate_parameters(grid32, params, g) === nothing
    @test_throws ArgumentError validate_parameters(
        grid32,
        merge(params, (lambda_1 = 1.0,)),
        g,
    )
    h = @inferred hphc(grid, params, g)
    @test h == hphc(grid, CBCParameters(params), g)
    # Evaluation ignores sky and time keys shared with detector projection; validation does not.
    sky = (; ra = 1.2, dec = -0.4, psi = 0.7, geocent_time = 1126259462.25)
    @test @inferred(hphc(grid, merge(params, sky), g)) == h
    @test_throws ArgumentError validate_parameters(grid, merge(params, sky), g)
    @test size(h) == (length(grid), 2)
    @test hphc(grid, merge(params, (luminosity_distance = 1000.0,)), g) ≈ h / 2
    @test iszero(AbstractWaveforms.hphc(TimeDomain, [-2.0, 1.0], params, g))
    r = spherical_modes(grid, params, g)
    @test r.mode_indices == ((2, 2), (2, -2))
    @test r.modes[:, 2] == conj.(r.modes[:, 1])
    s = hphc(params, g; dt = 1 / 4096)
    @test channels(s) == (:plus, :cross)
    @test parent(hphc(CBCParameters(params), g; dt = 1 / 4096)) == parent(s)
    @test parent(s) ≈ hphc(times(s), params, g)
    @test parent(hphc(collect(times(s)), params, g)) ≈ parent(s)
    @test parent(hphc(collect(times(s)), CBCParameters(params), g)) ≈ parent(s)
end

const higher = IMRPhenomTHM(reference_frequency = 30.0)
@testset "IMRPhenomTHM modes" begin
    test_modes_td_contract(higher; params, times = grid)
    r = @inferred spherical_modes(grid, params, higher)
    @test r.modes[:, 1:2] == spherical_modes(grid, params, generator).modes
    equal = spherical_modes(grid, fd_parameters(default_cases()["bbh_equal"]), higher)
    for (j, (l, m)) in pairs(r.mode_indices)
        m < 0 && continue
        @test r.modes[:, j + 1] == (-1)^l * conj.(r.modes[:, j])
        if isodd(m)
            @test iszero(equal.modes[:, j])
        end
    end
end

@testset "In-place evaluation reaches the generic fallback" begin
    fallback = which(
        AbstractWaveforms.hphc!,
        Tuple{
            AbstractMatrix,
            Type{TimeDomain},
            AbstractVector{<:Real},
            Any,
            AbstractWaveformGenerator,
        },
    )
    for g in (generator, higher)
        @test which(
            AbstractWaveforms.hphc!,
            Tuple{
                Matrix{Float64},
                Type{TimeDomain},
                typeof(grid),
                typeof(params),
                typeof(g),
            },
        ) ==
            fallback
        expected = hphc(grid, params, g)
        out = fill(NaN, size(expected))
        @test hphc!(out, grid, params, g) === out
        @test out == expected
        series = TimeSeries(fill(NaN, size(expected)), grid, (:plus, :cross))
        @test hphc!(series, params, g) === series
        @test parent(series) == expected
        @test_throws DimensionMismatch hphc!(zeros(length(grid) - 1, 2), grid, params, g)
    end
end

# A 4 s segment sampled at 2048 Hz; the band starts above DC and below the minimum frequency.
const spectral = 16.0:0.25:1024.0

# TD → FD spelled out with GWSeries: model span, optional Planck taper, zero padding,
# physical rfft, band slice, phases referenced to merger and zeros outside the support.
function explicit_band(w, grid, params)
    f, n = grid, 8192
    ht = hphc(params, w.generator; dt = inv(n * step(f)))
    if w.taper !== nothing
        ht = apply_window(
            PlanckWindow(ht; start_width = w.taper[1], end_width = w.taper[2]),
            ht,
        )
    end
    spectrum = to_frequencydomain(pad(ht; after = n - nsamples(ht)))
    rows = round(Int, first(f) / step(f)) .+ eachindex(f)
    @test frequencies(spectrum)[rows] ≈ f
    lo, hi = AbstractWaveforms.frequency_bounds(w, f)
    return parent(spectrum)[rows, :] .*
        cis.(-2π .* f .* start_time(ht)) .*
        (lo .<= f .<= hi)
end

@testset "FourierTransformed PhenomT" begin
    for g in (generator, higher), taper in (nothing, (0.2, 0.0))
        w = FourierTransformed(g; taper)
        test_fourier_transformed_contract(w; params, grid = spectral, time_samples = 8192)
        h = hphc(spectral, params, w; time_samples = 8192)
        @test h ≈ explicit_band(w, spectral, params)
        @test hphc(spectral, CBCParameters(params), w; time_samples = 8192) == h
        @test domain(w) == FrequencyDomain
        @test_throws ArgumentError hphc(params, w; dt = 1 / 4096)
    end
    # The model span (about 0.8 s here) must fit in the segment.
    @test_throws ArgumentError hphc(
        16.0:2.0:1024.0,
        params,
        FourierTransformed(generator);
        time_samples = 1024,
    )
end

binary_parameters(x) = (;
    mass_1 = x[1],
    mass_2 = x[2],
    chi_1 = x[3],
    chi_2 = x[4],
    theta_jn = x[5],
    phase = x[6],
    luminosity_distance = x[7],
)

function strain(x, g = generator)
    return vec(AbstractWaveforms.hphc(
        TimeDomain,
        [-0.12, -0.04, -0.01, 0.003],
        binary_parameters(x),
        g,
    )) *
        1.0e21
end

higher_sum(x) = sum(strain(x, higher))
strain_sum(x) = sum(strain(x))

if "integration" in ARGS
    @testset "fixed-time derivatives" begin
        x = collect(values(params))
        test_gradients(
            higher_sum,
            x;
            backends = (AutoForwardDiff(),),
            rtol = 1.0e-6,
            fd_rtol = 3.0e-5,
        )
        test_gradients(
            strain_sum,
            x;
            backends = (AutoForwardDiff(),),
            rtol = 1.0e-6,
            fd_rtol = 3.0e-5,
        )
        @test all(
            isfinite,
            ForwardDiff.jacobian(strain, [30.0, 30.0, 0.0, 0.0, 0.7, 0.4, 500.0]),
        )
    end
    @testset "transformed Jacobians" begin
        x = collect(values(params))
        band = 20.0:0.25:256.0
        backends = (AutoForwardDiff(), AutoMooncake(; config = nothing))
        for taper in (nothing, (0.2, 0.0))
            w = FourierTransformed(generator; taper)
            test_waveform_jacobian(
                w,
                x,
                binary_parameters;
                grid = band,
                backends,
                rtol = 1.0e-6,
                fd_rtol = 1.0e-4,
            )
        end
    end
    include("reference.jl")
end
