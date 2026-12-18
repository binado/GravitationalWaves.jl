using TestItems

@testsnippet Setup_modes begin
    using AbstractWaveforms: mode_sum, sylm_m2

    struct SyntheticModes{T, F} <: HigherModesWaveformGenerator
        td::T
        fd::F
        calls::Base.RefValue{Int}
    end
    SyntheticModes(td, fd) = SyntheticModes(td, fd, Ref(0))
    function AbstractWaveforms.waveform_modes_td(g::SyntheticModes, p; times = nothing, kwargs...)
        g.calls[] += 1
        times === nothing && return g.td
        idx = [findfirst(==(ti), g.td.t) for ti in times]
        return (; t = g.td.t[idx], mode_indices = g.td.mode_indices, modes = g.td.modes[idx, :])
    end
    function AbstractWaveforms.waveform_modes_fd(f, p, g::SyntheticModes)
        g.calls[] += 1
        return g.fd
    end
    AbstractWaveforms.mode_angles(p, ::SyntheticModes) = (p.theta_jn, get(p, :azimuth, 0.0))
    AbstractWaveforms.minimum_frequency(::SyntheticModes) = 0.0
    AbstractWaveforms.maximum_frequency(::SyntheticModes) = nothing
    AbstractWaveforms.supports_frequency_domain(g::SyntheticModes) = g.fd !== nothing
    AbstractWaveforms.supports_time_domain(g::SyntheticModes) = g.td !== nothing

    struct QuadrupoleModes <: HigherModesWaveformGenerator end
    AbstractWaveforms.minimum_frequency(::QuadrupoleModes) = 20.0
    AbstractWaveforms.maximum_frequency(::QuadrupoleModes) = 60.0
    AbstractWaveforms.supports_frequency_domain(::QuadrupoleModes) = true
    function AbstractWaveforms.waveform_modes_fd(f, p, ::QuadrupoleModes)
        a = amplitude_phase_fd(f, p, DummyQuadrupole())
        h = a.amplitude .* cis.(a.phase)
        # Each branch contains one helicity; sqrt(16π/5) makes the usual face-on strain.
        z = zero.(h)
        scale = sqrt(16π / 5)
        return (; mode_indices = ((2, 2), (2, -2)), positive = hcat(z, scale .* h), negative = hcat(scale .* conj.(h), z))
    end

    # Independent O(N²) DFT; no FFT dependency or assumptions about signed-mode symmetry.
    dft(x, bins) = [sum(x[n + 1] * cis(-2π * k * n / length(x)) for n in 0:(length(x) - 1)) for k in bins]
end

@testitem "higher modes" setup = [Common, Setup_modes] begin
    @test supports_mode_array(QuadrupoleModes()) === true
    @test supports_mode_array(DummyQuadrupole()) === false

    @testset "harmonics and Python fixtures" begin
        for line in eachline(joinpath(@__DIR__, "harmonics.csv"))
            startswith(line, "#") && continue
            l, m, theta, phi, re, im = parse.(Float64, split(line, ','))
            # gwtools evaluates via cos(theta), losing near-pole precision.
            atol = min(theta, abs(π - theta)) < 1.0e-3 ? 2.0e-12 : 4.0e-15
            @test sylm_m2(Int(l), Int(m), theta, phi) ≈ complex(re, im) atol = atol rtol = 2.0e-13
        end
        for theta in (0.0, 1.0e-10, 0.8, π - 1.0e-10, Float64(π))
            for l in 2:5
                @test sum(abs2(sylm_m2(l, m, theta, 0.3)) for m in (-l):l) ≈ (2l + 1) / (4π)
            end
        end
        @test sylm_m2(2, 2, 0.2f0, 0.3f0) isa ComplexF32
        @test sylm_m2(2, 2, big"0.2", big"0.3") isa Complex{BigFloat}
    end

    labels = ((2, -1), (3, 0), (5, 3), (2, 2))
    n = 12
    modes = [complex(sin(0.7k + j), cos(0.2k - 2j)) for k in 1:n, j in eachindex(labels)]
    t = collect(0.0:(n - 1))
    td = (; t, mode_indices = labels, modes)
    p = (; theta_jn = 0.9, azimuth = 0.37)
    g = SyntheticModes(td, nothing)
    test_modes_td_contract(g; params = p, dt = 1.0)
    g.calls[] = 0
    out = hphc(p, g; dt = 1.0)
    @test g.calls[] == 1
    direct = [sum(sylm_m2(l, m, p.theta_jn, p.azimuth) * modes[k, j] for (j, (l, m)) in enumerate(labels)) for k in 1:n]
    @test collect(times(out)) == t
    evaluated = hphc_td(t, p, g)
    @test evaluated isa Matrix
    @test evaluated == parent(out)
    @test_throws "TimeGrid(t)" hphc(t, p, g)
    @test hphc(TimeGrid(0.0:(n - 1)), p, g) == evaluated
    buffer = fill(NaN, n, 2)
    @test hphc!(buffer, TimeGrid(0.0:(n - 1)), p, g) === buffer
    @test buffer == evaluated
    prototype = TimeSeries(zeros(n, 1); start_time = 0, sampling_interval = 1, channels = (:unused,))
    sampled = hphc(prototype, p, g)
    @test parent(sampled) == evaluated
    @test channels(sampled) == (:plus, :cross)
    @test times(sampled) == times(prototype)
    @test hphc(TimeGrid(times(prototype)), p, g) == evaluated
    g.calls[] = 0
    single = TimeSeries(zeros(n); sampling_interval = 1.0, channel = :unused)
    @test_throws "hphc(series" hphc_td(single, p, g)
    @test_throws "hphc(series" hphc_td(single, p, FourierTransformed(g))
    @test_throws ArgumentError hphc(prototype, p, g; times = reverse(t))
    @test_throws ArgumentError hphc(p, g; dt = 1.0, times = t)
    @test_throws ArgumentError hphc!(buffer, TimeGrid(times(prototype)), p, g; times = t[1:3])
    @test buffer == evaluated
    @test g.calls[] == 0
    @test out[:, 1] ≈ real.(direct)
    @test out[:, 2] ≈ -imag.(direct)
    order = (3, 1, 4, 2)
    @test mode_sum(modes[:, collect(order)], labels[collect(order)] |> Tuple, 0.9, p.azimuth) ≈ direct

    f = 0.0:1.0:(n ÷ 2)
    positive = hcat((dft(modes[:, j], f) for j in eachindex(labels))...)
    negative = hcat((dft(modes[:, j], -f) for j in eachindex(labels))...)
    fd = (; mode_indices = labels, positive, negative)
    gfd = SyntheticModes(td, fd)
    outfd = hphc_fd(f, p, gfd)
    @test gfd.calls[] == 1
    @test_throws ArgumentError hphc(f, p, gfd)
    @test_throws "SpectralGrid(f)" hphc(f, p, gfd)
    @test hphc(SpectralGrid(step(f), length(f), 100.0, nothing), p, gfd) == outfd
    @test hphc(TimeGrid(times(prototype)), p, gfd) == evaluated
    buffer = fill(complex(NaN, NaN), length(f), 2)
    @test hphc!(buffer, spectral_grid(f), p, gfd) === buffer
    @test buffer == outfd
    fd_prototype = FrequencySeries(zeros(length(f)); start_time = 100.0, frequencies = f, channels = (:unused,))
    @test parent(hphc(fd_prototype, p, gfd)) == outfd
    univariate = FrequencySeries(zeros(length(f)); start_time = 100.0, frequencies = f, channel = :unused)
    polarizations = hphc(univariate, p, gfd)
    @test parent(polarizations) == outfd && channels(polarizations) == (:plus, :cross)
    @test parent(hphc(prototype, p, gfd)) == evaluated
    reordered = (; mode_indices = Tuple(labels[collect(order)]), positive = positive[:, collect(order)], negative = negative[:, collect(order)])
    reordered_out = hphc_fd(f, p, SyntheticModes(td, reordered))
    @test outfd[:, 1] ≈ reordered_out[:, 1]
    @test outfd[:, 2] ≈ reordered_out[:, 2]
    @test isreal(outfd[:, 1][1]) && isreal(outfd[:, 2][1])
    @test positive[1, :] == negative[1, :]
    @test outfd[:, 1] ≈ dft(out[:, 1], f) atol = 1.0e-13
    @test outfd[:, 2] ≈ dft(out[:, 2], f) atol = 1.0e-13

    @testset "quadrupole reconstruction and masking" begin
        f = 0:0.5:100
        for theta_jn in (0.0, 0.4, π / 2, Float64(π)), phase in (0.0, 0.37, 1.2)
            p = (; theta_jn, phase)
            r = hphc_fd(f, p, QuadrupoleModes())
            a = amplitude_phase_fd(f, p, DummyQuadrupole())
            h = a.amplitude .* cis.(a.phase)
            quadrupole = hphc_fd(f, p, DummyQuadrupole())
            @test r[:, 1] ≈ quadrupole[:, 1]
            @test r[:, 2] ≈ quadrupole[:, 2] atol = 1.0e-14 rtol = 1.0e-13
            @test r[:, 1] ≈ ((1 + cos(theta_jn)^2) / 2) .* h
            @test r[:, 2] ≈ (-im * cos(theta_jn)) .* h atol = 1.0e-14 rtol = 1.0e-13
            test_modes_fd_contract(QuadrupoleModes(); params = p, f)
            quadrupole_modes = waveform_modes_fd(f, p, QuadrupoleModes())
            face = waveform_modes_fd(f, merge(p, (; theta_jn = 0.0)), QuadrupoleModes())
            @test quadrupole_modes == face
            for branch in (quadrupole_modes.positive, quadrupole_modes.negative)
                @test all(iszero, branch[(f .< 20) .| (f .> 60), :])
            end
        end
    end
end
