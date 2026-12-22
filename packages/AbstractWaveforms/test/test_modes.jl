using TestItems

@testsnippet Setup_modes begin
    using AbstractWaveforms: mode_sum, sylm_m2

    struct SyntheticModes{D <: AbstractDomain, T} <: HigherModesWaveformGenerator{D}
        data::T
        calls::Base.RefValue{Int}
    end
    SyntheticModes(d, data) = SyntheticModes{d, typeof(data)}(data, Ref(0))
    AbstractWaveforms.waveform_parameters(g::SyntheticModes, params::NamedTuple) = Prepared(
        g,
        params,
    )
    AbstractWaveforms.waveform_parameters(g::SyntheticModes, s::Source) = Prepared(
        g,
        s.values,
    )
    AbstractWaveforms.waveform_parameters(g::SyntheticModes, p::Prepared) = reuse(g, p)
    function AbstractWaveforms.spherical_modes(p, g::SyntheticModes{TimeDomain}; dt)
        g.calls[] += 1
        return g.data
    end
    function AbstractWaveforms.spherical_modes(t, p, g::SyntheticModes{TimeDomain})
        g.calls[] += 1
        td = g.data
        idx = [findfirst(==(ti), td.t) for ti in t]
        return (; t = td.t[idx], mode_indices = td.mode_indices, modes = td.modes[idx, :])
    end
    function AbstractWaveforms.spherical_modes(f, p, g::SyntheticModes{FrequencyDomain})
        g.calls[] += 1
        return g.data
    end
    function AbstractWaveforms.mode_angles(params, g::SyntheticModes)
        p = waveform_parameters(g, params).values
        return (p.theta_jn, get(p, :azimuth, 0.0))
    end
    AbstractWaveforms.spin_support(::SyntheticModes) = :precessing
    AbstractWaveforms.minimum_frequency(::SyntheticModes) = 0.0
    AbstractWaveforms.maximum_frequency(::SyntheticModes) = nothing

    struct QuadrupoleModes <: HigherModesWaveformGenerator{FrequencyDomain}
        reference_frequency::Float64
    end
    QuadrupoleModes() = QuadrupoleModes(50.0)
    AbstractWaveforms.waveform_parameters(
        g::QuadrupoleModes,
        params::Union{NamedTuple, Source},
    ) = prepare(g, params, (:theta_jn, :phase))
    AbstractWaveforms.waveform_parameters(g::QuadrupoleModes, p::Prepared) = reuse(g, p)
    AbstractWaveforms.mode_angles(p::Prepared, ::QuadrupoleModes) = (
        p.values.theta_jn,
        zero(p.values.theta_jn),
    )
    AbstractWaveforms.reference_frequency(g::QuadrupoleModes) = g.reference_frequency
    AbstractWaveforms.spin_support(::QuadrupoleModes) = :aligned
    AbstractWaveforms.minimum_frequency(::QuadrupoleModes) = 20.0
    AbstractWaveforms.maximum_frequency(::QuadrupoleModes) = 60.0
    function AbstractWaveforms.spherical_modes(f, params, g::QuadrupoleModes)
        p = waveform_parameters(g, params).values
        a = amplitude_phase(f, p, DummyQuadrupole())
        h = a.amplitude .* cis.(a.phase)
        # Each branch contains one helicity; sqrt(16π/5) makes the usual face-on strain.
        z = zero.(h)
        scale = sqrt(16π / 5)
        return (;
            mode_indices = ((2, 2), (2, -2)),
            positive = hcat(z, scale .* h),
            negative = hcat(scale .* conj.(h), z),
        )
    end

    # Independent O(N²) DFT; no FFT dependency or assumptions about signed-mode symmetry.
    dft(x, bins) = [
        sum(x[n + 1] * cis(-2π * k * n / length(x)) for n in 0:(length(x) - 1))
        for k in bins
    ]
end

@testitem "higher modes" setup = [Common, Setup_modes] begin
    @testset "harmonics and Python fixtures" begin
        for line in eachline(joinpath((@__DIR__), "harmonics.csv"))
            startswith(line, "#") && continue
            l, m, theta, phi, re, im = parse.(Float64, split(line, ','))
            # gwtools evaluates via cos(theta), losing near-pole precision.
            atol = min(theta, abs(π - theta)) < 1.0e-3 ? 2.0e-12 : 4.0e-15
            @test sylm_m2(Int(l), Int(m), theta, phi) ≈
                complex(re, im) atol = atol rtol = 2.0e-13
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
    g = SyntheticModes(TimeDomain, td)
    other = SyntheticModes(TimeDomain, merge(td, (; modes = 2 .* modes)))
    test_modes_td_contract(g; params = p, source = Source(p), other, dt = 1.0)
    g.calls[] = 0
    out = hphc(p, g; dt = 1.0)
    @test g.calls[] == 1
    direct = [
        sum(
            sylm_m2(l, m, p.theta_jn, p.azimuth) * modes[k, j]
            for (j, (l, m)) in enumerate(labels)
        )
        for k in 1:n
    ]
    @test collect(times(out)) == t
    evaluated = AbstractWaveforms.polarizations(t, p, g)
    @test evaluated isa Matrix
    @test evaluated == parent(out)
    sampled = hphc(t, p, g)
    @test parent(sampled) == evaluated
    @test channels(sampled) == (:plus, :cross)
    @test times(sampled) == t
    buffer = fill(NaN, n, 2)
    @test hphc!(buffer, t, p, g) === buffer
    @test buffer == evaluated
    g.calls[] = 0
    single = TimeSeries(zeros(n); sampling_interval = 1.0, channel = :unused)
    @test_throws "pass times(series)" AbstractWaveforms.polarizations(single, p, g)
    @test_throws MethodError hphc(t, p, g; times = reverse(t))
    @test_throws MethodError hphc(p, g; dt = 1.0, times = t)
    @test_throws MethodError hphc!(buffer, t, p, g; times = t[1:3])
    @test buffer == evaluated
    @test g.calls[] == 0
    @test out[:, 1] ≈ real.(direct)
    @test out[:, 2] ≈ -imag.(direct)
    order = (3, 1, 4, 2)
    @test mode_sum(
        modes[:, collect(order)],
        labels[collect(order)] |> Tuple,
        0.9,
        p.azimuth,
    ) ≈
        direct

    f = 0.0:1.0:(n ÷ 2)
    positive = hcat((dft(modes[:, j], f) for j in eachindex(labels))...)
    negative = hcat((dft(modes[:, j], -f) for j in eachindex(labels))...)
    fd = (; mode_indices = labels, positive, negative)
    gfd = SyntheticModes(FrequencyDomain, fd)
    outfd = AbstractWaveforms.polarizations(f, p, gfd)
    @test gfd.calls[] == 1
    polarizations = hphc(f, p, gfd)
    @test parent(polarizations) == outfd
    @test channels(polarizations) == (:plus, :cross)
    @test frequencies(polarizations) == f
    buffer = fill(complex(NaN, NaN), length(f), 2)
    @test hphc!(buffer, f, p, gfd) === buffer
    @test buffer == outfd
    reordered = (;
        mode_indices = Tuple(labels[collect(order)]),
        positive = positive[:, collect(order)],
        negative = negative[:, collect(order)],
    )
    reordered_out = AbstractWaveforms.polarizations(
        f,
        p,
        SyntheticModes(FrequencyDomain, reordered),
    )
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
            r = AbstractWaveforms.polarizations(f, p, QuadrupoleModes())
            a = amplitude_phase(f, p, DummyQuadrupole())
            h = a.amplitude .* cis.(a.phase)
            quadrupole = AbstractWaveforms.polarizations(f, p, DummyQuadrupole())
            @test r[:, 1] ≈ quadrupole[:, 1]
            @test r[:, 2] ≈ quadrupole[:, 2] atol = 1.0e-14 rtol = 1.0e-13
            @test r[:, 1] ≈ ((1 + cos(theta_jn)^2) / 2) .* h
            @test r[:, 2] ≈ (-im * cos(theta_jn)) .* h atol = 1.0e-14 rtol = 1.0e-13
            test_modes_fd_contract(
                QuadrupoleModes();
                params = p,
                source = Source(p),
                other = QuadrupoleModes(40.0),
                f,
            )
            quadrupole_modes = spherical_modes(f, p, QuadrupoleModes())
            face = spherical_modes(f, merge(p, (; theta_jn = 0.0)), QuadrupoleModes())
            @test quadrupole_modes == face
            for branch in (quadrupole_modes.positive, quadrupole_modes.negative)
                @test all(iszero, branch[(f .< 20) .| (f .> 60), :])
            end
        end
    end

    @testset "Float32 mode assembly preserves precision" begin
        f32 = 0.0f0:1.0f0:4.0f0
        pos32 = ComplexF32[1 + 2im 3 - 4im; 2 + 1im 1 + 0im; 0.5im 1.5; 0 0; 0 0]
        neg32 = ComplexF32[1 + 2im 3 - 4im; 2 - 1im 1 - 0.5im; -0.5im 1.5; 0 0; 0 0]
        g32 = SyntheticModes(
            FrequencyDomain,
            (; mode_indices = ((2, 2), (2, -2)), positive = pos32, negative = neg32),
        )
        h32 = AbstractWaveforms.polarizations(
            f32,
            (; theta_jn = 0.4f0, azimuth = 0.2f0),
            g32,
        )
        @test eltype(h32) === ComplexF32
        s32 = hphc(f32, (; theta_jn = 0.4f0, azimuth = 0.2f0), g32)
        @test eltype(s32) === ComplexF32
        @test eltype(frequencies(s32)) === Float32
    end
end
