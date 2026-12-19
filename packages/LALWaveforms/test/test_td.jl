using TestItems

@testsnippet Setup_td begin
    const td_destroyed = Ref(0)
    const td_dict_destroyed = Ref(0)
    const td_start_frequency = Ref(0.0)
    const td_calls = Ref(0)
    const td_actual_destroy_dict = Ref{Ptr{Cvoid}}(C_NULL)
    function partial_td(
        hp::Ptr{Ptr{LALWaveforms.REAL8TimeSeries}},
        hc::Ptr{Ptr{LALWaveforms.REAL8TimeSeries}},
        ::Float64,
        ::Float64,
        ::Float64,
        ::Float64,
        ::Float64,
        ::Float64,
        ::Float64,
        ::Float64,
        ::Float64,
        ::Float64,
        ::Float64,
        ::Float64,
        ::Float64,
        ::Float64,
        ::Float64,
        start_frequency::Float64,
        ::Float64,
        ::Ptr{Cvoid},
        ::Cint,
    )
        unsafe_store!(hp, Ptr{LALWaveforms.REAL8TimeSeries}(1))
        td_calls[] += 1
        td_start_frequency[] = start_frequency
        return Cint(-1)
    end
    function destroy_partial(::Ptr{LALWaveforms.REAL8TimeSeries})
        td_destroyed[] += 1
        return nothing
    end
    function destroy_td_dict(ptr::Ptr{Cvoid})
        td_dict_destroyed[] += 1
        ccall(td_actual_destroy_dict[], Cvoid, (Ptr{Cvoid},), ptr)
        return nothing
    end
end

@testitem "time-domain polarizations" setup = [Common, Setup_td] begin
    using FFTW
    LW = LALWaveforms
    @test FFTW.get_num_threads() > 0
    @test sizeof(LW.REAL8Sequence) == 16
    @test fieldoffset(LW.REAL8Sequence, 2) == 8
    @test sizeof(LW.REAL8TimeSeries) == 128
    @test ntuple(i -> fieldoffset(LW.REAL8TimeSeries, i), 6) == (0, 64, 72, 80, 88, 120)
    @test fieldoffset(LW.REAL8TimeSeries, 3) == 72
    @test fieldoffset(LW.REAL8TimeSeries, 4) == 80
    plus, cross = [1.0, 2.0], [3.0, 4.0]
    GC.@preserve plus cross begin
        ps = Ref(LW.REAL8Sequence(UInt32(2), pointer(plus)))
        cs = Ref(LW.REAL8Sequence(UInt32(2), pointer(cross)))
        unit = LW.LALUnit(0, ntuple(_ -> Int16(0), 7), ntuple(_ -> UInt16(0), 7))
        gps = LW.LIGOTimeGPS(-2, 250_000_000)
        GC.@preserve ps cs begin
            hp = Ref(LW.REAL8TimeSeries(
                ntuple(_ -> UInt8(0), 64),
                gps,
                0.25,
                0.0,
                unit,
                Base.unsafe_convert(Ptr{LW.REAL8Sequence}, ps),
            ))
            hc = Ref(LW.REAL8TimeSeries(
                ntuple(_ -> UInt8(0), 64),
                gps,
                0.25,
                0.0,
                unit,
                Base.unsafe_convert(Ptr{LW.REAL8Sequence}, cs),
            ))
            GC.@preserve hp hc begin
                copied = LW.copy_td_series(
                    Base.unsafe_convert(Ptr{LW.REAL8TimeSeries}, hp),
                    Base.unsafe_convert(Ptr{LW.REAL8TimeSeries}, hc),
                )
                @test start_time(copied) == -1.75
                @test sampling_interval(copied) == 0.25
                plus[1] = 100
                @test parent(copied) == [1.0 3.0; 2.0 4.0]
            end
        end
    end

    p = (
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
    )
    dt = 1 / 4096
    for (name, native) in (("IMRPhenomT", true), ("TaylorF2", false))
        g = LALWaveformGenerator{TimeDomain}(name)
        @test g.native_domain == native
        @test validate_parameters(p, g; dt) === nothing
        for bad in (0.0, -1.0, Inf, NaN, big"1e1000", big"1e-1000")
            @test_throws ArgumentError validate_parameters(p, g; dt = bad)
            @test_throws ArgumentError hphc(p, g; dt = bad)
        end
        @test_throws ArgumentError hphc(0.0:dt:1.0, p, g)
        h = hphc(p, g; dt)
        @test h isa TimeSeries{Float64}
        @test channels(h) == (:plus, :cross)
        @test sampling_interval(h) == dt
        @test start_time(h) < 0
        @test size(h, 2) == 2
        @test all(isfinite, parent(h))
        @test any(!iszero, parent(h))
        saved = copy(parent(h))
        GC.gc()
        @test parent(h) == saved
        @test parent(hphc(p, g; dt)) == saved
        transformed = FourierTransformed(g)
        @test domain(transformed) == FrequencyDomain
        spectrum = hphc(0.0:0.25:4096.0, p, transformed; time_samples = 32768)
        @test size(spectrum) == (16385, 2)
        @test all(isfinite, parent(spectrum))
        @test any(!iszero, parent(spectrum))
        fft_dt = 1 / 8192
        @test validate_parameters(p, g; dt = fft_dt) === nothing
        source = hphc(p, g; dt = fft_dt)
        unshifted = TimeSeries(
            parent(source);
            sampling_interval = fft_dt,
            channels = channels(source),
        )
        raw = parent(to_frequencydomain(pad(unshifted; after = 32768 - size(source, 1))))
        freqs = 0.0:0.25:4096.0
        phase = [
            f < minimum_frequency(g) ? 0.0im : cis(-2π * f * start_time(source))
            for f in freqs
        ]
        @test parent(spectrum) ≈ raw .* phase
    end
    g1 = LALWaveformGenerator{TimeDomain}("TaylorT4"; pn_amplitude_order = 2)
    g2 = LALWaveformGenerator{TimeDomain}("TaylorT4"; lal_dict = Dict("ampO" => 2))
    @test g2.pn_amplitude_order == 2

    # Simulate a failed C call after allocating only hp; no native crash is needed.
    fns = LW.lal()
    fake = @cfunction(
        partial_td,
        Cint,
        (
            Ptr{Ptr{LW.REAL8TimeSeries}},
            Ptr{Ptr{LW.REAL8TimeSeries}},
            Float64,
            Float64,
            Float64,
            Float64,
            Float64,
            Float64,
            Float64,
            Float64,
            Float64,
            Float64,
            Float64,
            Float64,
            Float64,
            Float64,
            Float64,
            Float64,
            Float64,
            Ptr{Cvoid},
            Cint,
        ),
    )
    destroy = @cfunction(destroy_partial, Cvoid, (Ptr{LW.REAL8TimeSeries},))
    destroy_dict = @cfunction(destroy_td_dict, Cvoid, (Ptr{Cvoid},))
    td_actual_destroy_dict[] = fns.XLALDestroyDict
    td_destroyed[] = 0
    td_dict_destroyed[] = 0
    td_calls[] = 0
    replacements = Dict(
        :XLALSimInspiralChooseTDWaveform => fake,
        :XLALSimInspiralTD => fake,
        :XLALDestroyREAL8TimeSeries => destroy,
        :XLALDestroyDict => destroy_dict,
    )
    broken = typeof(fns)((
        get(replacements, field, getfield(fns, field))
        for field in fieldnames(typeof(fns))
    )...)
    generators = (
        LALWaveformGenerator{TimeDomain}("IMRPhenomT"),
        LALWaveformGenerator{TimeDomain}("TaylorF2"),
    )
    try
        LW.STATE[] = broken
        for g in generators
            previous_calls = td_calls[]
            for key in (:mass_1, :mass_2), value in (-1.0, 0.0, Inf, -Inf, NaN)
                bad = merge(p, NamedTuple{(key,)}((value,)))
                @test_throws ArgumentError validate_parameters(bad, g; dt)
                typed = CBCParameters(bad)
                @test_throws ArgumentError validate_parameters(typed, g; dt)
            end
            @test td_calls[] == previous_calls
            @test_throws LALError hphc(merge(p, (lambda_1 = 1.0,)), g; dt)
        end
        for g in (g1, g2)
            @test_throws LALError hphc(p, g; dt)
            expected = ccall(
                fns.XLALSimInspiralfLow2fStart,
                Float64,
                (Float64, Int32, Int32),
                g.minimum_frequency,
                2,
                g.code,
            )
            @test td_start_frequency[] == expected
        end
    finally
        LW.STATE[] = fns
    end
    @test td_destroyed[] == 4
    @test td_dict_destroyed[] == 2
    @test all(isfinite, parent(hphc(p, first(generators); dt)))
end
