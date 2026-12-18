using TestItems

@testitem "TimeseriesBase coordinates and physical spectra" setup = [Common] begin
    import TimeseriesBase as TB
    x = TimeSeries(
        randn(257, 2);
        start_time = 1126259460.125,
        sampling_frequency = 128,
        channels = (:H1, :L1),
    )
    @test x isa TB.MultivariateRegular
    @test TB.times(x) === times(x)
    @test TB.samplingrate(x) == 128
    @test TB.samplingperiod(x) == 1 / 128
    @test TB.nyquist(x) == 64
    @test TB.duration(x) == 256 / 128
    @test GWSeries.fft_period(x) == 257 / 128
    native = TB.Timeseries(x)
    @test parent(native) === parent(x)
    @test TB.times(native) == times(x)
    @test Tuple(lookup(native, TB.Var)) == channels(x)
    @test TB.duration(native) == 256 / 128

    h = rfft(x)
    @test h isa TB.MultivariateSpectrum
    @test frequency_spacing(h) == inv(GWSeries.fft_period(x))
    band = view(h, 4:16, :)
    @test band isa TB.RegularSpectrum
    @test TB.freqs(band) === frequencies(band)
    @test first(TB.freqs(band)) == frequencies(h)[4]
    @test time_samples(band) == 257
    @test_throws ArgumentError irfft(band)
end

@testitem "TimeseriesTools multichannel analysis" setup = [Common] begin
    import TimeseriesTools as TT
    # fatou-ignore unused-import: loading DSP registers the filter methods used below
    import DSP
    x = TimeSeries(
        randn(MersenneTwister(42), 256, 2);
        start_time = 1126259460.125,
        sampling_frequency = 128,
        channels = (:L1, :H1),
    )
    native = TT.Timeseries(x)
    filtered = TT.bandpass(x, [10.0, 30.0])
    @test grid_metadata(filtered) == grid_metadata(x)
    @test parent(filtered) ≈ parent(TT.bandpass(native, [10.0, 30.0]))
    @test grid_metadata(TT.analyticphase(x)) == grid_metadata(x)
    @test TT.downsample(x, 1) === x
    for antialias in (true, false)
        y = TT.downsample(x, 2; antialias)
        @test y isa TimeSeries
        @test times(y) == times(x)[1:2:end]
        @test channels(y) == channels(x)
        @test parent(y) ≈ parent(TT.downsample(native, 2; antialias))
    end
    for f in (TT.powerspectrum, TT.energyspectrum)
        s = f(x)
        @test s isa TT.MultivariateSpectrum
        @test !(s isa FrequencySeries)
        @test parent(s) ≈ parent(f(native))
        @test Tuple(lookup(s, TT.Var)) == channels(x)
    end
    @test parent(irfft(rfft(x))) ≈ parent(x)
    shifted = TimeSeries(parent(x); grid_metadata(x)..., start_time = times(x)[2])
    @test_throws ArgumentError x .+ shifted
    ext = Base.get_extension(GWSeries, :GWSeriesTimeseriesToolsExt)
    @test isempty(Test.detect_ambiguities(GWSeries, ext; recursive = false))
end
