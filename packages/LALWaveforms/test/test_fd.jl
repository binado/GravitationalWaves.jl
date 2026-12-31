using TestItems

@testsnippet Setup_fd begin
    import AbstractWaveforms
    using AbstractWaveformsTests

    const destroyed_dicts = Ref(0)
    const actual_destroy_dict = Ref{Ptr{Cvoid}}(C_NULL)
    null_duplicate(::Ptr{Cvoid}) = Ptr{Cvoid}(C_NULL)
    fail_tidal_insert(::Ptr{Cvoid}, ::Float64) = Cint(-1)
    function count_destroy_dict(ptr::Ptr{Cvoid})
        destroyed_dicts[] += 1
        ccall(actual_destroy_dict[], Cvoid, (Ptr{Cvoid},), ptr)
        return nothing
    end
    function replace_lal_function(fns, replacements)
        return typeof(fns)(Tuple(
            get(replacements, field, getfield(fns, field))
            for field in fieldnames(typeof(fns))
        ))
    end
end

@testitem "fd" setup = [Common, Setup_fd] begin
    LW = LALWaveforms
    f = range(0, 1024; step = 0.25)
    p = (
        mass_1 = 36.0,
        mass_2 = 29.0,
        luminosity_distance = 500.0,
        theta_jn = 0.4,
        phase = 1.3,
    )

    @testset "struct layout" begin
        @test sizeof(LW.LIGOTimeGPS) == 8
        @test sizeof(LW.LALUnit) == 30
        @test fieldoffset(LW.COMPLEX16Sequence, 2) == 8
        @test sizeof(LW.COMPLEX16FrequencySeries) == 128
        offs = ntuple(i -> fieldoffset(LW.COMPLEX16FrequencySeries, i), 6)
        @test offs == (0, 64, 72, 80, 88, 120)
    end

    @testset "shape and masking" begin
        s = LALWaveformGenerator("IMRPhenomD"; fmin = 30.0, fmax = 500.0)
        h = hphc(f, p, s)
        @test h == AbstractWaveforms.raw_polarizations(f, p, s)
        @test hphc(f[161:801], p, s) == h[161:801, :]
        @test length(h[:, 1]) == length(h[:, 2]) == length(f)
        out = (f .< 30.0) .| (f .> 500.0)
        @test all(iszero, h[:, 1][out]) && all(iszero, h[:, 2][out])
        @test any(!iszero, h[:, 1][.!out])
    end

    @testset "default maximum frequency is the end of the grid" begin
        h = hphc(f, p, LALWaveformGenerator(:IMRPhenomD))
        h2 = hphc(f, p, LALWaveformGenerator(:IMRPhenomD; fmax = last(f)))
        @test h[:, 1] == h2[:, 1] && h[:, 2] == h2[:, 2]
    end

    @testset "errors" begin
        @test_throws LALError LALWaveformGenerator("NotAnApproximant")
        s = LALWaveformGenerator("IMRPhenomD")
        @test_throws ArgumentError hphc(f, (mass_1 = 1.0,), s)
        # A band misaligned with LAL's DC-origin grid.
        @test_throws ArgumentError hphc(range(1.1, 1024; step = 0.25), p, s)
        @test_throws ArgumentError hphc(range(0, 1024; step = -0.25), p, s)
        @test_throws ArgumentError hphc([0.0, 0.25, 1.0], p, s)
        @test_throws ArgumentError hphc(f, merge(p, (mass_2 = -1.0,)), s)
        @test hphc(collect(f), p, s) == hphc(f, p, s)
        # A failure must not poison the next call.
        @test any(!iszero, hphc(f, p, s)[:, 1])
    end

    @testset "mutating fallback" begin
        s = LALWaveformGenerator("IMRPhenomXPHM"; fmin = 30.0, fmax = 500.0)
        q = merge(p, (a_1 = 0.4, tilt_1 = 0.7, phi_jl = 0.3))
        # No native in-place kernel: `raw_polarizations!` resolves to the generic allocate-and-copy fallback.
        fallback = which(
            AbstractWaveforms.raw_polarizations!,
            Tuple{AbstractMatrix, AbstractVector{<:Real}, Any, AbstractWaveformGenerator},
        )
        @test which(
            AbstractWaveforms.raw_polarizations!,
            Tuple{Matrix{ComplexF64}, typeof(f), typeof(q), typeof(s)},
        ) ===
            fallback
        expected = hphc(f, q, s)
        out = fill(complex(NaN, NaN), length(f), 2)
        @test hphc!(out, f, q, s) === out
        @test out == expected
        fill!(out, complex(NaN, NaN))
        @test AbstractWaveforms.raw_polarizations!(out, f, q, s) === out
        @test out == expected
        @test_throws DimensionMismatch hphc!(zeros(ComplexF64, length(f), 1), f, q, s)
        @test_throws DimensionMismatch hphc!(zeros(ComplexF64, length(f) - 1, 2), f, q, s)
    end

    @testset "non-Float64 frequency ranges" begin
        s = LALWaveformGenerator("IMRPhenomD"; fmin = 30.0, fmax = 500.0)
        f32 = 0.0f0:0.25f0:1024.0f0
        @test all(iszero, hphc(1.0f0:0.1f0:10.0f0, p, s))
        @test any(!iszero, hphc(4:2:1024, p, s))
        @test_throws ArgumentError hphc(range(1.1f0, 1024.0f0; step = 0.25f0), p, s)
        @test_throws ArgumentError hphc(3:2:1025, p, s)
        h32 = hphc(f32, p, s)
        @test eltype(h32) === ComplexF64
        @test h32 == hphc(f, p, s)
        hi = hphc(0:1:1024, p, s)
        @test eltype(hi) === ComplexF64
        @test hi == hphc(0.0:1.0:1024.0, p, s)
    end

    @testset "show" begin
        @test sprint(show, LALWaveformGenerator("IMRPhenomD"; fmax = 300)) ==
            "LALWaveformGenerator(\"IMRPhenomD\"; fref=50.0, fmin=20.0, fmax=300.0)"
    end

    @testset "generator interface" begin
        g = LALWaveformGenerator(; approximant = :IMRPhenomXPHM, fref = 30)
        @test approximant(g) == "IMRPhenomXPHM"
        @test fref(g) == 30.0
        @test fmin(g) == 20.0
        @test fmax(g) === nothing
        @test !isdifferentiable(g)
        @test domain(g) == FrequencyDomain
        @test supports_tides(g)
        @test spin_support(g) === :precessing
        @test spin_support(LALWaveformGenerator("IMRPhenomD")) === :aligned
        @test spin_support(LALWaveformGenerator("TaylorF2")) === :aligned
        @test spin_support(LALWaveformGenerator("TaylorT4")) === :none
        @test domain(LALWaveformGenerator("TaylorT4")) == TimeDomain
        @test LW.spin_support_symbol(1) === :precessing
        @test LW.spin_support_symbol(4) === :precessing
    end

    @testset "domains and dictionary overrides" begin
        @test_throws ArgumentError LALWaveformGenerator("TaylorF1")
        @test_throws LALError LALWaveformGenerator("not-an-approximant")
        @test LALWaveformGenerator("IMRPhenomT") isa LALWaveformGenerator{TimeDomain}
        @test LALWaveformGenerator(; approximant = :IMRPhenomT) isa
            LALWaveformGenerator{TimeDomain}
        @test !LALWaveformGenerator{FrequencyDomain}("IMRPhenomT").native_domain
        @test LALWaveformGenerator{TimeDomain}(; approximant = :IMRPhenomT).native_domain
        @test_throws ArgumentError LALWaveformGenerator{TimeDomain}(
            "IMRPhenomT";
            fmax = 100,
        )
        @test_throws ArgumentError LALWaveformGenerator{TimeDomain}(
            "IMRPhenomT";
            cutoff = :default,
        )
        @test_throws ArgumentError LALWaveformGenerator{FrequencyDomain}(
            "IMRPhenomT";
            cutoff = :default,
        )
        @test_throws ArgumentError LALWaveformGenerator("TaylorF2"; cutoff = :isco)
        for bad_fmax in (0, -10.0, Inf, NaN)
            @test_throws ArgumentError LALWaveformGenerator("TaylorF2"; fmax = bad_fmax)
        end
        fns = LW.lal()
        for opts in (
                Dict{String, Any}(
                    "ampO" => Int32(2),
                    "ThresholdMband" => 0.0,
                    "PrecThresholdMband" => 0.0,
                ),
                (ampO = 2, ThresholdMband = 0.0f0, PrecThresholdMband = 0.0),
                Pair{
                    Symbol,
                    Any,
                }[:ampO => 2, :ThresholdMband => 0.0, :PrecThresholdMband => 0.0],
            )
            g = LALWaveformGenerator("IMRPhenomXPHM"; lal_dict = opts)
            @test g.pn_amplitude_order == 2
            GC.@preserve g begin
                LW.clear_errno!(fns)
                order = ccall(
                    fns.XLALDictLookupINT4Value,
                    Int32,
                    (Ptr{Cvoid}, Cstring),
                    g.dict.ptr,
                    "ampO",
                )
                @test LW.check(0, :XLALDictLookupINT4Value, fns) === nothing
                @test order == 2
                for key in ("ThresholdMband", "PrecThresholdMband")
                    LW.clear_errno!(fns)
                    value = ccall(
                        fns.XLALDictLookupREAL8Value,
                        Float64,
                        (Ptr{Cvoid}, Cstring),
                        g.dict.ptr,
                        key,
                    )
                    @test LW.check(0, :XLALDictLookupREAL8Value, fns) === nothing
                    @test value == 0.0
                end
            end
        end
        g = LALWaveformGenerator("IMRPhenomD"; lal_dict = ["custom" => "value"])
        GC.@preserve g begin
            LW.clear_errno!(fns)
            value = ccall(
                fns.XLALDictLookupStringValue,
                Cstring,
                (Ptr{Cvoid}, Cstring),
                g.dict.ptr,
                "custom",
            )
            @test LW.check(0, :XLALDictLookupStringValue, fns) === nothing
            @test value != C_NULL
            # fatou-ignore discouraged-function: value is owned by the preserved dictionary
            @test unsafe_string(value) == "value"
        end
        @test LALWaveformGenerator(
            "IMRPhenomD";
            lal_dict = ["ampO" => -1],
        ).pn_amplitude_order ==
            -1
        err = try
            LALWaveformGenerator("IMRPhenomD"; lal_dict = ["ampO" => "invalid"])
            nothing
        catch e
            e
        end
        @test err isa LALError
        @test err.func === :XLALDictLookupINT4Value
        @test LW.check(0, :after_failed_lookup, fns) === nothing
        for value in (true, 1 + 2im, [1], Int64(typemax(Int32)) + 1)
            @test_throws ArgumentError LALWaveformGenerator(
                "IMRPhenomD";
                lal_dict = ["bad" => value],
            )
        end
    end

    @testset "tidal generator reuse" begin
        bns = merge(p, (mass_1 = 1.4, mass_2 = 1.3))
        tidal = merge(bns, (lambda_1 = 400.0, lambda_2 = 300.0))
        g = LALWaveformGenerator("TaylorF2")
        zero = hphc(f, bns, g)
        nonzero = hphc(f, tidal, g)
        @test nonzero != zero
        @test hphc(f, CBCParameters(tidal), g) == nonzero
        @test hphc(f, bns, g) == zero
        @test_throws ArgumentError hphc(f, merge(bns, (lambda_1 = -1,)), g)
        @test_throws ArgumentError hphc(f, merge(tidal, (mass_2 = -1.0,)), g)
        GC.gc()
        @test hphc(f, tidal, g) == nonzero
        tasks = [Threads.@spawn hphc(f, q, g) for q in (bns, tidal, bns, tidal)]
        @test fetch.(tasks) == [zero, nonzero, zero, nonzero]
        overridden = LALWaveformGenerator(
            "TaylorF2";
            lal_dict = Dict("lambda1" => 400.0, "lambda2" => 300.0),
        )
        @test hphc(f, bns, overridden) == nonzero
        @test hphc(f, merge(bns, (lambda_1 = 400.0,)), overridden) ==
            hphc(f, merge(bns, (lambda_1 = 400.0,)), g)

        fns = LW.lal()
        p_tidal = LW.waveform_parameters(g, tidal)
        nullfn = @cfunction(null_duplicate, Ptr{Cvoid}, (Ptr{Cvoid},))
        failing = replace_lal_function(fns, Dict(:XLALDictDuplicate => nullfn))
        @test_throws LALError LW.tidal_dict(failing, g, p_tidal)
        failfn = @cfunction(fail_tidal_insert, Cint, (Ptr{Cvoid}, Float64))
        destroyfn = @cfunction(count_destroy_dict, Cvoid, (Ptr{Cvoid},))
        actual_destroy_dict[] = fns.XLALDestroyDict
        destroyed_dicts[] = 0
        failing = replace_lal_function(
            fns,
            Dict(
                :XLALSimInspiralWaveformParamsInsertTidalLambda2 => failfn,
                :XLALDestroyDict => destroyfn,
            ),
        )
        @test_throws LALError LW.tidal_dict(failing, g, p_tidal)
        @test destroyed_dicts[] == 1
    end

    @testset "LAL default cutoff (f_max = 0)" begin
        bns = merge(p, (mass_1 = 1.4, mass_2 = 1.4))
        fbns = range(0.0, 2048.0; step = 1.0)
        g_full = LALWaveformGenerator("TaylorF2")
        g_isco = LALWaveformGenerator("TaylorF2"; cutoff = :default)
        @test g_full.cutoff === nothing
        @test g_isco.cutoff === :default
        @test fmax(g_isco) === nothing

        h_full = hphc(fbns, bns, g_full)
        h_isco = hphc(fbns, bns, g_isco)
        # 1.4 + 1.4 M☉ Schwarzschild ISCO is ~1570.42 Hz.
        @test !iszero(h_full[end, 1])
        @test !iszero(h_isco[1571, 1]) # f = 1570 Hz
        @test all(iszero, h_isco[1572:end, :])
        @test h_isco[1:1571, :] == h_full[1:1571, :]

        # BBH 36 + 29 M☉ Schwarzschild ISCO is ~67.65 Hz.
        h_bbh = hphc(f, p, g_isco)
        @test !iszero(h_bbh[searchsortedfirst(f, 67.5), 1])
        @test all(iszero, h_bbh[f .> 67.5, :])

        # Explicit fmax composes with cutoff = :default as min(fmax, f_cut).
        h_low = hphc(
            f,
            p,
            LALWaveformGenerator("TaylorF2"; fmax = 50.0, cutoff = :default),
        )
        @test !iszero(h_low[searchsortedfirst(f, 50.0), 1])
        @test all(iszero, h_low[f .> 50.0, :])
        h_high = hphc(
            f,
            p,
            LALWaveformGenerator("TaylorF2"; fmax = 400.0, cutoff = :default),
        )
        @test h_high == h_bbh

        # A band completely above the intrinsic cutoff gives zeros.
        @test all(iszero, hphc(300.0:1.0:400.0, p, g_isco))
        # When ISCO lies below fmin, LAL rejects the input domain.
        heavy = merge(p, (mass_1 = 180.0, mass_2 = 120.0))
        @test_throws LALError hphc(f, heavy, g_isco)
    end
end
