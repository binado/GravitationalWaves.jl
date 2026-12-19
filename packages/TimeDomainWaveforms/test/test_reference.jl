using TestItems

@testitem "LAL availability distinguishes failures" setup = [Common, Setup_reference] begin
    missing() = throw(LALWaveforms.LALError(:libdir, 0, "missing libraries"))
    broken() = throw(LALWaveforms.LALError(
        :XLALSimInspiralChooseTDWaveform,
        1,
        "evaluation failed",
    ))
    binding() = error("symbol lookup failed")
    @test !lal_available(missing)
    @test_throws LALWaveforms.LALError lal_available(broken)
    @test_throws ErrorException lal_available(binding)
end

@testitem "comparison with LAL" tags = [:reference] setup = [Common, Setup_reference] begin
    if !lal_available()
        if get(ENV, "CI", "") == "true" || (!isempty(ARGS) && only(ARGS) == "reference")
            error(
                "LAL is not configured: set LALWAVEFORMS_LIBDIR before selecting reference tests",
            )
        end
        @warn "Skipping LAL comparisons: set LALWAVEFORMS_LIBDIR to run them"
    else
        for g in (
                IMRPhenomT(reference_frequency = 30.0),
                IMRPhenomTHM(reference_frequency = 30.0),
            )
            twin = lal_twin(g)
            @testset "$(approximant(g))" begin
                higher = g isa IMRPhenomTHM
                inclinations = higher ? THM_INCLINATIONS : nothing
                phases = higher ? THM_PHASES : nothing
                overall_mismatch = 0.0
                overall_pointwise = 0.0
                overall_start = 0.0
                overall_samples = 0
                for (id, case) in applicable_cases(g, twin; ids = BBH_IDS)
                    params = waveform_parameters(g, case)
                    angular = Any[params]
                    if higher
                        for inclination in THM_INCLINATIONS, phase in THM_PHASES
                            push!(angular, merge(params, (; theta_jn = inclination, phase)))
                        end
                    end
                    for p in angular
                        validate_case(g, twin, p)
                    end
                    test_td_reference(
                        g,
                        twin,
                        [(id, case)];
                        dt = DT,
                        max_mismatch = MAX_MISMATCH,
                        skip_first = 1,
                        rtol = POINTWISE_RTOL,
                        max_shift = 0.05,
                        inclinations,
                        phases,
                    )
                    case_mismatch = 0.0
                    case_pointwise = 0.0
                    case_start = 0.0
                    case_samples = 0
                    for p in angular
                        measurement = td_measurement(g, twin, p)
                        case_mismatch = max(case_mismatch, measurement.mismatch)
                        case_pointwise = max(case_pointwise, measurement.pointwise)
                        case_start = max(case_start, measurement.start_offset)
                        case_samples = max(case_samples, measurement.sample_difference)
                    end
                    overall_mismatch = max(overall_mismatch, case_mismatch)
                    overall_pointwise = max(overall_pointwise, case_pointwise)
                    overall_start = max(overall_start, case_start)
                    overall_samples = max(overall_samples, case_samples)
                    @info "TD LAL reference measurement" model = approximant(
                        g,
                    ) case = id mismatch_max = case_mismatch mismatch_bound = MAX_MISMATCH pointwise_max = case_pointwise pointwise_rtol = POINTWISE_RTOL start_offset_max = case_start dt = DT sample_difference_max = case_samples
                end
                @info "TD LAL reference summary" model = approximant(
                    g,
                ) mismatch_max = overall_mismatch mismatch_margin = MAX_MISMATCH -
                    overall_mismatch pointwise_max = overall_pointwise pointwise_margin = POINTWISE_RTOL -
                    overall_pointwise start_offset_max = overall_start dt = DT sample_difference_max = overall_samples
            end
        end
    end
end
