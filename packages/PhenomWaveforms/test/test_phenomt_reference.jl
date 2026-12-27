using TestItems

@testitem "IMRPhenomT: comparison with LAL" tags = [:reference] setup = [
    PhenomT,
    Setup_phenomt_reference,
] begin
    if lal_configured()
        for g in (IMRPhenomT(fref = 30.0), IMRPhenomTHM(fref = 30.0))
            twin = lal_twin(g)
            @testset "$(approximant(g))" begin
                higher = g isa IMRPhenomTHM
                overall_mismatch = 0.0
                overall_pointwise = 0.0
                overall_start = 0.0
                overall_samples = 0
                for (id, case) in applicable_cases(g, twin; ids = BBH_IDS)
                    params = fixture_parameters(g, case)
                    angular = Any[params]
                    if higher
                        for inclination in THM_INCLINATIONS, phase in THM_PHASES
                            push!(angular, merge(params, (; theta_jn = inclination, phase)))
                        end
                    end
                    case_mismatch = 0.0
                    case_pointwise = 0.0
                    case_start = 0.0
                    case_phase = 0.0
                    case_samples = 0
                    for p in angular
                        measurement = td_measurement(g, twin, p)
                        @test measurement.start_offset < DT
                        @test measurement.sample_difference <= 1
                        @test abs(measurement.phase_offset) <= MAX_PHASE_OFFSET
                        @test measurement.pointwise <= POINTWISE_RTOL
                        @test measurement.mismatch <= MAX_MISMATCH
                        case_phase = max(case_phase, abs(measurement.phase_offset))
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
                    ) case = id mismatch_max = case_mismatch mismatch_bound = MAX_MISMATCH pointwise_max = case_pointwise pointwise_rtol = POINTWISE_RTOL phase_offset_max = case_phase start_offset_max = case_start dt = DT sample_difference_max = case_samples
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
