using TestItems

@testitem "linux libm diagnostic" setup = [Common, Setup_reference] begin
    root = normpath(joinpath(@__DIR__, "..", "..", ".."))
    project = joinpath(root, "python")
    python_code = """
import sys
import lal
import lalsimulation as sim
import numpy as np

m1, m2, chi1, chi2, fmin, fref, distance, inclination, phase = map(float, sys.argv[2:])
higher = sys.argv[1] == "IMRPhenomTHM"
generate = sim.SimIMRPhenomTHM if higher else sim.SimIMRPhenomT
hp, hc = generate(
    m1 * lal.MSUN_SI, m2 * lal.MSUN_SI, chi1, chi2, distance * 1e6 * lal.PC_SI,
    inclination, 1 / 4096, fmin, fref, phase, lal.CreateDict(),
)
print(float(hp.epoch))
np.savetxt(sys.stdout, np.column_stack([hp.data.data, hc.data.data]))
"""
    function diag_metrics(actual, expected)
        h_actual = TimeSeries(
            actual;
            start_time = 0.0,
            sampling_interval = DT,
            channels = (:plus, :cross),
        )
        h_expected = TimeSeries(
            expected;
            start_time = 0.0,
            sampling_interval = DT,
            channels = (:plus, :cross),
        )
        actual_fd = to_frequencydomain(h_actual)
        expected_fd = to_frequencydomain(h_expected)
        f = frequencies(expected_fd)
        W = flat_whitening(f; nchannels = 2, minimum_frequency = 20.0, maximum_frequency = last(f))
        mm = mismatch(
            parent(actual_fd),
            parent(expected_fd),
            W,
            f;
            maximize = :time_phase,
            max_shift = 0.05,
        )
        peak = maximum(abs, expected)
        err = abs.(actual .- expected)
        idx = argmax(err)
        pointwise = err[idx] / peak
        return (; mm, pointwise, err_time = (idx[1] - 1) * DT, err_index = idx[1])
    end

    case = default_cases()["bbh_high_spin"]
    @info "diag environment" kernel = Sys.KERNEL julia = VERSION libm = Base.libm_name
    for (name, g) in (
        ("IMRPhenomT", IMRPhenomT(reference_frequency = 30.0)),
        ("IMRPhenomTHM", IMRPhenomTHM(reference_frequency = 30.0)),
    )
        p = waveform_parameters(g, case)
        twin = LALWaveformGenerator{TimeDomain}(
            name;
            reference_frequency = 30.0,
            minimum_frequency = 20.0,
        )
        h_ref = hphc(p, twin; dt = DT)
        cmd = `uv run --project $project --locked python -c $python_code $name 36 29 0.9 0.9 20 30 500 0.4 1.3`
        lines = readlines(Cmd(cmd; dir = root))
        start = parse(Float64, first(lines))
        old = permutedims(reduce(
            hcat,
            [parse.(Float64, split(line)) for line in lines[2:end]],
        ))
        n = min(size(old, 1), nsamples(h_ref))
        new_lal = parent(h_ref)[1:n, 1:2]
        old_lal = old[1:n, 1:2]
        peak = maximum(abs, old_lal)
        lal_diff = maximum(abs, new_lal .- old_lal)
        @info "diag LAL reference" model = name old_start = start new_start = start_time(
            h_ref,
        ) old_size = size(old) new_size = size(parent(h_ref)) lal_diff_abs = lal_diff lal_diff_rel = lal_diff /
            peak lal_exact = (new_lal == old_lal)

        t_new = times(h_ref)[2:end]
        expected_new = parent(h_ref)[2:end, 1:2]
        actual_new = parent(hphc(t_new, p, g))
        t_old = range(start + DT; step = DT, length = size(old, 1) - 1)
        expected_old = old[2:end, 1:2]
        actual_old = parent(hphc(t_old, p, g))
        m_new = diag_metrics(actual_new, expected_new)
        m_old = diag_metrics(actual_old, expected_old)
        @info "diag comparison" model = name target_vs_new_lal = m_new target_vs_python_lal = m_old expected_old_vs_new_rel = maximum(
            abs,
            expected_old .- expected_new,
        ) / peak actual_old_vs_new_rel = maximum(abs, actual_old .- actual_new) / maximum(
            abs,
            actual_new,
        )
    end
end
