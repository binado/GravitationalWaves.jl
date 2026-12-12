"""Emit LAL peak-relative epochs and both strain columns for Julia integration tests."""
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
columns = [hp.data.data, hc.data.data]
if higher:
    modes = sim.SimIMRPhenomTHM_Modes(
        m1 * lal.MSUN_SI, m2 * lal.MSUN_SI, chi1, chi2, distance * 1e6 * lal.PC_SI,
        1 / 4096, fmin, fref, phase, lal.CreateDict(),
    )
    for ell, m in [(2, 2), (2, 1), (3, 3), (4, 4), (5, 5)]:
        mode = sim.SphHarmTimeSeriesGetMode(modes, ell, m).data.data
        columns.extend([mode.real, mode.imag])
np.savetxt(sys.stdout, np.column_stack(columns))
