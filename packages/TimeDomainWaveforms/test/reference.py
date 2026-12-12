"""Emit LAL peak-relative epochs and both strain columns for Julia integration tests."""
import sys

import lal
import lalsimulation as sim
import numpy as np


m1, m2, chi1, chi2, fmin, fref, distance, inclination, phase = map(float, sys.argv[1:])
hp, hc = sim.SimIMRPhenomT(
    m1 * lal.MSUN_SI, m2 * lal.MSUN_SI, chi1, chi2, distance * 1e6 * lal.PC_SI,
    inclination, 1 / 4096, fmin, fref, phase, lal.CreateDict(),
)
print(float(hp.epoch))
np.savetxt(sys.stdout, np.column_stack((hp.data.data, hc.data.data)))
