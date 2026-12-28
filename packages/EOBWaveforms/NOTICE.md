# Attribution and modifications

EOBWaveforms is GPL-3.0-or-later, following pySEOBNR; see [LICENSE](LICENSE). The other packages of this repository keep their own licenses.

The Hamiltonian, waveform and flux coefficients, calibrated input-value and merger fits, equations for the nonquasicircular corrections, and radiation reaction are derived from **pySEOBNR 0.3.7**, by Serguei Ossokine, Lorenzo Pompili, Deyan Mihaylov, Antoni Ramos Buades, Michael Puerrer, Hector Estelles, Raffi Enficiaud, and contributors ([source](https://git.ligo.org/waveforms/software/pyseobnr), [archive](https://pypi.org/project/pyseobnr/0.3.7/), SHA-256 `a3125f4b7ba680bb0f0c64f6fc644e1ccb663805d78052b40803f30fd6bbb581`). The remnant fits originate in LALInference's `nrutils`, as pySEOBNR's `nr_utils.py` states. The overlaps between spherical and spheroidal harmonics are the fits of Berti and Klein, [PRD 90, 064012 (2014)](https://doi.org/10.1103/PhysRevD.90.064012), as used by pySEOBNR.

`src/qnm_data.jl` holds quasinormal-mode frequencies computed by `scripts/kerr_qnm.jl`. Its radial equation follows **qnm 0.4.4** by Leo C. Stein, licensed under MIT; see [qnm-LICENSE](qnm-LICENSE). The tests compare the frequencies with those of qnm.

## Modifications

- The equations were translated from Python and Cython to generic Julia. The flux coefficients of a binary are computed once.
- OrdinaryDiffEqVerner replaces the GSL integrator, and NonlinearSolve the root finders. Symbolics generates the derivatives of the Hamiltonian, ForwardDiff those with respect to the parameters, and a small number type the time derivatives.
- The nonquasicircular corrections use time derivatives from the equations of motion at the attachment time, instead of splines through samples 0.1 M apart. Time zero is that attachment time.
- The amplitude of a mode is signed in the matching at the attachment, instead of a magnitude with jumps in the phase. Every mode keeps a smooth phase where its amplitude vanishes.
- The mass difference is multiplied through in the odd-`m` factorized modes, so that they stay smooth at equal masses.
- The extra amplitude coefficients of (2,1) and (5,5) use the exact state at the attachment. The (5,5) mode is attached 10 M before the others also when the evolution ends before the predicted attachment.
- The rate of change of the ringdown of (3,2) and (4,3) at its attachment is that of the complex difference between the mode and its admixture of (2,2) or (3,3). Upstream leaves out a factor within 2% of one in this rate.
- The postadiabatic inspiral holds the orbit at Chebyshev points in the logarithm of the radius, instead of finite differences on a uniform radial grid. Each order takes one Newton step whose slope leaves out the radiation reaction, instead of a root search. Binaries that start too close for this inspiral are integrated from a second-order postadiabatic state, where upstream returns to a circular orbit with an adiabatic radial momentum.

Please cite the SEOBNRv5HM papers listed by pySEOBNR and Stein, [JOSS 4(42), 1683 (2019)](https://doi.org/10.21105/joss.01683).
