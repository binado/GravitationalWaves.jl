# Inner-product and whitening costs

Run `just benchmark-inference` from the repository root. The harness reports
Julia/CPU configuration, inner products for diagonal and block whitening factors, and
block whitening, for three channels over several frequency counts. Timings use warmed
BenchmarkTools samples and include allocation counts. The kernels use
`(frequency, channel)` ComplexF64 matrices and fixed PSDs.

Interpret very small absolute differences as measurement noise. The important
regression check is allocation-free native contractions.
