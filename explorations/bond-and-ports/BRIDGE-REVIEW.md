# P69 independent test and certificate review

OpenAI Codex, 30 December 2026. This tests whether calibrating the separated particles and matching binding fixes the local response of a bound pair. I used the [frozen design](BRIDGE-FREEZE.md) and its listed inputs before reading the certificate or any pilot code.

**NUMERICAL.** Run `OPENBLAS_NUM_THREADS=1 python bridge.py` with assertions enabled. Both lengths passed. The full ordered pair plus molecule matrices have dimensions 506 and 600. I diagonalised them densely, retaining the positive conversion sign, and repeated the calculation at both source offsets.

| Interior sites | Rank mod 101 | Binding | Pair gap | Separated charge | Left charge | Rival charge | Difference |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 22 | 1.128290531 | 0.004257825 | 0.044290924 | 0.034797716 | 1.77949e-7 | 0.034797538 |
| 4 | 24 | 1.130602146 | 0.004257765 | 0.044315533 | 0.034797945 | 5.62529e-11 | 0.034797945 |

Both port spans have full rank by nonzero minors modulo 101. Twice the switch intertwines the integer adjacencies and fixes the two port columns up to the same factor of two. This gives exact one-body agreement for all times, including the local source. The four complex propagator entries at the test field agreed within $10^{-14}$. The binding, separated charge, transported marker and uniform charge checks agreed within $10^{-12}$. The centred derivative differed from the expectation by less than $2\times10^{-9}$ in absolute value. It cannot resolve the tiny rival charge for four interior sites.

## Exact contrast check

I subsequently read and ran [certificate.py](certificate.py) for 0, 2 and 4 interior sites. The adjacency and every pair row agree with the dense construction after multiplying the relative Hamiltonian by $-4$ and reversing the molecular sign. The trial and matrix product entries were Python integers. Approximate eigensolvers only propose the vector.

Write $A$ for the resulting symmetric nonnegative matrix, $v>0$ for the trial vector and $x>0$ for the Perron vector with the same norm. Connectivity gives simplicity. Put $r_i=(Av)_i/v_i$, $f_i=x_i/v_i$. The top eigenvalue lies between the extreme ratios (multiply by $x_i v_i$ and sum). Therefore

$$
\sum_{i<j} A_{ij}v_i v_j(f_i-f_j)^2
=x^T(\mathrm{diag}(r)-A)x
\le (\max r-\min r)\|v\|^2.
$$

Every edge has weight at least one. Cauchy–Schwarz along a simple path bounds the squared oscillation of $f$ by $(\dim A-1)(\max r-\min r)\|v\|^2/\min(v)^2$. The exact test makes this smaller than $\epsilon^2$, with $\epsilon=10^{-10}$. The equal norms put one between the extreme ratios $f_i$, hence $\|x-v\|<\epsilon\|v\|$. Each charge operator has norm two, so the normalised expectation changes by at most $4\epsilon$ and the contrast by at most $8\epsilon$. Reflection exchanges the devices and transports A to B, so the two charges in one device give exactly the desired comparison. The rational inequality certifies contrast above 0.005. The numerical pair gap and binding thresholds remain separate tests.

The result concerns a labelled local source on finite graphs. It leaves open which additional port measurements suffice to fix the interacting response. No independent specialist has reviewed this check.
