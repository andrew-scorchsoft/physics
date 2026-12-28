# D118. How much of the interference can we recover?

28 December 2026. **Conditional on the ideal matched radiation model of [D101](../d101/README.md).** Two paths produce the same radiation at each outgoing axis. The radiation records direction. Measuring part of it lets us choose a better angular mode in which to compare the paths. The score counts the interference on **all** incident trials, including failures.

The earlier result gave orders of growth. Here we obtain a fraction. Let a be the dimensionless outgoing cloud strength, proportional to the logarithm of the upper to lower frequency ratio at fixed invariant mass. Suppose the number m of accessible radiation modes grows as a to the power α, up to factors whose logarithm is negligible compared with log a. With both polarisations, the full band and sky, and one adaptive angular comparison, the limiting fraction is 4α/(1+√α)² up to α=1, then one.

| Growth of m | Limiting fraction |
|---|---:|
| Constant or logarithmic | 0% |
| Fourth root of a | 44.44% |
| Square root of a | 68.63% |
| Proportional to a | 100% |

A hemisphere covers every unoriented axis but captures only one of two equal radiation contributions. Even unlimited modes there give 68.63% in the limit. For two opposite caps the full-access limit is the incident probability w of the axes inside, which depends on the packet. With 0<w<1 and enough modes, three angular comparisons per outcome suffice to reach w for all sufficiently large a. They cover the leading interior errors while some exterior trials supply a small extra signal.

These are limits. The numerical checks show slow convergence. At a=1/2 even ignoring all radiation guarantees at least 70.71% in this model. The receiver assumes ideal phase control and modes spanning the changing band. This supplies no slow-mass prediction, vacuum production rate, or proof of unassisted entanglement. The question of a space of scattering states in Q0036 remains open.

## Evidence and limits

- [Failure criteria](PLAN.md), [numerical attacks](ATTACK.md), [initial search](PRIOR.md) and [second search](FINAL-SEARCH.md). Run `OPENBLAS_NUM_THREADS=1 python attack.py` and `OPENBLAS_NUM_THREADS=1 python mix.py` with NumPy and SciPy.
- [Window proof](LIMIT.md) and [review](REVIEW.md). [Independent full-sky proof](BLIND.md) via a Gaussian integral inequality, without the Gaussian optimisation theorem.
- [One cap and frequency loss](BAND.md) and [review](BAND-REVIEW.md). [Exact two-cap target](ADDENDUM.md) and [review of both independent arguments](REF-BLIND.md). All reviews are by AI. No specialist has checked these results.

This is worth assessing with D94 and D101 as a measurement problem. It leaves open the least constant rank at the cap boundary, the sharp rank-two curve, convergence at the critical power and the cost of collecting broadband modes in finite time.
