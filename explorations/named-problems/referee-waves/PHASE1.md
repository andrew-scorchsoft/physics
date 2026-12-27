# Phase 1 verdicts (written before opening q0031/)

Date 2026-12-27. All code in `phase1/`, written from arXiv:1403.1622 alone.

1. SURVIVES (numerical count, conditions exact). `r1_conditions.py`, `r1_zeros.py`: all five continuum conditions hold
   exactly in sympy; winding count on the cut gives 0 zeros (same code gives 2 for the minimal operator, as the paper says,
   at Z = -25.384 +- 3.795i); min |g|/min(1,xi^2) on the cut 0.68.
2. SURVIVES. The averaged Green function is a delta plus a bounded part that dies off quickly inside the cone (r6_green.py).
3. SURVIVES (numerical sweep, not a proof). One-parameter family; for a<0 the count is 2,4,6,... never 0; for a>0 it is odd.
4. SURVIVES for any finite past region, both models: phi(y) does not depend on y's own presence or on anything not in y's past. Simulations agree.
5. SURVIVES for eps = 1, 0.3, 0.1. At 0.03 my data are too short to show an exponential from a point start; from a
   homogeneous start the variance clearly keeps growing. Growth is typical, not rare: median tracks rms.
6. SURVIVES. Proved in a few lines (compensated Poisson integral with causal integrand), constant 1.2868, simulation matches the exact
   equation to a few per cent over 8 decades of variance.
7. SURVIVES but KNOWN: Saravani and Aslanbeigi, arXiv:1502.01655, Appendix A 3.
8. Arithmetic right. But the full operator does not follow law 6 with the same constant: its noise variance is about 4.5-5 times larger.
   The scaling (l^2 R)^(1/3) is already in gr-qc/0703099 section 'How big is lambda_0?'.
Closest competitor: arXiv:2612.35925 (21 Dec 2026) already evolves waves on single 4D sprinklings and sees growing variance.
