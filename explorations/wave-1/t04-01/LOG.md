# Log for T04-01

All entries 2026-12-26. Newest at the bottom.

## 1. Literature, opened and read (not from memory)

Search phrases used: "spectral dimension positivity Källén-Lehmann unitarity dimensional reduction lower bound theorem"; "spectral dimension reflection positivity no-go 1/p^4 ghost Bernstein concave"; "spectral dimension positive spectral function off-shell dark matter heat kernel greater than topological dimension"; "subordinated Brownian motion t^{d/2} p_t(0) monotone Bernstein spectral dimension Calcagni".

- **1006.0984** (Dvali, Folkerts, Germani 2010), section II, eqs 13-15. Positive densities give alpha/alpha_Einstein >= 1 **and never decreasing** in p^2. That is exactly our key lemma, d(p^2 G)/dp^2 >= 0. So the lemma is KNOWN. They say nothing about spectral dimension.
- **1605.08015** (Alkofer, D'Odorico, Saueressig, Versteegen), end of section 3.2: "Dimensional reduction in general seems to be at odd with unitarity", argued from the asymptotic power law only.
- **1810.03132** (a thesis, chapter 6): same argument, but says the reduction "is not necessarily in conflict with the unitarity of the underlying model", because the propagator is a dressed one.
- **1507.00330** (Belenchia, Benincasa, Marciano, Modesto), section IV: causal set d'Alembertians, regularised, reach dimension 2. They link this to a density that "evidence suggests" isn't positive for d > 2, and note that the positive version of Aslanbeigi and Saravani "starts off at 4, increases, and then asymptotes back to 4 from above". That is an example of our bound before it was stated.
- **1909.12207** (Kern, Huber, Alkofer): gluon propagators. Section I expects the opposite of our bound: "Local interactions which respect unitarity will always make the spectrum ... 'thinner', i.e., we expect ... a reduction of the spectral dimension".
- **hep-th/0508202** (Lauscher, Reuter), sections 2 and 3: two separate arguments for dimension 2. One is the graviton propagator 1/p^4. The other, the actual spectral dimension, comes from the running cosmological constant rescaling the Laplacian, not from a propagator.
- **2111.13232**, **2606.19321**, **2102.02217**: graviton spectral functions and their gauge dependence.

## 2. Exact hypotheses first (pen and paper)

Concavity is more than we need. The bound only uses "p^2 G(p^2) never decreases". That also covers a mass and a missing pole, so the unit-weight massless pole in the registry claim isn't needed.

## 3. Kill test, written before running it

- **Test.** For random positive densities (poles, continua, power laws, any pole weight, with and without a massless pole) and d = 1 to 11, compute d_s(s) by quadrature over 12 decades of s.
- **It fails if** any converged value is below d by more than 1e-6.
- **Planted failures that must be caught first.** (a) A ghost, G = 1/x - 1/(x+M^2), must reach 2 in d = 4. (b) A *weak* ghost, one in which 2% of the weight is negative, must show d_s < d.
- **Published result to reproduce.** Causal set d'Alembertian of 1507.00330 in d = 2: value 2 at both ends with a peak near 2.2. In d = 4: value 2 at small s.

## 4. Kill test result: the claim survived

`scripts/kill_test.py`. Planted ghost: d_s goes 4 to 2.0001. Planted 2% ghost: minimum 3.9817, so the test can see small violations. Then 600 random positive densities, d = 1 to 11, 10,200 scales: min(d_s - d) = -9e-16, which is rounding. Nothing below d.

## 5. Published result reproduced

Causal set d'Alembertian (1507.00330) rebuilt from its eq. 2. d = 2: value 2 at both ends, peak 2.26 near s = 1.7 (their figure 2 peaks just above 2.25). d = 4: 2.02 at s = 0.001, peak 4.17, then back to 4 from above, as they describe. New detail: in d = 2, p^2 G rises from 1 to 2.000, so theorem 1 applies and it obeys the bound. (Corrected in section 12: rising is necessary for a positive density, not sufficient.) In d = 4, p^2 G rises to 1.17 and then falls to 0, so positivity is lost.

## 6. Change of emphasis

The bound is a three-line proof and its main lemma was published in 2010. So the more useful output is:
1. an exact identity and a sum rule for the *area* under d_s - d;
2. the version for broken Lorentz symmetry (positivity alone gives d_s >= 1);
3. the version on any background geometry, including fractal ones;
4. what gauge dependence does to all this for gravitons.

## 7. Gauge dependence: independent one-loop calculation

2102.02217 (appendix "Gauge dependence") gives the coefficient A of the low-energy logarithm in the TT graviton propagator for all alpha, beta, and says its gauge dependence "does ... not agree with" Kallosh, Tarasov and Tyutin (1978), cause unknown. I recomputed it from scratch (`scripts/gauge_loop.py`): cubic vertices from the Gamma-Gamma action, ghosts, logarithmic part of the bubbles. It matches 2102.02217 to 8 digits at six values of beta, for all three powers of alpha. A changes sign inside the gauge family, so the sign of the graviton spectral density at low energy is a gauge choice.

## 8. Second meaning of "positive probability"

1304.7247 asks for diffusion that is a true probability. I tried to build a positive walk with d_s < d and failed (see DEAD-ENDS.md). The failure gave a short proof that the *average* over any factor n^2 in s is at least d, from psi(np) <= n^2 psi(p). The pointwise version survived an optimised search but isn't proved, so it stays a CONJECTURE.

## 9. Extended to other backgrounds and to broken Lorentz symmetry

Theorem 4 uses that exp(-sF) is a positive mixture of ordinary heat kernels, so it covers any geometry or ensemble of geometries. Theorem 3 is theorem 1 in the energy variable alone. Horava-Lifshitz shows it can't be improved.

## 10. Published densities put through the sum rule

2606.19321: pole weight 1/Z_IR, total weight 1. TT mode, coupled systems (i) Z = 2.5 and (ii) Z = 2.6: areas 4 ln 2.5 = 3.67 and 4 ln 2.6 = 3.82. Scalar mode in (ii), Z = 0.60: area 4 ln 0.60 = -2.04, so its d_s must dip below 4 somewhere. This assumes the propagators stay positive at Euclidean momenta, which we did not check. Only their text and tables were used, not the figures.

## 11. Verdict on the kill test

Claim survives and is proved. The registry wording can be strengthened: neither the massless pole nor its unit weight is needed. Novelty is modest. `scripts/verify.py` passes all checks.

## 12. Settling the referee's points

Each point was checked again, not taken on trust. `REFEREE.md` is unchanged.

1. **False 1/ln x sentence. Referee right.** For G = 1/(a ln(1+x)), P is a beta function, finite for s > d/(2a), and d_s = 2sa[digamma(sa) - digamma(sa - d/2)] = 6 x 1.5 = 9 at a = 3, s = 1, d = 4. Sentence replaced, value added to `verify.py`.
2. **"Firm for gauge-invariant fields". Referee right.** G ~ x^(D - d/2) gives F ~ x^(d/2 - D) and d_s = 2d/(d - 2D), which needs D < d/2. Claim withdrawn, and the README now says the bound is empty for the usual gauge-invariant operators in four dimensions.
3. **Scalar field or one form factor. Referee right.** Added to claim 1 and the setting.
4. **Contact term. Referee right.** With c > 0 F is bounded and P is infinite. The definition now has no constant. Section 2 above used to list the contact term as extra coverage, and that has been removed.
5. **Theorem 4 on closed spaces. Referee right, and it can be partly repaired.** The simple bound is empty there. But the proof already contained a stronger statement: the dressed dimension is at least a positively weighted average of d_0(t). That isn't empty on a closed space or a finite lattice. Written out, and tested on a ring of 50 points with the weights computed explicitly.
6. **Equality fixes the two-point function only. Referee right.** Reworded. We don't cite the theorem about the field itself because we haven't opened it.
7. **"A positive case". Referee right.** Section 5 corrected.
8. **Two missing papers. Referee right.** Opened both. 1005.1509 eq. 10 and the sentence after it, and 1705.05417 section 2.2.2, say what the referee quotes. Added to the table, novelty wording softened.

**Our own finds.**

- The graviton coefficient at alpha = 0 changes sign at four values of beta (-2.19, 1.72, 1.98, 7.93), not one. The README named only the first.
- Claim 5's key inequality, psi(np) <= n^2 psi(p), follows from the subadditivity of sqrt(psi), a standard fact quoted in the introduction of 1105.5016 (Jacob, Knopova, Landwehr, Schilling). So claim 5 is a one-line corollary. That paper estimates the return density up to constants. We saw no bound on dimension in the parts we read.
- The referee's entropy argument is sound in one dimension, given eq. 2 of cs/0605047, which we opened. For d > 1 it rests on that paper's remark 14, whose details are left to the reader, so it's labelled conditional.

**Extra searches, 2026-12-26:** "symmetric Levy process transition density at origin t^{d/2} p_t(0) non-increasing"; "spectral dimension lower bound topological dimension positive spectral density Kallen-Lehmann every scale"; "Nash inequality Levy process heat kernel dimension at least d sqrt psi subadditive". No earlier example of the every-scale bound or of claim 5 found. That doesn't show they're new.

**Scores.** There are two challenges to T04-01 in `proposals.jsonl`. We back the second, lower one: the closest papers are nearer than we first thought, and the bound is empty for most gauge-invariant operators.

**Final status: PROVED**, for a scalar two-point function (or one scalar form factor) with a convergent positive density and a finite return probability.
