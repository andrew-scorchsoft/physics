# Referee report: a stable averaged wave equation on causal sets, and noise that grows

27 December 2026. Hostile check of eight claims in `q0031/solve/REPORT.md`.
Phase 1 used only arXiv:1403.1622 and our own code (`phase1/`, verdicts frozen in `PHASE1.md`). Phase 2 opened the work itself.
This is a check by another agent. No specialist has looked at it.

| # | Claim | Verdict |
| --- | --- | --- |
| 1 | The L=5 operator meets every condition and g has no zero but Z=0 | **SURVIVES** |
| 2 | So its averaged evolution has no growing mode | **SURVIVES** |
| 3 | No L=4 member manages it | **SURVIVES** |
| 4 | Averaging the field gives the averaged equation's field, exactly | **SURVIVES** |
| 5 | On single sprinklings the field still grows exponentially | **SURVIVES** for ε ≥ 0.1. **WITH CHANGE** at ε = 0.03 |
| 6 | Volume-only model: exact equation, always grows | **SURVIVES WITH CHANGE**: one sentence of the derivation is wrong for unstable members |
| 7 | Im g has both signs for every member | **SURVIVES, but KNOWN** (1502.01655) |
| 8 | ℓ_k ≳ 3.5×10⁻¹⁵ m | Arithmetic **SURVIVES**. Its meaning **NEEDS CHANGE**: about 1×10⁻¹⁵ m for any blurred field, and it is not in conflict with a limit that applies |

## Claims 1 to 3: the averaged operator

- **Conditions.** All five hold exactly in sympy. The minimal operator passes the same test (`r1_conditions.py`).
- **Zeros.** Our own winding count along the cut gives 0 for the L=5 operator. The same code gives 2 for the minimal one, at Z = −25.384 ± 3.795i. On the cut |g|/min(1, |Z|) never drops below 0.68, so there is no near miss.
- **L=4.** We swept the whole one-parameter family. For a < 0 the count is 2, 4, 6 and so on. For a > 0 it is odd. It is never 0. Our sweep is numerical.
- **Phase 2.** We read `certify.py` and `l4cert.py` line by line and re-derived the rotated-contour bound, the Bessel slope bound and the Rouché test. We found no error. We did not rerun them.
- **No growing modes.** We re-derived the k-space argument. The averaged Green function dies off fast inside the light cone: at 20ℓ_k it is a few millionths of its short-time value.

**Fair wording.** 1502.01655 already gives a stable, retarded, Lorentz-invariant 4D operator, using a delta function on the light cone. What is added here is a stable member *with a finite number of layers*, and the proof that five beyond the nearest is the minimum. The review 1903.11544 called that question open. Neither paper has it, and 2612.35925 (21 December 2026) still repeats that no stable 4D member was found.

## Claim 4: the average

The argument is right. Links in a chain have disjoint intervals, so their counts are independent. It needs a finite past region or a source that starts at some time. That should be stated.

## Claim 5: single sprinklings

We wrote our own sprinkling and evolution code (`sprinkle.c`): 43,000 elements per interval, proper time up to 20ℓ.

| ε | their rate per ℓ | ours, rms | ours, median | ours, smooth source |
| --- | --- | --- | --- | --- |
| 1 | 2.28 | 2.36 | 2.33 | 2.34 |
| 0.3 | 0.69 | 0.67 | 0.67 | 0.69 |
| 0.1 | 0.23 | 0.22 | 0.22 | 0.23 |
| 0.03 | 0.06 | 0.05 | 0.05 | 0.04 |

**Change needed.** At ε = 0.03 the point-started field only changes by a factor of about 2. That is not evidence of an exponential. The better evidence is a uniform start: there the variance rises from 1 to 28 and is still climbing at the pace the exact equation sets.

## Claim 6: the volume-only model

- We derived the same equation from scratch. The field at a point depends only on earlier points, so the noise integral has an exact variance. The constant is 1.2868.
- Simulated variance matches the exact equation within a few per cent, while it grows by eight powers of ten, with nothing fitted.
- **Error found.** Section 4.4 says the growth equation has "always one positive root, for every member and every ε > 0". That is false for unstable members. For the L=3 operator the integral stops converging at σ = 2γ, where it is only 21.4ε. So there is no root for ε < 0.047 (`r9_unstable_root.py`). The `nan` entries for L=3 at ε ≤ 0.03 in `analyse_100k.out` are this. The conclusion still holds, because the average itself grows there.

## Claim 7

Correct. Our proof is the same one-line integral. 1502.01655, Appendix A, says it outright: with no extra light-cone term "g_I ought to change sign", and the causal set class has "this feature". Credit it and mark it KNOWN.

## Claim 8: the length bound

**Does the full operator follow the √ε law?** It looks that way, with a bigger prefactor. From a uniform start the full operator's variance is 4.2 to 5 times the volume-only one, and that ratio stays flat at ε = 0.03 and 0.01. A faster growth rate would have made it climb. So the rate is about right, but "the ratio of rates goes to 1" hides an extra factor of about 4.5 in variance for smooth waves. This is still a CONJECTURE.

**What the papers say.**

- **gr-qc/0703099** (Sorkin, 2007). For small errors in □φ at wavelength λ it needs λ²ℓ²R ≪ λ₀⁵. With λ ≫ λ₀ that gives ℓ²R ≪ λ³, or about 10⁻¹⁴ m. Put λ = λ₀ in the first and you get exactly the scaling claimed here. So the *length* is not new. What is new is that the field itself runs away, and that the limit does not depend on wavelength. He also asked whether the field's own fluctuations would stay small when averaged, and said "it remains to be demonstrated". This work answers that.
- **1512.02083.** The 10⁻¹⁹ m is quoted from a study of string-inspired models (1407.3331). This paper's own oscillator limits assume analytic functions of □. It says the causal set case is non-analytic and needs "further investigations" first. So it sets **no limit** on ℓ_k for these operators.
- **1605.03973** does treat the causal set type, and estimates that γ-ray emission could give about 10⁻¹⁹ m if timed to 1 part in 10¹⁰. That is an estimate, not a measured limit, but it is the fairer comparison. It uses a stand-in scalar detector and a positive spectral function, which claim 7 says this family does not have.

So "these two together exclude the route" cannot be claimed. "They pull in opposite directions by four powers of ten" can.

## The key question: is the growth physically meaningful?

**Mostly yes, with one large caveat.**

| Possible escape | What we found |
| --- | --- |
| Rare spikes drive ⟨φ²⟩ | No. Median and rms grow at the same rate at every ε tested. For ε ≤ 0.3 the values look roughly Gaussian |
| It needs a point-like start with every boost | No. A smooth bump, a uniform field and a null plane wave all grow |
| Blurring removes it | No, but it shrinks it a lot. At ε = 0.03 a window 1.25ℓ_k wide cuts the variance about 500-fold. It still grows |
| Tuning a, a mass-like term | No. The kernel is a square, so it stays positive for any a. A real mass makes it larger. Argued for the volume-only model, not simulated |
| Subtracting the local noise φ·(B1) at every element | No. We ran it. It gets worse, because the factor dividing φ comes close to zero |
| The linear growth □ already has | No. The mean stays at its exact value while the spread grows |
| Another equation, or a sum over causal sets | Open. Sorkin raised the second himself. The average over causal sets is perfectly quiet (claim 4) |

**The caveat.** At ℓ_k = 3.5×10⁻¹⁵ m, one growth step spans about 6×10²⁵ m, landing within a tiny sliver of the light cone. That is a boost of about 10⁴⁰, in flat space, across the visible universe. The effect rests on exact Lorentz symmetry at those boosts, and on no expansion. This belongs in the headline.

**The bound for a field you could measure.** Blurred over anything from 1 fm to 1 km, noise overtakes signal after 46 to 68 rms e-folds, not one. That needs only **ℓ_k ≳ 0.9 to 1.0×10⁻¹⁵ m** (`r11_bound.py`). Quote this one. The 3.5×10⁻¹⁵ m figure is for the field at a single point.

## Literature on the noise result

Searched 26 and 27 December 2026: arXiv listings for causal set papers from June 2024 to now, plus web searches on single-sprinkling evolution, swerves, defects, random Volterra equations, Lévy and white-noise wave equations, and random mass.

- **Closest: 2612.35925** (Tsilioukas and others, 21 December 2026). It evolves waves on single sprinklings with smeared operators. In 2D the variance grows with an e-folding time of 10 to 30ℓ, and they could not tell whether it was a transient or an instability. In 4D they saw growth for the minimal operator and put it down to the averaged instability. The L=5 operator separates the two causes, and shows noise alone is enough. **The report cites only their 2D result. It should cite the 4D one.** They also find that a detector sees only a fraction of order fℓ_k of the noise.
- **The mathematics is familiar.** Exponential growth of moments for a wave equation with multiplicative noise is the "hyperbolic Anderson problem" (Dalang and Mueller, 2009, three space dimensions). The report should say so. We found no version with Lorentz-invariant point noise.
- **Others.** 1009.3058 (light on causal sets) has no field equation, and names solving the discrete d'Alembertian as future work. 1309.0314 (Lorentz-invariant defects) treats particle scattering. 2506.18745 offers a local operator, which this work does not test.

We found no earlier derivation of a growth rate for these operators. This search did not reach every citing paper or thesis.

## Would causal set physicists act on it?

**Yes, a few would, if it is worded carefully.** Three things are useful to them:

1. A stable layered 4D operator to replace the minimal one, plus proof that fewer layers cannot work.
2. A warning that a stable average does not give a stable field on one causal set.
3. A growth formula that turns Sorkin's rough error estimate into a condition on the dynamics.

It does not rule out causal sets, or this family. It is a free classical scalar in flat space. It does not meet the project's bar for a breakthrough.

## Changes to make

1. Correct the "every member, every ε" root sentence.
2. Lead with ℓ_k ≳ 1×10⁻¹⁵ m for blurred fields, and state the 10⁴⁰ boost.
3. Drop the "exclude" wording. Say 1512.02083 sets no limit for this class.
4. Cite the 4D runs in 2612.35925, the hyperbolic Anderson work and 1502.01655's stable operator.
5. Say ε = 0.03 is suggestive only from a point start. Add the 4.5 variance factor for smooth waves.

## Files

`phase1/`: `r1_*` conditions and zeros, `sprinkle*.c` and `r5_*` simulations, `r6_*` Green function and exact variance, `r7_subtract` local subtraction, `r8_coarse` blurring. `phase2/`: `r9` missing root, `r10` small ε, `r11` length bounds. The raw sprinklings were not kept. Seeds: 11 to 18, 102 to 104 and 201.
