# Referee B: Gravity 48

30 December 2026. Hostile check by an AI agent (Claude). No specialist has checked it. I skipped the 2311.00022 section.

## Verdict

**The exclusion stands as a conditional, tree-level statement. The headline is worded too strongly, and the dark-matter application is wrong.** I found no error in the sum rules, proof or functionals.

| Part | Result |
| --- | --- |
| Sum rules | At y = 1 they reproduce the published 00, 10 and 11 results exactly (1601.04068 eq. 29; 2304.02550 eqs 17–22). I didn't rebuild the y-dependence |
| Crossing rule | Holds to 2×10⁻¹⁵ on random contact amplitudes I built |
| Results 1 and 2 | Every line redone; **stand**. Failure points match to within 1 |
| Positivity | **Stands, and is now stronger than claimed** (below) |
| Coupling scan | Covers every β₁, β₂, β₃ and all y in [−1, 1]. Maxima −0.1195, −0.0527, −0.0501, all at y = 0 |
| Massless pole | Sign right; Σφₕ(0) > 0, so a smaller log makes the exclusion stronger |
| "30" with \|t\| = s₀/2 | Legitimate if fixed-t analyticity is granted; 2102.08951 goes to \|t\| = M² |

**Positivity, certified.** `refB_cert.c` builds X independently (it matches `functional.py` to 10⁻¹⁶). It covers every s from s₀ to infinity for J ≤ 300, 300 and 200 (I, II, III), with bounded interpolation error, so no gaps between grid points. It uses floating point, not interval arithmetic. Larger J is tested on a grid only (J to 1700 has converged; b√T to 1500). A damaged functional is rejected.

**Healthy theories.** Kaluza–Klein gravity and strings have other states within a few m, so there's no clash. The paper says so for extra dimensions.

## Required fixes

**1. Make the headline conditional.** De Rham (2607.15507, §6) rejects the unconditional claim but accepts a conditional one, which the paper omits. In the abstract, replace the first sentence with:

> If tree-level dispersion relations hold at large momentum transfer, massive gravity on its own needs new states below about 30 graviton masses.

Replace "New states must appear below … it's about 30." with:

> If the theory has a weakly coupled (tree-level) completion that obeys these relations, new states must appear below about **71 graviton masses**, for every choice of potential and every ratio of the two Planck masses. Allowing momentum transfers up to half the cutoff squared gives about 30 (the 30 for massive gravity alone uses a tenth). Changing one contact coefficient by about 17\% would avoid the bound.

In README's first bullet, start with "If the theory has a weakly coupled completion with the analyticity below, new". Make the subtitle "Tree-level sum rules for ghost-free bimetric gravity in flat space". Add to the analyticity bullet:

> De Rham accepts the conditional version: with a tree-level completion, the relation plausibly holds for $|t|$ up to the cutoff squared. That's the reading we need. They add that there's "no expectation" that massive gravity has such a completion.

**2. The dark-matter example fails the paper's own loop test.** The 71 needs M_* > 71³m = 3.6×10⁵m. 1607.03497 gives m = 1–100 TeV and a self-interaction scale of 10³–10⁸ GeV, so M_*/m ≤ 10⁵. Replace the first "Who should care" item, up to "comes soonest.", with:

> \textbf{People who build models with a heavy massive graviton in nearly flat space} should check one number. The 71 needs $M_*\gtrsim3.6\times10^5m$; otherwise loops matter first. The dark-matter models of~\cite{dm} have $M_*\lesssim10^5m$, so our bound says nothing new about them.

Add to "Loops": "That needs $M_*/m$ above $2.0\times10^6$, $3.6\times10^5$ and $2.7\times10^4$ for I, II and III."

**3. "There's no regime where it's weaker" is false.** At y = β₋ = 0, massive exchange vanishes in 00, 10 and 11, and in 1607.03497 the coupling to matter is suppressed by 10⁻¹¹ to 10⁻¹⁵. Replace that sentence and the one before with:

> So the scale that sets massive-graviton self-scattering, $1/M_*^2$, is at least four times the massless coupling. The coupling to ordinary matter is separate and can be far weaker than gravity.

**4. Credit 2304.02550 §IV.** It covers other contact terms for massive gravity alone; the paper doesn't say so. Replace the "Other contact terms" bullet with:

> \textbf{Other contact terms.} We test one action. Shifting the $s^2t$ growth of $00\to00$, or of $10\to10$, by about 17\% avoids the 71. Shifting both needs about 9\% each. For massive gravity alone, \cite{notpos} (\S IV) argue that detuned potentials and higher-derivative terms don't help. We haven't extended that to the bimetric case.

**5. The infrared is weaker than stated.** 2102.08951 §3.7 demands positivity only for b < b_max. Then the log is about (3/2)ln(mL), not ln(mL) (`refB_infrared.py`). Add:

> If positivity is required only for $b<L$, as in~\cite{sharp}, the logs become about 115 (1 eV), 156 (1 TeV) and 210 (Planck mass). The functionals tolerate 224, 174 and 176. So the 126 survives for every mass, and the 71 and 30 up to about 100 TeV. If only the resummed eikonal phase cuts off the pole, our estimate is a log of order $1/(Gs_0)$, and no bound survives.

The last sentence comes from the project's earlier referee report.

**6. Positivity row.** The least eigenvalues sit at the grid's edge and keep falling, still positive, to 0.0012, 0.0011 and 0.0018 at 1000s₀. Say "on the grid; about 0.001 as $s\to\infty$".

## Optional

- Quote the certificate in place of "There's no proof between grid points", and the y = 1 match to published formulas.
- "The two metrics can be swapped" needs "in the potential": the Planck masses may differ.
- Cite 2612.38006 in the open question on scalars: with E² growth, it finds scalars are required.

## Prior art

None of the four papers contains the result. Six extra arXiv queries found no earlier example.

**Who'd use it:** specialists in dispersive bounds with spin, not model builders.

**Scripts:** `refB_algebra.py`, `refB_infrared.py`, `refB_run.py` with `refB_cert.c` (`quick` takes about a minute, `full` much longer). Output: `refB_output.txt`.
