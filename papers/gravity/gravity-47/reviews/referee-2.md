# Gravity 47: referee report 2

30 December 2026, AI referee (Claude). I checked the parts that changed in version 2, and formed my view before reading report 1. Scripts: `ref2_total.py` and `ref2_extra.py`, with `ref2_output.txt`. I wrote the rates from 2605.17525 (eqs. B.1, B.2, C.9, C.10, D.2, D.4) and 2111.01608 (its full muon formula, table VIII). The search uses exponentials of Hermitian matrices and Haar-random starts.

## Confirmed

**Ceilings at the quoted mass ratios.** Lifetimes in years, M_X = 10¹⁶ GeV:

| M_X′/M_X | Paper | Mine |
|---|---|---|
| X alone | 2.8–5.0e41 | 2.77–4.98e41 |
| 1 | 4.8–7.4e44 | 4.8–7.4e44 |
| 2 | 8.7–13e43 | 8.7–13.5e43 |
| 3 | 2.3–3.8e43 | 2.3–3.7e43 |
| 4 | 9.3–15e42 | 9.3–15.1e42 |

- Most starts agree within 5 per cent. These are numerical minima, not proved ones.
- Units, phase space, the sign of the N₁₂–N₂₁ term and the running factor are right. Different final states add without interference.
- The factor-of-three test and the V_ub scaling reproduce.

**2005 inputs.** Case (c) is 1.68 times above the true X-alone minimum. The conversion gives 9.6 × 10³⁷.

**Figure 1 of 1612.09178.** The bars stop near 10⁴⁰·¹ for SU(5) and 10⁴³·⁰ to 10⁴³·² for SO(10). "About a thousand" is fair.

**Loops.** The one-loop equations in 1405.0486 bear the text out: every Yukawa term that doesn't factorise needs a light singlet's Yukawa coupling, or is tiny. With a 5 per cent top-loop factor on the doublets, the rate at fixed matrices rises about 4,000 times. After searching again, the least rate is 5.0e-8 against 6.0e-8. So such a loop moves the point and barely changes the ceiling.

**Omitted modes.** Any further final state adds a positive width, so it can only shorten the lifetime.

## Required

**1. A lighter X′ gives longer lifetimes, and the paper doesn't say so.** My search gives 1.1–1.7e45 years at M_X′ = M_X/2 and 1.6–2.4e45 at M_X/10. After "All scale as $M_X^4$." add:

> "The table covers $M_{X'}\ge M_X$. If $X'$ is lighter, the proton can live longer at the same $M_X$: up to about $1.1$ to $1.7\times10^{45}$ years at $M_{X'}=M_X/2$, levelling off near $2\times10^{45}$. Measured against the lighter boson's mass there's then no fixed ceiling, because $X'$ on its own can hide."

**2. Say "tree level" wherever a lifetime is quoted, and give the loop size.** In the abstract, replace "The longest lifetime we find" with "The longest tree-level lifetime we find". Replace "All of these points are finely tuned, and loops could change the numbers there." with:

> "All of these points are finely tuned. What's left there is smaller than a typical loop correction, so these are tree-level ceilings, not predictions for a complete theory."

In the README, change "the longest lifetime we find is" to "the longest tree-level lifetime we find is". Replace the "Loops aren't included" bullet with:

> "**Loops aren't included.** At the longest-lived points, what's left is smaller than a typical loop correction. Some loops only move those points. Others could spoil them, and we haven't calculated those. So the lifetimes are tree-level ceilings only."

**3. The ranges look like error bars and aren't.** After "the ranges below run between them" add:

> "They aren't error bars. The lattice errors alone are 15 to 20 per cent on each amplitude. Our own running factor at $10^{16}\GeV$, 2.9 to 3.1 instead of 2.7, would shorten every lifetime by 12 to 22 per cent."

**4. The corollary is right but incomplete.** It assumes three families, V_ub ≠ 0, finite masses and gauge exchange only. Each Kπ charge state is positive definite by itself, so p → ν̄Kπ replaces *both* kaon–antineutrino channels. Replace "In Theorem 3, $p\to\nub K\pi$ can stand in for $n\to\nub K^0$." with:

> "The unitary matrices form a compact set, so for any finite masses the least rate is reached and isn't zero. It also means that $p\to\nub K\pi$ can replace both $\nub K$ channels in Theorem~3: with $p\to e^+\pi^0$, $\mu^+\pi^0$, $e^+K^0$ and $\mu^+K^0$, five proton channels exclude every zero."

**5. Wrong count.** "the five two-body decays in section 2" should read:

> "the six two-body decays $p\to e^+\pi^0$, $\mu^+\pi^0$, $e^+K^0$, $\mu^+K^0$, $\nub\pi^+$ and $\nub K^+$"

**6. Be fair to the 2005 paper.** After "Today's inputs matter more." add:

> "The 2005 authors expected this. They said that lattice values about three times bigger would cut their bound by ten."

**7. The abstract should say that no complete model is shown.** After "vanishes exactly." add:

> "We haven't found a complete SO(10) model that sits there, and one with only $\mathbf{10}$ and $\overline{\mathbf{126}}$ Higgs fields can't."

**8. Update the checking statements** in the abstract box, "How this was made" and the README. Suggested:

> "A second AI referee recomputed the ceilings with separate code and agreed to about 2 per cent. No specialist has checked them."

Points 1 and 4 add new claims, which need their own check.

## Optional

- Cite 1405.0486 for the loop paragraph. For the strange quark the shift goes with V_ts, about five times larger.
- "6 to 13 times faster than that" should be "than the proton".
- README: Bas i Beneito and colleagues noted flat directions, not "similar gaps" between two and three bodies.

## Verdict

**Minor revision.** The new numbers are right, and the corollary holds. The faults are in scope and wording. The title is fair, with its subtitle.
