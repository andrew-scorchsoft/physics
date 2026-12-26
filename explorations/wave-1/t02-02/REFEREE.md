# Referee report: T02-02

Refereed 2026-12-26 by an agent that did not do the work. The author's files were not edited.

## Verdict

**The mathematics holds. The central step is KNOWN: it was published in 2010.**

Bossard, Howe and Stelle, "On duality symmetries of supergravity invariants", [arXiv 1009.0743](https://arxiv.org/abs/1009.0743), section 2, uses the same argument and reaches the same conclusion: "there are no invariants of types ∂⁴R⁴ or ∂⁶R⁴ in eleven dimensions, although the higher-order supersymmetrisation of the R⁴ invariant could involve a ∂⁶R⁴ term."

The headline then takes one more line: the string's g2 is not zero, so its amplitude cannot come from an 11D tree-level theory. I did not find that line written down anywhere. It follows at once from the 2010 result, so the headline should not be recorded as a new theorem.

| Part | Is it right? | Is it new? |
| --- | --- | --- |
| g2 = 0 in 11D with 32 supercharges | Yes | KNOWN (1009.0743) |
| So no tree-level theory has Virasoro-Shapiro in 11D | Yes, with the hypotheses below | Immediate consequence |
| No tree-level completion at all | Yes, if the extra dispersion assumption holds | Not found elsewhere |
| Theorem 2, the scalar must act like a dilaton | Algebra is right, wording needs a fix | Not found elsewhere |
| Theorem 3, five points do not rule it out | Yes as far as I could test; step 6 needs an argument written out | Not found elsewhere |

"Not found" means only that my searches missed it.

## The 2010 argument, set beside this one

| Step | PROOF.md | 1009.0743, section 2 |
| --- | --- | --- |
| Put the theory on a torus down to 4D | Theorem 1 | eqs (2.14), (2.15) |
| Average over SU(8), use uniqueness of the 4D invariant | Lemmas 1 and 2 | text before (2.14) |
| D⁴R⁴ coefficient obeys (Laplacian + 60) f = 0 | Lemma 2 | eq (2.18) |
| Laplacian of the volume factor | −(560/9) V⁵ | eq (2.16): (D−4)n(D+n−32)/(D−2), which is −560/9 at D = 11, n = 5 |
| Which dimensions allow a constant coefficient | D = 11 misses by 20/9 | eq (2.21): (D−7)(D−12) = 0, so not D = 11 |

In fairness, the 2010 paper is about counterterms and duality. It does not mention tree-level strings in 11D, Virasoro-Shapiro or five-point amplitudes, and its abstract does not advertise the 11D remark. The author's version is worked out more explicitly, with an independent check of the uniqueness lemma. Two papers the author opened (1009.1643 and 1505.05861) both cite 1009.0743.

What would change my mind: evidence that the 2010 authors meant something weaker by "invariant". They mean a correction that is supersymmetric at first order, which is what is needed here because D⁴R⁴ enters linearly.

## What I tried

**1. My own test, before reading PROOF.md** (`scripts/referee/calibrate_by_string.py`, exact fractions). I assumed only that supersymmetry gives some universal relation "Laplacian f = constant × f". I fixed the constant from the string's known genus 0 and 2 terms for D⁴R⁴, and genus 0 and 1 for R⁴. In every dimension from 3 to 8 both terms give the same constant. A constant 11D coupling passes for R⁴ and misses by exactly 20/9 for D⁴R⁴. I built the scalar space from its roots, so this shares no formula with the author's script. It also adds 3D, which the author did not test. My first version failed in 9D, for the reason given in the author's DEAD-ENDS.md.

**2. The D⁶R⁴ control.** The same method gives 10 f = f0² in 11D. With f0 = 4ζ(2) this gives 8ζ(2)²/5, the known two-loop type IIA value. The equation (constant and source) comes from 1001.2535, so this tests the step to 11D, not the equation itself.

**3. Loopholes in Theorem 1.**

- *Extra massless particles.* PROOF.md assumes exactly one massless multiplet. The README does not say so.
- *No mass gap.* Particles with masses piling up at zero would escape. Same omission.
- *Different vacua.* An 11D theory has no scalar, and a constant three-form does nothing in flat space. No escape.
- *Unequal soft limits, or 4D duality broken by the 11D theory.* Averaging over SU(8) deals with this. Five-point pieces that break SU(8) drop out because the three-point amplitudes respect it.
- *Conventions.* Rescaling g2 cannot turn zero into non-zero.
- *Loops.* These do not rescue D⁴R⁴ either; see fix 6.

**4. Lemma 1.** I read the code and checked by hand that the 24 spinors leave one candidate at dimension 12. The vertex must have a non-zero six-graviton amplitude, because a degree 8 form that vanishes at 20 general points is zero. The quotation from 1009.1643 is accurate.

**5. The five-point construction** (`scripts/referee/fivepoint_residues.py`). Step 6 says that the level-n residue has degree at most 2n−2 in the direction of p1 − p2 and is even. PROOF.md gives no reason, and no script tests it. I computed the string's five-point residues at 60 digits. Over random directions, the three functions f+, f− and g together span spaces of dimension 1, 6 and 15 at levels 1, 2 and 3. Those are exactly the allowed sizes. A planted error of one part in a million is caught each time.

**6. Signs of the 11D residues** (`scripts/referee/residue_signs.py`, exact integers, different formula). Every even spin is strictly positive up to level 200. The author had level 40.

**7. The author's checks.** `verify.py` ran in 37 seconds and passed all three parts.

## What broke

Nothing in the mathematics. Two statements about the work are wrong or too strong:

- The closest earlier paper was missed. The README therefore presents claim 1 as the author's own and as a fresh clash with 1808.10554. That clash was already there: 1808.10554 (2018) says "Supersymmetry allows a D⁴R⁴ interaction in M-theory", eight years after 1009.0743 said otherwise. In fairness to 1808.10554, its statement is right for four particles, which is what its section 1 discusses.
- The README answers "Yes" to whether M-theory's lack of a dial can be proved from consistency alone. Theorem 1 excludes only theories with g2 ≠ 0. The full "Yes" needs the corollary and its dispersion assumption.

## Required fixes

1. Cite 1009.0743 first, quote it, and relabel "g2 = 0 in 11D" as KNOWN. Call the Virasoro-Shapiro statement a consequence of it.
2. In the README, add the missing hypotheses: exactly one massless multiplet, and a mass gap.
3. Say that the full "Yes" depends on the dispersion assumption.
4. In Theorem 3, step 6, write out why the spin is at most 2n−2 and even. A sufficient reason: any state the first two particles make also appears in the four-point residue, with positive strength because the string is unitary. That residue has degree 2n−2 and is even. So no higher or odd spin can occur.
5. Restate the level limit in Theorem 3. The construction works at every level where the 11D partial waves are strictly positive (now checked to level 200). If one were negative, four points would already kill the theory.
6. Correct "Loop effects are outside the argument". For D⁴R⁴ they do not matter. In 11D that term sits at relative order (Planck length)¹⁰. Loops start at 9 and R⁴ at 6, and no combination of these makes 10. So g2 = 0 holds for M-theory too, not only at tree level. This is again the 2010 result.
7. In Theorem 2, "derived without assuming strings" is too strong. The numbers −42 and −60 were read off the string, so the string rate is a solution by construction. The real content is that it is the only solution. Better, take −42 from the 11D R⁴ term and −60 from the known two-loop divergence in 7D, as 1009.0743 does. Then the rate really does not use strings.
8. Also cite 1804.00949, section 1. It says D⁴R⁴ is "known to be absent by comparison with type II string scattering amplitudes and supersymmetry renormalization properties".

## Earlier work I opened

- **[1009.0743](https://arxiv.org/abs/1009.0743)**, Bossard, Howe and Stelle (2010). Has the central step.
- **[1009.1643](https://arxiv.org/abs/1009.1643)**, Beisert and others (2010). Uniqueness and soft limits. Quotation confirmed.
- **[1505.05861](https://arxiv.org/abs/1505.05861)**, Wang and Yin (2015). Section 4.4 lifts vertices to 11D and section 5.5 has the Laplace equation in 5D, 4D and 3D. The summary still lists D⁴R⁴ among the 11D couplings. The author describes this fairly.
- **[1808.10554](https://arxiv.org/abs/1808.10554)** and **[1804.00949](https://arxiv.org/abs/1804.00949)**. Quotations and the two M-theory coefficients confirmed; the ratio is 3/10.
- **[hep-th/0510027](https://arxiv.org/abs/hep-th/0510027)**, section 7. D⁴R⁴ is absent in 11D, by explicit calculation. Confirmed.
- **[2607.14230](https://arxiv.org/abs/2607.14230)** (2026). Values of g0, g2 and g3 confirmed. It suggests M-theory as future work and has no 11D result.
- **[2506.03253](https://arxiv.org/abs/2506.03253)**, eq. (2.6). The string rate 1/√(d−2) is confirmed.
- **[2612.37743](https://arxiv.org/abs/2612.37743)** (22 December 2026). Bounds the R⁴ coefficient from eleven to five dimensions and names D⁴R⁴ as the next target. No clash.
- Text searches of 2601.11705, 2406.12959, 2504.17840, 2212.00151, 1510.07859, 1406.5527 and 1411.3373 found no statement about D⁴R⁴ in 11D.

## Running the referee's scripts

Each finishes in under 30 seconds. `fivepoint_residues.py` needs mpmath.

    python scripts/referee/calibrate_by_string.py
    python scripts/referee/fivepoint_residues.py
    python scripts/referee/residue_signs.py
