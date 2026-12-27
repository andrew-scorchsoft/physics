# Log for T17-101 and T17-102

All 26 December 2026. Work by one AI agent.

## 1. Read first

The registry entries, the whole of `wave-1/t17-01` including both referee reports, and its sketch about SO(n,C).

## 2. Kill tests, written before running anything

- **SO(n,C).** Any embedding of Lorentz x Standard Model in SO(10,C) with clean matter kills "n = 14 only". Any irreducible multiplet of SO(14,C) with three clean families kills "never three". A clean embedding that isn't 4 + 10 kills the hidden hope that wave 1's embedding is the only one.
- **SL and SU.** One anomaly-free set of rank 1 and 2 multiplets with N = 3, nothing else unpaired and no multiplet appearing three times. The search must find a planted three-family set and must reject one with a single charge changed.
- **Literature.** If a paper already has the theorem, stop and mark it KNOWN.

## 3. Literature, first pass (opened as PDFs)

- 2611.24671 (Agrawal, Nee, Reig). Full classification of compact SU(n) with matter of up to two indices: five series. SU(20) with 3 x 190 + 2 x 210bar gives three families from one anomaly-free set. No gravity.
- 0706.3307 (Nesti, Percacci 2007). SO(4,C) = SL(2,C) x SL(2,C), with Lorentz in one factor and the weak force in the other. For SO(13,C) they find one family and one mirror family.
- 2510.11674. SO(1,9,C) with one half of the complexified Lorentz algebra used as the weak force.
- 2411.11854 and 2511.19210 (Chkareuli). SL(2N,C), three families as composites for SL(16,C). No cubic anomaly search for elementary fields.
- 2111.11076 (Maiezza, Nesti). SO(1,13) and SO(5,9) "not viable" because of mirror families.

## 4. SO(n,C), by hand and then by machine

- The leading-term equation for n = 14 has four types of solution, not one. The two unexpected ones are 10 + (Lorentz doublet) x τ and a left-right one. The kill condition "a different embedding" is met. The claim itself (n = 14, never three from one multiplet) survives.
- Machine check: 618 candidates for the 8-dimensional part, 31 pass, all in the hand-made list. Planted failure (one charge changed) rejected.
- Never three: first tried comparing largest weights. Works for the left-right case (rank 7) but leaves one direction free when τ is trivial. Replaced there by a divisibility argument.
- E6(C) is new relative to wave 1, because Lorentz can sit in it holomorphically. Excluded by the degree-7 term.

## 5. SL and SU

- SU(p,q) falls in one line, along with every group with a compact Cartan subgroup.
- The spark's worry about scalars is wrong. SL(22,C) with Λ²V + 18V* is an anomaly-free three-family set.
- Reproduced SU(5), SU(12), SU(20) and SU(11) first. All recovered.
- Factorising (p - δ)(A - B)(C - C*) = 3E gave the Pati-Salam type of V, and SL(12,C).
- Literal kill condition ("no multiplet appearing three times"): not met with V, Λ²V, S²V alone (now proved by counting), met once V x V-bar is allowed.
- `scan_sl.py`: up to n = 11, 754 shapes, 12 survive without hypercharge, none with it. At n = 12, 1766 shapes, 24 survive, and the SL(12,C) solution appears with its mirror images. The search found it without being told.
- All examples confirmed with random matrices in `check_independent.py`.

## 6. What the examples cost

Every rank-two example mixes whole and half-integer spin, even among gauge bosons. Requiring the right spins kills rank two completely. At rank three a trick (a self-dual multiplet with a non-zero cubic sum) cancels anomalies, but only for 3,584 families at n = 32. (**FALSE**, corrected 27 December 2026: an exact set has 512.) Proposed as the next question.

## 7. Second literature pass, with the final claims

Searched SO(8,C) and SO(14,C) gravi-weak models, SL(12,C) and similar with Pati-Salam, and spin-statistics in SL(2N,C). Nothing found that states these results. 2511.19210, section 7, notes the spin problem for antisymmetric SL(10,C) and SU(11)-type sets with V = Lorentz x SU(N). Credited.

**Status:** finished, waiting for a referee.

## 8. After the referee, 26 December 2026

An AI referee read the proofs line by line and wrote its own code ([REFEREE.md](REFEREE.md)). Verdict: holds with changes. A third AI agent checked each correction, reran the referee's scripts and applied all nine.

- **Section 6 above is wrong in one place.** "Requiring the right spins kills rank two completely" needs both rules: whole-number spin for gauge bosons, and only half-integer-spin multiplets for fermions. "Every rank-two example mixes" spins is also wrong, because the SL(64,R) one doesn't. With the first rule alone, SL(32,C) with 28V + Λ²V* has 28 families (rerun, cubic sum 0). README row marked FALSE and replaced.
- The referee's replacement (first rule alone means N is even) is in PROOF.md as a remark. The correcting agent read the argument and agrees, but no fresh referee has.
- PROOF CHANGE in Theorem 3, case 2: spreads of weights instead of largest weights. PROOF CHANGE in Theorem 8, shape I: the lepton doublet fixes γ = ±3, which rules out equal charges.
- "Anomaly-free" added to the literal reading of T17-101. V x V-bar in the SL(12,C) set stated as one complex field.
- Credits added after opening the papers: 0905.2658, 0909.4537 and 1809.03533. The key step of Theorem 1 is now marked KNOWN.
- No script changed. `verify.py` rerun, all pass.

**Status:** refereed by AI and corrected. No specialist has read it.
