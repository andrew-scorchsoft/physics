# Adversarial review of three precursor manuscripts

2 January 2027. Commissioned by Andrew Ward, done by Claude agents on branch `claude/wizardly-newton-ufrpuq`. OpenAI agents wrote the three manuscripts. **No specialist has checked any of this.** An AI panel isn't peer review.

## Verdicts

| Manuscript | As received | After correction | May the D3 theorem cite it? |
|---|---|---|---|
| [Giant-graviton localisation](../d425/GIANT-PAPER-DRAFT.md) | **PASS WITHIN STATED SCOPE**, seven edits | **PASS WITHIN STATED SCOPE** | Yes, for one statement about the sphere-integrated correlator. Not for a flat-brane coefficient |
| [Ramond sewing face in the IIB annulus](../thesis-synthesis-20270101/PAPER-DRAFT.md) | **REPAIRABLE** | **PASS WITHIN STATED SCOPE** for the local term only | Only for the local term and its sign. Never for a₁ = 1/8. The D3 argument doesn't need it |
| [Mixed cut of the wrapped M5](../d414/M5-MIXED-CUT-PAPER-DRAFT.md) | **REPAIRABLE** | **PASS WITHIN STATED SCOPE**, with one stated assumption | Only as a fixed-area cut in the leading effective theory, or as an example of the method failing at the next order |

**The main points**

- We broke no central calculation. Separate derivations by agents who hadn't seen our work reached the same three results.
- All three papers said more than they showed, or credited less than they should. The worst case was the annulus table adding up to 1/8. **We removed it.**
- **None of them supplies the missing step of the D3 theorem.** That step is the first √g_B correction to the two-graviton coefficient on a flat brane, plus the matching assumptions behind the transfer.
- None of the three is a breakthrough. The giant-graviton paper is the strongest: a direct derivation of numbers that modular symmetry had already predicted.

## How it was done

| | Blind derivation | Hostile referee | Recheck after edits |
|---|---|---|---|
| Giant | [A-BLIND](A-BLIND.md) | [A-HOSTILE](A-HOSTILE.md) | [A-RECHECK](A-RECHECK.md) |
| Annulus | [B-BLIND](B-BLIND.md) | [B-HOSTILE](B-HOSTILE.md) | [B-RECHECK](B-RECHECK.md), [B-ZERO-MODE-READ](B-ZERO-MODE-READ.md) |
| M5 | [C-BLIND](C-BLIND.md) | [C-HOSTILE](C-HOSTILE.md) | [C-RECHECK](C-RECHECK.md), [C-FINAL-READ](C-FINAL-READ.md) |

One agent checked [what depends on what](D-DEPENDENCY.md). Another did the [prior-art search](D-PRIOR-ART.md) and checked the citations.

**How blind was blind?**

- Each blind agent got source papers and a question, with no manuscript, notes or target value of ours. It worked outside the repository.
- The repository's rules file is shown to every agent. It names two of our projects, G49 and D358, but gives no result.
- The annulus question pointed at the interface and asked whether a term belongs there. So that test is blind to the size and sign, but **not** to the idea that something might be missing. Its brief also quoted the predicted value of a₁.
- The hostile referees and rechecking agents had read the manuscripts. They are not blind.
- All reviewers are from one AI family. They could share a mistake.

## 1. Giant-graviton localisation

**Claim.** At fixed charge k and coupling y > 0, the charge-k part of the integrated correlator tends to −2σ₋₁(k) e^{2πikτ} as N → ∞, for U(N) and SU(N).

**Confirmed**

| What | How |
|---|---|
| The limit −2σ₋₁(k) | Derived again blind by a different route: round sphere, with the source's derivative multiplying a pole. The manuscript works off the round sphere |
| Every numbered equation | Hostile re-derivation. None failed |
| Finite-rank values | 120 blind values, U(N) and SU(N), N = 2 to 4, k = 1 to 4, y = 0.1 to 5, agree with the manuscript's formula to 5×10⁻⁹. NUMERICAL, [a_blind_compare.py](a_blind_compare.py) |
| The published spectral formula | Agrees at charges the source paper didn't test, once multiplied by −2 (see below). NUMERICAL |
| Exact weak-coupling fractions, such as −32440/19683 | Found blind. Same fractions |
| Next order, proportional to N^(−1/2) | Matches the known E(3/2) term in size and dependence on k and y. NUMERICAL, with no error bound |

**Where the manuscript does better than the blind derivation.** For composite k the blind agent checked its rectangle coefficients by computer only, to k = 14. The manuscript's off-round path derives them.

**What was wrong, now corrected**

- It didn't credit reference [3] (1912.13365) for the same sum without heavy operators. Our first correction then overstated [3], whose rectangle formula is proved only for 1×k and checked to k = 20. That's fixed too.
- It cited web-page equation numbers that don't match the PDF.
- It didn't say that the papers defining the correlator print the instanton weight at charge one only. Above that, the weight is an **input** from another paper.
- It didn't say that σ₋₁ comes from the rectangle weights, which were known. The new content is that the dressed determinant factor tends to 1.
- The finite-rank comparison was missing, and four quoted numbers had no script.

**A likely slip in a source paper.** The finite-rank formula printed in arXiv v1 and v2 of 2603.20083, (10) with (14)–(15) or (33), seems to lack an overall factor of −2.

- Two of our agents found this separately. The second confirmed it from that paper's own definition, one-loop term and large-rank results.
- That paper's stated results, (12), (25) and (28), are right, and so is ours, which uses them.
- We haven't seen the published journal version, which may already have it fixed.
- For SU(N) the factor is exact only for the part that is rational in N.

**Still unresolved**

- Whether the charge ≥ 2 source weight is the physical one. Agreement with the spectral formula supports it but doesn't prove it.
- A bound on the N^(−1/2) remainder, growing k or N together, and the sum over charges.
- The flat-brane limit. Nothing here decides it.

**Self-contained?** Yes, as a reference for the sphere statement.

## 2. Ramond sewing face in the IIB annulus

**Claim.** In matched symmetric disc germs, moving one picture-changing operator across the curved Ramond sewing face gives +8J, against +J for the auxiliary loop, where J = 2L − π + O(1/L) and L = λ̃.

**Confirmed**

| What | How |
|---|---|
| Size and sign: 16L − 8π + 12/L for the first representative | Derived blind from the thesis, with the same sign as the auxiliary loop. The hostile referee also rebuilt it from disc correlators and Stokes' theorem |
| 24L − 8π + 10/L for the second, including the 4du term | Blind, and hostile with a full torus correlator. NUMERICAL to 10⁻⁶ |
| Sewing geometry and every cutoff number | Rebuilt separately. One number was wrong at the fourth decimal |
| The thesis prints no such term | Checked on page images. Page 116 keeps both changers on the closed puncture on both sides, for every spin structure |

**What was wrong, now corrected**

- **The seven-row table adding up to 1/8 has gone.** The paper derives only two of its rows. Three others quietly replaced the thesis's own values. The target was known throughout, and some rows were corrected after a first attempt missed it. [NOTE](../thesis-synthesis-20270101/NOTE.md) keeps the record.
- **The term on its own makes the thesis worse.** It moves the printed value from 17/128 − 3L/(64π) to 9/128 + 5L/(64π), further from 1/8. The paper didn't say so.
- **The thesis misprints one entry.** If (2.155) is used in place of (2.49), the printed sum gives exactly 1/8 − 3L/(64π) with no new term. So matching the constant proves nothing.
- **The −8π isn't universal.** Rescaling the open punctures' local coordinates changes it. The abstract now says so.
- **The cancellation in section 5 is an identity**, by Stokes and Jacobi. It doesn't show the list of terms is complete.
- The sign's history is now told in full: our first locked sign was wrong.
- The paper said the thesis couldn't be obtained. It can. Every quoted equation has been compared with its page.

**A discrepancy we couldn't settle.** It concerns the position trace:

| Source | Value | How |
|---|---:|---|
| Thesis | −10L − π | as printed |
| Our old table, from [D392](../d392/README.md) | −20L + 4π | computed there from the local maps |
| Blind agent here | −20L − 6π | drops a factor of 2 it says is wrong, and keeps the thesis's other constants without recomputing them |

Both of ours agree on the −20L. With the last value, the new term and everything else as printed, L cancels and a₁ = 1/32, **not** 1/8. The blind agent doesn't offer that as the answer. It shows that removing the unwanted L doesn't by itself pick out 1/8. This review didn't reproduce the 1/8 in result R1298, and it didn't test the whole of it either.

**Still unresolved (irreducible blockers for a₁)**

1. Does the self-sewn Ramond propagator carry the 𝒳₀ of the thesis's (2.173)? The general construction in 1907.10632 says it should. No specialist has confirmed that it applies here.
2. Is there a finite compensating term in the integral over the sixteen fermionic collective coordinates?
3. Are there other interfaces or corners of the same size?
4. Every measure factor and trace needs deriving in one prescription.

**Self-contained?** Yes, for the local one-form, its sign relative to the auxiliary loop, and the two integrals. The absolute conversion still leans on a research note.

## 3. Mixed cut of the wrapped M5

**Claim.** At fixed torus area, the projected tensor–tensor–graviton two-particle cut of the minimal (2,0) multiplet is 30 times one real scalar's at order s², and 70 times at order s³.

**Confirmed**

| What | How |
|---|---|
| 30 and 70, the sector weights, the threshold behaviour | Derived blind from component fields and again by superspace. The hostile referee used explicit Dirac, Proca and tensor polarisations |
| The loop constant V/(24π) for one scalar | Blind and hostile |
| The absolute coefficient | With the D3 tension restored, it reproduces the known disc correction and known charge dependence |
| A sharp cutoff and proper time give the same nonzero-charge coefficient | Proof added, and rechecked |
| The quantity really is a cut, not an integrand | Yes |

**What was wrong, now corrected**

- **A missing argument.** Nothing said why the cut fixes the s² coefficient, when a local term might change it. The paper now argues it, **assuming** loop numerators are polynomial in momenta and masses.
- **The σ₋₁(k) is automatic.** Any torus sum with a constant logarithmic coefficient gives it, even for a single scalar. Only the 30 tests the multiplet. It isn't support for the D3 modular weight.
- **The coupling was already known.** Lin, Shao, Wang and Yin (3.11) have its modular coefficient. The paper now credits that, and narrows its own claim.
- One duality statement was false as written: it holds for lowered vectors, not for covectors. I checked this myself.
- "Twice-subtracted" should have been three subtractions.
- The regulator claim held only in one order of limits. The paper now says which.
- Section 7 was oversold. The mismatch at the next order is what power counting predicts, not a discovery.
- Two sentences quoted checks that no script contained. They've been removed.

**Still unresolved**

- The polynomial-numerator assumption, and a symmetric local regulator for a chiral tensor. Both are standard, neither is proved here. There's good support: a loop calculation that doesn't use the cut, with the vertices of an actual M5 action, gives the tensor's share as 13 and 45, as the cut does ([c_final_tensor_loop.py](c_final_tensor_loop.py)). Nobody has done the same for the fermions.
- Anything at V → 0, where the M5 effective theory stops applying.

**Self-contained?** Yes, for the fixed-area statement.

## 4. Across the three

**Does one prop up another?** No. None uses a result from another, so one failing wouldn't touch the rest.

**Shared factors and hidden answers**

- The giant and M5 papers both show σ₋₁(k). They get it for different elementary reasons, and their signs and normalisations differ. It shouldn't be counted as two confirmations.
- We found no fitted constant in the giant or M5 papers. In the annulus the target was known while errors were being fixed, which is why the table went.
- "Half order" means three different things: N^(−1/2) for the giant, one power of 1/y for the annulus, and 1/√y for the M5 and the D3 theorem. Only the last is the D3 question.

**What the D3 theorem may say**

| Source | Safe wording |
|---|---|
| Giant | "In the round-sphere prescription of 2403.17263 and 2603.20083, with the source character of 1507.05426 above charge one, the charge-k part of the maximal-giant integrated correlator tends to −2σ₋₁(k) e^{2πikτ} as N → ∞ at fixed k and y." |
| Annulus | "For matched symmetric disc germs, in the stated order of limits, moving one picture changer across the curved Ramond sewing face contributes +8J, against +J for the auxiliary field." |
| M5 | "At fixed torus area the minimal (2,0) multiplet's projected mixed cut is 30 times one real scalar's at order s², and the same model fails at the next order." |

**Where our own notes go too far.** [d425/README](../d425/README.md) said the D⁴F⁴ coefficient "vanishes". It now says it *would* vanish, and under what conditions. We left these closed notes alone, and this report governs how to read them:

- d416 calls the M5 cut "complete". Read: every physical state, in one projected channel.
- d417, d420 and d421 describe 1/8 as strengthened by D411. Read: a formal result within one prescription.

**Prior art.** On 2 January 2027 we searched arXiv, INSPIRE, Zenodo, GitHub and the web.

- **Giant:** the numbers are KNOWN. We found no earlier direct derivation above charge one.
- **Annulus:** we found no earlier evaluation of this term. Kim's 2601.08973 is the closest.
- **M5:** the coupling is KNOWN. We found no earlier example of this particular cut.

Citing lists were mostly read by title, so an earlier example could have been missed.

## 5. What changed in the manuscripts

- **All three:** plain authorship and status lines, page-checked equation numbers, named open questions, working commands, a link to this report, and maths in the format GitHub expects.
- **Attribution:** Andrew Ward set the direction. OpenAI agents wrote the calculations and first drafts, except D391 and D392, which are Claude's. This review, the added arguments and the edits are Claude's.
- **Arguments added here**, so not covered by the original checks: the M5 cut and cutoff arguments; the annulus's second sign argument and its germ-dependence paragraph; the giant's rank-increment structure and N^(−1/2) remark.

**What the rechecks caught in our own edits.** Every added argument went to an agent who hadn't written it. They found these, all now corrected:

- **Annulus, second sign argument.** It claimed to fix the whole term. It fixes only one component, and it needs an input from the paper's section 4. One sentence was false as written.
- **Annulus, zero-mode states.** The first recheck argued that removing these states can't cancel the new term. A third agent found the conclusion right but the reason wrong. It also limited the conclusion: the states come back as external legs, where a compensating shift is allowed.
- **Annulus, thesis phases.** We had said unfairly that the thesis's entries cancel. With its own labels they add up.
- **M5.** One sentence credited a check with testing more than it did. A new script fills most of that gap.
- **Giant.** The −2 was described too loosely, and two of the terms that vanish at large rank fall off exponentially in √N, not in N.

**What nobody else has read.** The last round of fixes uses wording proposed by the rechecking agents, and I applied it. No further agent has read those sentences. They're listed as replacement text in [A-RECHECK](A-RECHECK.md), [B-ZERO-MODE-READ](B-ZERO-MODE-READ.md) and [C-FINAL-READ](C-FINAL-READ.md).

## 6. Checks run

All run on 2 January 2027, several at a time on four cores, about two minutes in all.

| Group | Scripts | Result |
|---|---|---|
| Giant, original | `../d425/`: `check_giant.py`, `check_tail.py`, `check_allk.py` | 3 of 3 pass |
| Annulus, original | three in `../d404`, four in `../d405`, one in `../d406` | 8 of 8 pass |
| M5, original | `../d413/check_controls.py`, `../d414/check_supersum.py`, `../d416/check_controls.py` | 3 of 3 pass |
| Limits the papers cite | `../d427/check_endpoint.py`, `../d428/check_source.py`, `../d428/check_spectral.py` | 3 of 3 pass |
| This review | every `a_`, `b_`, `c_` and `d_` script in this folder | 29 of 29 pass |
| Blind giant work | 11 in [a-blind](a-blind), which need `pip install python-flint` | 11 of 11 run without error |
| Formulas | all 1,085 in the three manuscripts, parsed with KaTeX | no errors |
| Repository | `tools/build.py`, `tools/check.py` | pass |

**What "pass" means.** The original scripts and the review's own stop with an error if a check fails. The blind giant scripts, and five of the blind annulus and M5 ones, only print numbers. Their reports quote those numbers, and [a_blind_compare.py](a_blind_compare.py) tests the giant ones properly.

**Links.** All 41 other outside links open. The Harvard record page refuses automated requests, so test that one in a browser.

**Not done.** No house-style PDF was made, because XeLaTeX isn't installed here. We haven't looked at the pages as GitHub shows them.

To repeat this review's checks:

~~~sh
cd explorations/five-track-audit/g49-subleading/precursor-review-20270102
for s in a_*.py b_*.py c_*.py d_*.py; do python -B "$s" > /dev/null || echo "FAILED $s"; done
~~~

## 7. What this leaves open

1. **Annulus:** derive the fermionic collective-coordinate integral using the same 𝒳₀ rule for every Ramond sewing. Does it contain a term that compensates the new one? A test that needs no target value: is the full sum free of L, and unchanged when the open punctures' coordinates are rescaled?
2. **Annulus:** which position trace is right: −10L − π, −20L + 4π or −20L − 6π?
3. **Giant:** can the finite-rank formula be proved equal to the spectral formula at every charge? The numbers say yes.
4. **Giant to D3:** does the large-radius limit commute with the integral at nonzero charge? Without that, the giant result says nothing about a flat brane.

Nobody outside has been contacted, and nothing has been submitted, released or deposited.
