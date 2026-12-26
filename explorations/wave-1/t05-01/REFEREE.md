# Referee report on T05-01

26 December 2026. I didn't do the original work. This is an AI review, not an outside specialist's.

## Verdict: true, but already known

**The physics and the numbers hold. I couldn't break them.** But both halves of the claim were public before this work was done, and the author's search missed them:

- Plates shifted sideways: a preprint of 16 December 2026 and another of 23 December 2026.
- Two matching bodies, one turned round, shifted along the joining line: the same 16 December preprint, which draws the same conclusion about the published theorem.

What I didn't find elsewhere is smaller: the certified values for these particular shapes, solid spires of uniform density, and the 72 degree safe zone.

## What I tried before reading the proof

**My own derivation of the test.** I started from the measure-and-feed-back picture of classical gravity. With measuring strength γ and force kernel K, the noise is γ/8 + Kγ⁻¹K/2. That equals K/2 plus a term that is never negative, so K/2 really is the least noise. A two-by-two positivity test on the partially transposed evolution then gives: entangled if and only if E1 E2 < 2X². Same threshold, sqrt(2).

**Independent numbers.** My scripts share no code with the author's. "Real space" means ordinary integrals over overlap areas, with no Bessel functions or closed block formulas.

| Check | Author | Mine | Script |
| --- | ---: | ---: | --- |
| Discs, thickness 0.1, gap 0.1, shift 1 | 1.373 +/- 0.0007 | 1.373183 | `ref_discs.py` |
| Half the thickness and gap | 1.182 | 1.182002 | same |
| Discs of thickness 1 | 2.845 | 2.844475 | same |
| Spires, wide ends facing | 1.30642895 | 1.306429 | `ref_spires.py` |
| Spires, same way up | 7.45522068 | 7.455221 | same |
| Lowest partial-transpose eigenvalue, discs | -0.0021 | -0.00213 | same, from a matrix exponential |
| Same, spires | -0.0089 | -0.00888 | same |
| Square plates, side 2 | 1.33427940 | 1.33427940 | `ref_plates_2612.py`, using formulas printed in arXiv 2612.39828 |

The discs keep entangling at larger shifts (G = 1.293 at shift 2). They stop at small ones: G = 1.500 at shift 0.5 and 2.146 at shift 0.02. So "shifted by about one radius" matters and the README should say so.

**Attacks that failed**

- *Overlap.* No branch of one body touches the other. A plane separates them in all four cases.
- *A different noise convention.* The factor of two is fixed by the derivation above and matches arXiv 2611.38148, 2411.02287 and 2612.39828.
- *More noise.* Handled correctly in section 0.
- *Smearing as the hidden cause.* It isn't. My integrals have none.
- *Breaking 72 degrees.* A dense scan of the single-wave bound gives 1.4180 at 72 degrees, 1.4159 at 72.1 and 1.4116 at 72.3, so the stated angle is right and nearly the best this method allows. 40,000 random striped plates within 72 degrees never went below G = 1.67, and the same search finds 1.04 at steeper angles (`ref_theorem3.py`).

## Reading the proof and scripts

I checked `PROOF.md` line by line and ran all three scripts. They pass, in about 39, 1 and 9 seconds.

- **Lemma 0:** correct, including the signs and the first-order argument.
- **Theorem 1:** correct.
- **Theorem 2:** correct. The bound on the thin skin holds near the tip too, because the lost region is never wider than about a/H.
- **Theorem 3:** correct. I rechecked the two-sheet minimum, the formula for c, both cases in step 3, and that the cos phi test matches b >= sqrt(2) on 200,000 random points.
- **Theorem 4:** correct, and its caveat is needed.
- **Certificates:** the cut-off bounds in `certify_discs.py` are valid. The arctan bracket in `boxes.py` is valid.

Nothing here is fatal.

## Closest earlier work

**1. Najwan Najah Al-Jiddah, "Hidden Switches in Gravitationally Mediated Entanglement", [Zenodo 10.5281/zenodo.25304596](https://doi.org/10.5281/zenodo.25304596), 16 December 2026.** Full text opened, chapters 3, 5.2, 6 and 7 read. It isn't peer reviewed and says large language models helped.

- *The flipped pair.* Section 3.1 takes two cylinders whose density fades from one end to the other, dense ends facing, one the mirror image of the other, both shifted along the axis. Proposition 3.1 certifies that they entangle, and that they don't once one is reversed. Remark 3.2 says: "The unsmeared continuum example establishes that the identical-profile hypothesis in [14] cannot simply be removed: plane separation and collinear displacement alone do not prevent entanglement in the TD model." Reference 14 is arXiv 2611.38148. This is the message of the author's theorem 2. I recomputed the unsmeared numbers and got all eight printed digits: G = 0.98837713 / 0.82901093 = 1.192 (`ref_prior_cylinders.py`).
- *The sideways discs.* The proof of theorem 5.5 takes "two identical thin discs" "translated laterally, parallel to their planes, by more than their diameters" and says that as thickness and gap shrink "the two contrasts converge in the Newtonian norm to the same signed sheet", "hence r → 1". Here r is 1/G. That is theorem 1, by the same argument. Chapter 7 certifies a sideways-shifted disc pair of finite size, one disc carrying a small insert, with slight smearing.
- *Safe zones.* Theorem 6.2 says that for shifts along the normal, at most one of the two orientations can entangle, and a mirror-symmetric body never does. That is theorem 3 at zero angle, with unequal bodies allowed. Theorem 6.5 covers spheres for "arbitrary translation lengths and directions", with r < 1/2 (G > 2). Theorem 6.1 gives a sharp rule for shifts along the normal: no entanglement unless the size along the line is above 60.88 gaps.

**2. Isaac Layton and Emanuele Panella, "Entanglement on a plate, served by classical gravity", [arXiv 2612.39828](https://arxiv.org/abs/2612.39828), 23 December 2026.** Opened. Appendix E has a section headed "Transverse superpositions with the plates facing each other". It concludes: "Thus sufficiently wide plates also entangle in the DP model when their superpositions are parallel to the separating plane." It gives exact integrals for any square plate, and they reproduce the author's certified 1.33427940. The main text also entangles plates whose branches interleave along the line. Panella is an author of 2611.38148 too, and this paper states that theorem's limit openly: "The common-plane bound for longitudinal superpositions assumes that the branch displacement is normal to the separating plane".

**3. Marc Sperzel, [Hexagon 2611.00327](https://hexagonmath.org/abs/2611.00327), version 4, 12 November 2026.** Opened and searched, not read end to end. It has the general entangling test for any finite set of branches. It also uses the "parallel-plate condenser" reason why facing discs look alike, though for branches spread over discs, not for solid discs.

**4. [arXiv 2611.38148](https://arxiv.org/abs/2611.38148) and [2411.02287](https://arxiv.org/abs/2411.02287).** Opened. The author's quotations are accurate, with one unfair cut (fix 4). 2411.02287 already had the sideways advantage for smeared points.

In fairness: the first two papers are ten and three days old, and the author's search was sensible. But one arXiv search for "classical gravity", entanglement and plates returns exactly one paper, number 2.

## Required fixes

1. **Status.** Mark claims 1 and 2 as KNOWN, credit both preprints at the top of `README.md` and `PROOF.md`, and correct "We found neither the plate and cone examples ... stated earlier". The certified values can stay as independent confirmation. Never present this as a new counterexample.
2. **Narrow the 72 degree claim.** Zero angle with unequal mirror-symmetric bodies, and spheres in every direction, were already covered. What looks new is the range from 0 to 72 degrees for mirror-symmetric bodies that aren't spherical. Replace the NUMERICAL sphere line (G >= 2.4) with the published theorem (G > 2, any direction).
3. **Give the ordinary explanation.** The README says seeing entanglement doesn't prove gravity is quantum, but never says where it comes from. In this model the noise at the two bodies is linked, as if a joint measurement were made on both. Layton and Panella say the entanglement "originates from the non-local noise kernel". [arXiv 2503.19774](https://arxiv.org/abs/2503.19774) argues that this breaks the locality the witness assumes, so the witness survives. [arXiv 2511.02683](https://arxiv.org/abs/2511.02683) argues the other way. (I read only those two abstracts.) Cite both.
4. **Be fair to 2611.38148.** The quoted caveat carries on: "However, scenarios in which this could happen – e.g. exploiting the nonlocality of the DP kernel – would need to be highly engineered". Add it. Say too that Corollary 2's force bound is stated "between spherical masses" and proved for spherically symmetric ones.
5. **State the scope inside the results.** Theorem 3 and README item 3 say classical gravity "never" entangles. Add "in this class: rigid bodies in two positions each, one noise kernel that is the same everywhere, and measuring errors uncorrelated with the kick they cause". Appendix F of 2612.39828 shows that dropping the last condition allows noise below the floor.
6. **Say how the shift matters.** At gap and thickness 0.1, a shift of 0.5 doesn't entangle.
7. **Optional.** Quote the 60.88 rule next to the cones. It explains why short cones fail.

## Knock-on effects for the idea list

- **T05-02** (ceiling of 0.0813): Inam Haq, [Zenodo 10.5281/zenodo.25513293](https://doi.org/10.5281/zenodo.25513293), 18 December 2026, already gives 0.081290 for any geometry, smearing and masses. Its theorem 2 also rules out a CHSH violation with two branches (T05-03). Its abstract says four or more branches can break that limit.
- **T05-05** (spheres in every direction): settled by theorem 6.5 of Al-Jiddah.
- **T05-04** (bodies that never overlap): the interleaved plates of 2612.39828 already show that "never overlap" isn't enough. Only the comb shape is left.
- The author's proposed idea on chunky convex bodies is partly covered by the same theorem 6.5. It stays open for bodies whose outside field isn't that of a point mass.

## How I searched

Web and arXiv listings for classical gravity with entanglement, plates, discs, cones, mirror images and separating planes; Semantic Scholar's list of papers citing 2411.02287 and 2611.38148; Zenodo. The Semantic Scholar list surfaced the 16 December preprint. Theorem 3's middle range didn't turn up, which isn't proof that it's new.

## What would change this verdict

A gap in Remark 3.2 or theorem 5.5 of Al-Jiddah, or in appendix E of Layton and Panella. I found none, and I reproduced the key number from each.

## Run my checks

    python scripts/referee/ref_discs.py
    python scripts/referee/ref_spires.py
    python scripts/referee/ref_theorem3.py         # about 45 seconds
    python scripts/referee/ref_plates_2612.py
    python scripts/referee/ref_prior_cylinders.py
