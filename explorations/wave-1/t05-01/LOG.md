# Log for T05-01

## 2026-12-26

**Papers opened.** Read the full text (TeX source or PDF) of:

- arXiv 2611.38148, Braccini, Panella, Serafini, Bose, Oppenheim, "Millimetre-scale experiments can test the quantum nature of spacetime".
- arXiv 2411.02287, Trillo and Navascués, main text and appendices A and B.
- arXiv 2411.12631, Tang et al., "Optimal form factors". Read the main text, not the appendix.
- arXiv 2603.26075 (Fabiano et al.), 2501.16253 (Angeli and Carlesso) and 1612.07735 (Altamirano et al.): searched the text for geometry, plates and overlap. Not read end to end.

**What 2611.38148 really says.** Its theorem has the shift along the line joining the masses, and both bodies share one density profile in one orientation. The abstract and Corollary 1 say "separated by a plane" with no mention of the shift direction. Its appendix also says it does not claim the result for every pair of bodies that never overlap.

**Kill test, written before running it.** Two uniform discs, radius 1, thickness 0.1, clear gap 0.1 (so centre distance 0.2), both shifted sideways by 1. Compute G = (self-energy change)/(cross-energy change). The claim dies if a rigorous lower bound gives G >= sqrt(2), or if the partial transpose of the evolved state stays non-negative at all times although G < sqrt(2).
Planted failure: the same discs shifted along the joining line must come out with G >= 2 (the published theorem), and a thick pair (thickness = radius) must fail to entangle. If the code calls either one entangled, the code is wrong.

**Tools checked.** Reproduced: the sphere value G = 4 at contact for small shifts (2611.38148), and the critical distances 0.850872 and 2.21093 smearing lengths (2411.02287).

**Kill test result: the claim survives.** Discs give G = 1.373 +/- 0.0007 by ball arithmetic. The planted cases came out right: thick discs 2.845, shift along the line 3.8. The partial transpose is negative at x = 0.34 (-0.0021), from the density matrix and from the closed formula. A second method (floating-point sum over waves) gives 1.37318.

**Simple reason found.** As plates get thin and close, self and cross energies become equal, so G -> 1. That is a three-line proof (theorem 1), stronger than one example.

**Change of course.** Bounding each lateral wave showed that the published bound of 2 relies on both bodies being the same way up. That suggested bodies with a wide face and a slowly fading back, turned to face each other. A tapered pair shifted along the joining line reaches G < sqrt(2). It is more meaningful than the plates because it uses the standard layout, so we proved and certified it (theorem 2).

**A mistake caught.** The first cone code used slabs thicker than the cone's steps and gave nonsense (G near 1e11). Replaced by thin sheets, then checked against exact block formulas.

**Repair.** Asked what extra assumption restores safety. Mirror symmetry of each body plus a shift within 72 degrees of the normal is enough (theorem 3). First tried tan = 3.11 (72.17 degrees). The interval check failed because the margin was too thin for its step size, so we state 72 degrees with 3.09.

**A control that failed.** A random search over bodies without mirror symmetry was meant to find G < sqrt(2) and didn't (smallest 2.09). Replaced by a planted fading stack, which gives 1.159. Lesson noted in DEAD-ENDS.md.

**Final run.** `verify.py`, `certify_discs.py` and `explore_design.py` all pass.

## 2026-12-26, after the referee's report

**Main change: the headline is now KNOWN, not a new counterexample.** The referee named two preprints our search missed. We opened both and checked the passages ourselves.

- Al-Jiddah, Zenodo 25304596, 16 December 2026. The proof of theorem 5.5 has thin discs "translated laterally, parallel to their planes" with "r → 1", where r = 1/G. Proposition 3.1 and remark 3.2 have the turned-round pair and the same remark about 2611.38148. Correct as reported.
- Layton and Panella, arXiv 2612.39828, 23 December 2026. Appendix E has the sideways plates. Correct as reported.

**The referee's points, one by one.**

1. *Mark claims 1 and 2 as KNOWN.* Accepted. Both preprints are credited at the top of README.md and PROOF.md, and the sentence saying we found neither example is gone.
2. *Narrow the 72 degree claim.* Accepted. We also note that Al-Jiddah's theorem 6.2 is stronger than ours at zero angle, because one symmetric body is enough. The sphere line now cites theorem 6.5. We didn't check its proof line by line. Instead `explore_design.py` tests it on 800,000 random pairs of shifts: smallest G 2.40, so no violation.
3. *Give the ordinary explanation.* Accepted, with both sides of the locality argument. We read only the abstracts of 2503.19774 and 2511.02683.
4. *Be fair to 2611.38148.* Accepted, with one correction to the referee. In Corollary 2, "between spherical masses" describes the force test. The masses that would be entangled are only called "masses whose bare configurations are plane-separated". So a wide reading is still possible and still fails. README.md now says that, and that the supporting appendix treats identical spherically symmetric bodies.
5. *State the scope inside the results.* Accepted.
6. *Say that the shift size matters.* Accepted. We added a certified control: shift 0.5 gives G = 1.50 +/- 0.0013, no entanglement.
7. *Quote the 60.88 rule.* Accepted.

**Another credit.** The deepest partial transpose, -0.081, is also published: Haq, Zenodo 25513293, 18 December 2026.

**A fresh search for the 72 degree range.** Web, arXiv and Zenodo searches for tilted shifts, critical angles and mirror-symmetric bodies. One new relevant record: Shmalo, Zenodo 25642913, 26 December 2026. Its text, searched but not read end to end, treats smeared point masses behind a slab, including tilted ones, but not unsmeared solid bodies. We found no earlier version of the range.

**A weak test caught.** The first random search over sphere shifts gave a smallest G of 2.82, although our older sideways scan had reached 2.40. Random directions almost never give the worst case, which is two long, nearly parallel shifts. Half the samples now aim at it.

**Idea list.** We checked the referee's challenges against the sources and kept them, merging two separate challenges to T05-04 into one.

**Final run.** All three of our scripts and all five of the referee's pass.
