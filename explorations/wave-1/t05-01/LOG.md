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
