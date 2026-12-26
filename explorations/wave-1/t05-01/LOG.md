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
