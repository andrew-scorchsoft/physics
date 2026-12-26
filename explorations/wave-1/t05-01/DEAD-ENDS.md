# Dead ends for T05-01

- **Claiming the sideways plates or the turned-round pair as new.** Both were published in December 2026: Zenodo 25304596 and arXiv 2612.39828.
- **"Any two bodies separated by a plane are safe."** FALSE, for sideways shifts and for flipped bodies shifted along the line.
- **Short shifts of thin discs.** With gap and thickness 0.1 radii, a shift of 0.5 radii gives G = 1.50 (certified), so no entanglement. A shift of one radius works.
- **Short fat shapes don't work sideways or flipped.** Hemispheres, flat faces together, have G = 2.94 even when touching. Cones need a height above about 10 radii. Discs as thick as their radius have G = 2.85 for a shift of one radius. NUMERICAL, apart from the thick disc (certified). For shifts along the line there is a published sharp rule: the size along the line must be above 60.88 gaps (Zenodo 25304596, theorem 6.1).
- **Two or three steps aren't enough for a flipped spire.** With a gap of 0.05 half-widths and height up to 40, the best found with four blocks was 1.48. The loss at the ledges has to be spread out. NUMERICAL, a rough optimiser run.
- **A bound from the plane alone can't give sqrt(2).** For arbitrary shapes each lateral wave only obeys E >= e^{qg}|X|, which tends to 1 at long wavelengths. Some assumption about shape or direction is needed.
- **The single-wave angle isn't known to be sharp.** One lateral wave reaches the limit at 72.18 degrees, but it needs negative density. Adding the uniform background to make a real plate raises the smallest angle we found to about 79.1.
- **A random search doesn't find flipped counterexamples.** 60,000 random layered bodies without mirror symmetry never got below 2.09, though planted ones reach 1.16. So that search on its own would have given the wrong answer.
