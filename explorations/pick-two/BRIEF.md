# Working brief: can Wolfram-style networks have relativity?

Status: the first draft, kept as the agents saw it. 26 December 2026.

**Corrections since.** Claim B's wording is FALSE in three ways: a causal set has infinitely many events within one step, so its "finite dimension" must mean finitely many events per region; symmetries can also preserve a pair of light rays; and Leuenberger's full network doesn't have finite valence. If "Lorentz symmetry" means distances at large scales, Claim B is FALSE. See [grids/REPORT.md](grids/REPORT.md). [PROOF.md](PROOF.md) has the versions that stand.

**Setting.** A network of events. Each link points from one event to a later one, along a light ray or slower. "Valence" is the average number of links per event.

**Claim A (one spread of directions).** Take any finite spread of link directions in 3+1 dimensions. Averaged over the direction of the boost, a boost of rapidity h changes it by at least tanh(h/2) in total variation. A spread of light-speed links that looks the same in every direction in one frame meets this exactly. In 1+1 dimensions there's no such limit.

**Claim B (pick two).** A connected network can't have all three of these: finite valence, finite dimension (the number of events within r steps grows slower than exponentially), and Lorentz symmetry in 2+1 dimensions or more. Symmetries of the first two must leave one frame, or one light-ray direction, fixed. Each pair is possible:
- finite valence and finite dimension: an ordinary lattice
- finite dimension and Lorentz symmetry: a random causal set, where each event has infinitely many links
- finite valence and Lorentz symmetry: perhaps Leuenberger's interlaced grids, arXiv:2110.03388, if the number of events in a region is infinite

**Claim C (the price).** If every observer up to rapidity h is to find at least c links per event within rapidity d of their own motion, the valence must be at least c (sinh 2h - 2h)/(sinh 2d - 2d).

**Claim D (quantum branches).** If all branches share one causal graph, and energy is the flow of causal links, no quantum outcome can move mass. Each single history already has free choice of time slicing, so relativity of simultaneity doesn't need the branches to agree.
