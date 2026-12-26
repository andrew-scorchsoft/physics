# T17-28: can gravity be trapped on a wall in a world without gravity?

**Question.** Suppose our four-dimensional world is the surface of ordinary quantum matter with more dimensions and no gravity of its own. Could a graviton appear as a ripple living only on that surface?

**Answer.** Not as a sharp, massless particle, provided energy in the big world can be added up point by point and gives the same total whatever shape of box you add it up in. The symmetries along the surface stop any local energy density from registering such a graviton properly, so the adding up can't give the right answer. This holds even if the surrounding matter has light excitations of its own, which was the worrying case.

The basic idea isn't ours. Elvang and Polchinski wrote it in one bracketed sentence in 2002. What we add is a proof that avoids the difficult integral, plus examples showing why the obvious proof isn't enough. An AI wrote this and a second AI refereed it. No human specialist has checked it.

## The claims

1. **PROVED (with stated hypotheses).** Take any theory with 4D Poincaré symmetry along a wall and any fixed arrangement in the other directions. Suppose it has a tensor `T^{mu nu}(x,y)` that is a genuine 4D tensor at each depth `y`, and suppose its local energy adds up to the total energy on one-particle edge states, whatever the shape of the box: its length along the wall and its depth must be free to grow independently, or at least in every ratio within some range. Then no discrete massless particle has `|helicity| > 1`. If it carries a charge with a covariant local current that adds up in the same way, then `|helicity| <= 1/2`. No gap, locality, conservation or continuity at zero momentum transfer is needed. See [PROOF.md](PROOF.md).
2. **FALSE.** The entry's first lemma, that integrating a covariant conserved bulk tensor across the wall always gives a well-defined 4D tensor with the right total. An exact free-field example, found by the referee, has a gapless bulk and an edge particle, and its integral diverges at every non-zero momentum transfer. A second example, with constant coefficients but worked out only to first order in an unstable cubic coupling, has a total that drifts like the logarithm of the box's shape.
3. **FALSE.** That one shape of box is enough. An explicit helicity-two tensor, also found by the referee, gives exactly the right energy in every large box as deep as it is long, but four times too much in a box half as deep. Our first version wrongly allowed this case.
4. **KNOWN.** The headline as a remark, for a Poincaré-invariant edge (Elvang and Polchinski), and the Weinberg-Witten theorem itself.

The registry claim follows from claim 1 if "local conserved stress tensor" means one whose energy density really does add up to the energy in this sense. Without that, we haven't proved it.

## Why it works

The wall breaks movement in depth but keeps the symmetries along the wall. So each thin slice already has a proper 4D energy tensor. Weinberg and Witten's rotation argument says a slice gives exactly zero whenever the graviton's incoming and outgoing momenta point in different directions. Adding up zeros gives zero, however deep you go. That leaves the case where the two momenta are exactly parallel. Contributions there are possible, but they scale with the wrong power of energy. They can imitate the right total in one shape of box, but not in several.

## How to check it

`python scripts/verify.py` (a few seconds; needs numpy, scipy and sympy). It recovers the published helicity limits, catches a planted false graviton tensor, runs a gapless example that works and two that break the naive lemma, and tests the parallel-momentum loophole and the one-shape trap. The referee's separate checks are in `scripts/referee/referee_checks.py`, with the report in [REFEREE.md](REFEREE.md). The script supports the proof and doesn't replace it.

## Limits

- **Blurred gravitons aren't covered.** With a gapless bulk, a wall graviton may mix into a resonance with no exact particle state, as in Dvali-Gabadadze-Porrati models. The theorem says nothing about those, or about a graviton with a tiny mass. The gap is real: a free massive spin-two particle has a covariant energy tensor with a point-like helicity-two part, however small its mass (`verify.py`, check H).
- **It needs a covariant energy tensor.** Gravity in the bulk, a free graviton added by hand, gauge-dependent tensors, string-localised tensors, broken Lorentz symmetry and emergent extra dimensions all escape.
- **"Adds up" is a real assumption.** We give a sufficient condition (energy bounds and convergence that hold for box length and depth separately) but don't prove that every local theory meets it.
- **The wall must be four-dimensional.** Any number of extra dimensions is fine.

**For unification:** it narrows one route. "Our gravity is an edge effect of ordinary higher-dimensional matter" has to give up an exactly massless graviton, exact Lorentz symmetry along the wall, or a local energy density. It says nothing against theories that already do, including string theory and holography.

## Closest earlier work

Searched on 2026-12-26 with web search and, by the referee, INSPIRE citation lists (titles only). The web searches paired Weinberg-Witten with brane, defect, domain wall, boundary, edge mode, warped space, boundary conformal field theory, emergent graviton and quantum Hall. Opened:

- **Elvang and Polchinski, "The Quantum Hall Effect on R^4", hep-th/0209104, conclusions.** They say Weinberg-Witten would remove helicity two, "(Note that the energy-momentum tensor in four spatial dimensions reduces to an energy-momentum tensor in the three-dimensional boundary theory by integrating over x4.)" This has our headline. It doesn't discuss convergence. In fairness, it's a remark about a system with an edge, not a claimed general theorem, and we found no error in its conclusion.
- **Betzios, Kiritsis and Niarchos, "Emergent gravity from hidden sectors and TT deformations", arXiv:2010.04729, sec. 8, item 7.** "However, we have seen that theories with a continuous spectrum, extending down to zero mass avoid the theorem." Our result limits how far that can be taken: a continuum alone doesn't permit an exact massless particle under our hypotheses. In fairness, their gravitons in the continuous case are resonances or a non-local interaction, which our theorem doesn't cover, so there's no contradiction. An exact discrete massless state in their setup, with an energy tensor that adds up, would change our mind.
- **Lorce and Lowdon, arXiv:2004.13057, introduction.** The closest we found to our parallel-momentum step. They say "potential discontinuities can in fact occur when p' = p due to the distributional nature of the matrix elements", and that "by making the additional assumption that the corresponding QFT is a local theory, this argument can be made consistent", citing Lopuszanski's 1984 paper. So in ordinary 4D, locality is reported to do the job we give to "adds up". In fairness, they report this rather than prove it, and there's no wall.
- **Loebbert's essay on Weinberg-Witten, Ann. Phys. 17, 803 (2008).** A careful 4D review, including the forward limit. A footnote quotes Lopuszanski: "We complete the proof of the theorem, as that given by Weinberg and Witten it is inconclusive". In fairness, Loebbert disagrees, and says that Weinberg and Witten never needed continuity.
- **Benedetti, Casini and Magan, arXiv:2205.03412, sec. 6.** Another proof, using generalised symmetries, with extensions to other dimensions and representations. No walls.
- **Mund, Rehren and Schroer, arXiv:1703.04407.** Energy tensors for every helicity that depend on a string direction, so they aren't covariant in our sense.
- **Nitti, arXiv:0801.4793, and hep-th/0611344.** They link the absence of holographic 4D gravitons to the theorem in the 4D dual, not on a wall.
- **Jenkins, arXiv:0904.0453; hep-th/0303249; arXiv:2012.06409.** Loopholes, and brane models that start with bulk gravity.

**Not opened:** the original Weinberg-Witten paper (we relied on the reviews above), and Lopuszanski, J. Math. Phys. 25, 3503 (1984) and 29, 1253 (1988). From the quotations above, Lopuszanski's 1984 paper probably contains a 4D version of step 3, so we don't claim that step is new. We found no earlier written slice-by-slice wall proof in the searches above, but that doesn't show that none exists.

See also [LOG.md](LOG.md), [DEAD-ENDS.md](DEAD-ENDS.md) and [proposals.jsonl](proposals.jsonl).
