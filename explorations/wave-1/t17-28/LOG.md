# Log for T17-28

## 2026-12-26

**Start.** Read the registry entry, the scorer notes and the rubric. There was no earlier folder for this idea.

**Literature, first pass.** Found an important earlier statement. Elvang and Polchinski, "The Quantum Hall Effect on R^4" (hep-th/0209104), conclusions, p. 22, discuss Zhang and Hu's proposal that gravitons live on the edge of a five-dimensional quantum Hall liquid. They say Weinberg-Witten would remove the helicity-two states if the edge became Poincaré invariant, and add in brackets that the energy-momentum tensor in four spatial dimensions "reduces to an energy-momentum tensor in the three-dimensional boundary theory by integrating over x4". So the headline of T17-28 was written down in 2002, as a remark. They don't discuss convergence. (KNOWN as a remark.)

**Also opened.** hep-th/0611344 says the failure to find 4D gravitons in its holographic models "reflects" Weinberg-Witten. Nitti (0801.4793, p. 13) says the theorem "does not straightforwardly apply to our case" but may explain some of the difficulties. (Corrected after the referee's report: an earlier version credited "reflects" to both.) Both mean the theorem in the 4D dual theory, not for a wall. Benedetti, Casini and Magan (2205.03412, sec. 6) give a different proof from generalised symmetries and extend it to other dimensions, not to walls. Loebbert's review essay (Ann. Phys. 17, 803) treats the forward limit p' -> p with care. Chen, Joung and Mkrtchyan (2604.11884) get linearised 4D gravity as edge modes of a 5D topological field: a natural candidate counterexample, see below.

**Idea.** The wall keeps 4D Poincare symmetry, so for each fixed depth z the 4D block T^{mu nu}(x,z) is already a 4D tensor field. Run the rotation part of Weinberg-Witten on each slice first, before integrating. If every slice gives zero, there is nothing to converge.

**Kill test, written before running it.**
- Test A. For helicity h, count covariant kernels <p',h|T^{mu nu}(0,z)|p,h> at non-collinear null p, p'. FAILS THE CLAIM if any survives for |h| > 1. Tool check: must recover the published thresholds (|h| <= 1 for T, |h| <= 1/2 for a current), and explicit Weyl and Maxwell kernels must pass a random-Lorentz covariance check.
- Planted failure. A free-graviton pseudotensor with the right energy but gauge-dependent polarisations must be flagged as not covariant.
- Test B. Look for a gapless-bulk example in which the z-integral of a covariant conserved tensor diverges or the total depends on how the cut-offs are removed. If found, the entry's first lemma is FALSE as written, and the theorem needs a stated hypothesis.
- Test C. Slices can still hide something on the measure-zero set p' parallel to p. FAILS THE PROOF if a covariant distribution living only there can supply the energy.
- Test D. Try to build a massless helicity-two edge mode from a healthy massive 5D spin-two field with a z-dependent mass.

**Ran `scripts/verify.py` (about 1 second).**
- Test A: PASSED. Number of allowed kernels for h = 0, 1/2, 1, 3/2, 2: T gives 6, 4, 1, 0, 0; a current gives 2, 1, 0, 0, 0. That recovers the published thresholds. The Weyl and Maxwell kernels pass, and the planted graviton pseudotensor is caught.
- Test B: found one, so the entry's FIRST LEMMA IS FALSE AS WRITTEN. Take a massless scalar on the wall sourcing a massless bulk scalar Phi, and use the equally conserved and covariant tensor T' = T + v(d^M d^N - eta^{MN} box)Phi. At each non-collinear q the z-integral converges, but it goes like 1/q_perp^2 near the forward direction. The extra "total energy" then runs like -log(L/R), depending on the shape of the box. The trap needs a scalar operator to have a non-zero matrix element, so it can't happen between states of one non-zero helicity.
- Test C: a real near miss. A covariant kernel K^00 = (E'-E)^2 delta^2(p'_perp), living only at parallel momenta, gives a finite, cut-off independent total. But it is 1/(4 pi E), not E. Boost covariance fixes the power, so the loophole closes for all such kernels (PROOF.md, step 3).
- Test D: failed to build one. A healthy massive spin-two field needs int m^2 psi^2 = -int psi'^2 < 0 for a massless edge mode, so m^2 is negative somewhere and the vector part has a wrong-sign kinetic term there.

**Change of course.** Drop "integrate, then apply Weinberg-Witten". Use "apply it on each slice, then integrate zero". This needs no convergence, conservation, locality or gap. What is left is one honest hypothesis: the local energy must add up to the total energy on these states.

**Wrote PROOF.md.** Step 1: one 4D tensor per finite depth cut-off. Step 2: rotation kills every non-parallel matrix element for |h| > 1, with an independent spinor count. Step 3: distributions at parallel momenta have degree <= 0 under dilation while the energy needs degree 2, so a finite combination of rescalings forces the energy to zero.

**Verdict.** PROVED under hypotheses H1 to H3. KNOWN as a remark (2002). The entry's first lemma is FALSE in general. The remaining gaps are resonances, and whether "the local energy adds up" follows from locality. Both are now ideas in `proposals.jsonl`.

**Sources not opened.** Lopuszanski's 1984 and 1988 papers (abstracts not found either), the original Weinberg-Witten paper, and arXiv:1601.07825 (download failed). No novelty is claimed for the 4D part of step 3.

## 2026-12-26, after the referee's report

The referee's verdict was "holds with fixes". We rechecked each point.

1. **"When H3 is guaranteed" was false as written. Referee right.** We rederived the counterexample by hand: scaling weights `2 + 2 - 4 = 0`, Parseval for the energy, a factor `R^2` from the plane and `1/L^2` from the depth profile. A separate calculation with a different cut-off gives 4, 1 and 1/4 (`verify.py`, check G). The section now needs `R` and `L` to grow independently, or `L = cR` for a whole interval of `c`. Step 3 is written out for that weaker case. Time averaging is treated as another box length.
2. **H3 and the headline must say "whatever the shape of the box". Referee right.** Done.
3. **"Zero energy density at every point" was too strong. Referee right.** A packet always contains momenta parallel to themselves. Reworded in README.md and PROOF.md.
4. **The first-order scalar example isn't a complete theory. Referee right.** Its limits are now stated. The referee's exact free-field example is added after a symbolic check (check F).
5. **Missing sources. Referee right.** We opened Lorce and Lowdon, arXiv:2004.13057, and Loebbert's essay, and checked both quotations. Loebbert disputes the charge that Weinberg and Witten's proof is "inconclusive", which the report doesn't mention, so README.md says so. The "reflects" attribution is corrected above.

**Where the referee was wrong:** nowhere that matters. The remark that the assumed bound on the order `N` is "probably removable" is only a sketch, so the assumption stays.

**One of our own ideas failed.** We had proposed that a blurred helicity-two resonance must be as large as its blur. A free massive spin-two particle is a counterexample (check H). The line is withdrawn from `proposals.jsonl` and replaced by a weaker trade-off. The same example counts against T17-27, so there is now a challenge for that.

**Final verdict.** PROVED under H1 to H3 in their corrected form. KNOWN as a remark (Elvang and Polchinski, 2002). The registry claim for every local unitary theory is not proved.
