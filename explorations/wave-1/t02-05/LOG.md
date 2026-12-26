# Log for T02-05: does half the supersymmetry still force the open string?

All entries dated 2026-12-26.

**1. Papers opened.** arXiv 2601.11705v3 (Elvang, Herderschee, Morales), 2610.02124v1 (Huang, Wan, Wang, Zhou), 2609.29919v2 (Sung), 2607.14230v2 (gravity version; abstract and contents only). Points that change the question:

- The sixteen-supercharge relations need an extra condition, "scalar parity": the six-scalar amplitude Z1 has no Levi-Civita term. Without it the authors find *no* relations (their Table 3 and footnote 3). So the eight-supercharge question must be asked with the same condition, or it is empty.
- 2601.11705 section 3.4.3 already says N=4 is "significantly more restrictive than N = 1 or N = 2", giving an N=1 four-point example only. 2610.02124 section 5 lists less supersymmetry as open.

**2. Kill test, written before any code.** Keep the N=4 particle content and the same condition on Z1, but only eight supercharges. FAILING OUTCOME for the idea: every such theory still obeys g^2 a20 = (2/5) a00^2 and g^2 a21 = (1/10) a00^2. Planted check: the same code must find exactly these relations when all sixteen supercharges are switched on.

**3. Idea for a direct answer.** N=2 vector multiplets have an off-shell superspace. An action with Tr of any function of W, Wbar and covariant derivatives, integrated over all of N=2 superspace, is invariant exactly. So four-gluon coefficients should be free. Need to check what it does to Z1.

**4. Topology.** In Z1 = A[z1 z2 z3 zbar3 zbar1 zbar2] the vector-multiplet scalars sit at 1 and 5, matter at 2, 3, 4, 6. A new vertex needs at least four vector-multiplet legs, and in a planar tree these cut the six labels into at least four arcs, each with an even number of matter legs. At most three fit. So the new couplings do not touch Z1 at all.

**5. Objection to my own answer.** Condition on one amplitude may be too easy with half the supersymmetry (in N=4 it implies the same for all six-scalar amplitudes). So also test the strongest version: *every* six-scalar amplitude free of Levi-Civita terms.

**6. Published result recovered.** `scripts/n4.py` rebuilds Z1 with exact arithmetic modulo a prime. With sixteen supercharges and no Levi-Civita terms it returns a20 = (2/5) a00^2, a21 = (1/10) a00^2 and a31 = 2 a30 - a10 a00 (g = 1), matching eq. (3.21) of 2601.11705. With Levi-Civita terms allowed it finds no relation through k = 3. So the solver does detect the relations when they are there. First run failed because I had two signs wrong when copying eqs. (3.11) and (3.12) out of the PDF text; the two-derivative Ward identity caught it.
With Levi-Civita terms I get five extra solutions at order s^3 where their Table 3 lists none. Five momenta in four dimensions obey sum p_i eps(jklm) = 0, so my list of basis terms has redundancies. Counted directly: exactly 5 at order s^3 and 45 at order s^4. The 59 solutions at s^4 are then 45 redundant + 3 four-point data + 11 others, which fits their 9 six-point terms plus 2 five-point ones. No real mismatch.

**7. Kill test result: the idea survives.** The eight-supercharge theory in PROOF.md, Theorem 1, has every four-gluon coefficient free and leaves Z1 untouched.

**8. Stronger version, matter included.** If every six-scalar amplitude must be free of Levi-Civita terms, the double gluon pole forces the two four-gluon functions to be equal and symmetric (Proposition 2). That is the N=4 form, but not the N=4 relations.

**9. Stronger version, vector multiplet only.** The a00^2 term can be written in closed form and is manifestly free of Levi-Civita terms (Proposition 3). So a00 nonzero with a20 = a21 = 0 is allowed at six points through order s^3, even with the strongest condition.

**10. Unfinished corner.** Strongest condition with matter included. `scripts/n2.py` starts from the N=4 solution with a20, a21, a00^2 independent and tries to cancel its Levi-Civita part with full-superspace six-point terms alone. That works in all orderings only when the two vector scalars sit opposite each other. Not a no-go: four-matter couplings, which also change the pole terms, were not included. A form-factor calculation (act with all eight supercharges on the form factor of a four-matter operator) would settle it.

**11. Consequence.** The infinite-spin amplitude meets the four-point assumptions of the 2026 uniqueness proofs and is only removed by the six-point relations. With eight supercharges it is not removed.

## Response to the referee (2026-12-26)

Each point was checked against the source papers and by calculation.

**12. Fix 1, other choices of supercharges: accepted, with two corrections.** The gap is real: for labels {1,4} a new vertex does fit in Z1. The referee's argument (the matter pair is an SU(2)_R triplet, so only the auxiliary field D can carry it, so only three momenta are independent) is right and is now in the proof. Two refinements:
- There are six pairs of labels, not three. {1,4} and {2,3} share the same gluon partners but are not the same case. For {2,3} the matter pair is a *flavour* triplet and the diagram vanishes, so Z1 is unchanged. `verify.py` now checks all six.
- "For any choice of which eight supercharges" goes too far. Supercharges that mix the labels aren't covered by either argument. Theorem 1 now says "any two of the four labels".

**13. Fix 2, symmetry of F_alt: accepted.** Cyclic relabelling alone maps A[- + - +] to the opposite-helicity amplitude. Reflection symmetry is needed. Now stated as an assumption, with the count of six when it is dropped.

**14. Fix 3, caveat in the headline: accepted.** 2601.11705 section 1.1 confirms that with sixteen supercharges parity of Z1 implies parity of every six-scalar amplitude. With eight, Theorem 1 and Proposition 2 together show it doesn't. The README now puts this next to the answer. The earlier phrase "under the same assumptions" has been replaced by "parity of Z1" in Corollary 2.

**15. Fix 4, average of two strings: accepted.** Section 2.4 of 2609.29919 was read again. Every condition there survives an average with positive weights. 68/125 recomputed. The ratio is above 2/5 for any two different tensions. Added as Corollary 2b, credited to the referee.

**16. Fix 5, "massless scattering alone": accepted.** Replaced by the exact list of ingredients.

**17. Fix 6, missing papers: accepted.** 1505.07093, 2612.39162 and 2610.10712 opened and quotations checked. 2610.12318 also added. A fresh web search and three arXiv queries found no earlier example.

**18. Small corrections of our own.** The infinite-spin amplitude is credited to 2601.11705 section 3.4.2, where it is ruled out with sixteen supercharges. Entry 7 above says Z1 is untouched. That is right for five of the six pairs of labels only. In `proposals.jsonl`, the line on averaged strings said they pass "every published four-point test". They fail string monodromy, which some papers impose, so it now names section 2.4 of 2609.29919.
