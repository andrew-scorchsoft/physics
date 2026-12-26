# Log for T02-05: does half the supersymmetry still force the open string?

All entries dated 2026-12-26.

**1. Papers opened.** arXiv 2601.11705v3 (Elvang, Herderschee, Morales), 2610.02124v1 (Huang, Wan, Wang, Zhou), 2609.29919v2 (Sung), 2607.14230v2 (gravity version; abstract and contents only). Points that change the question:

- The sixteen-supercharge relations need an extra condition, "scalar parity": the six-scalar amplitude Z1 has no Levi-Civita term. Without it the authors find *no* relations (their Table 3 and footnote 3). So the eight-supercharge question must be asked with the same condition, or it is empty.
- 2601.11705 section 3.4.3 already says N=4 is "significantly more restrictive than N = 1 or N = 2", giving an N=1 four-point example only. 2610.02124 section 5 lists less supersymmetry as open.

**2. Kill test, written before any code.** Keep the N=4 particle content and the same condition on Z1, but only eight supercharges. FAILING OUTCOME for the idea: every such theory still obeys g^2 a20 = (2/5) a00^2 and g^2 a21 = (1/10) a00^2. Planted check: the same code must find exactly these relations when all sixteen supercharges are switched on.

**3. Idea for a direct answer.** N=2 vector multiplets have an off-shell superspace. An action with Tr of any function of W, Wbar and covariant derivatives, integrated over all of N=2 superspace, is invariant exactly. So four-gluon coefficients should be free. Need to check what it does to Z1.

**4. Topology.** In Z1 = A[z1 z2 z3 zbar3 zbar1 zbar2] the vector-multiplet scalars sit at 1 and 5, matter at 2, 3, 4, 6. A new vertex needs at least four vector-multiplet legs, and in a planar tree these cut the six labels into at least four arcs, each with an even number of matter legs. At most three fit. So the new couplings do not touch Z1 at all.

**5. Objection to my own answer.** Condition on one amplitude may be too easy with half the supersymmetry (in N=4 it implies the same for all six-scalar amplitudes). So also test the strongest version: *every* six-scalar amplitude free of Levi-Civita terms.
