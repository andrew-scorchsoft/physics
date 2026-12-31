# Independent review: relative-long soft local selection

**Verdict:** Conditional algebraic theorem passes. It can be made shorter by using the specified bounded homotopy seed, rather than proving the top-adjoint/supertrace projector for an arbitrary seed. A physical application still requires a separately homogeneous, translation-covariant local amplitude after subtraction, a crossed pair correctly identified with a complete graded trace, and a uniform gap/weight estimate if summed or taken to a boundary limit. None of those follows from the algebra alone.

## 1. Algebraic review

At forward matching, let the internal physical state and its crossed partner be represented as \({\rm End}(V)\) with the usual parity of states. Internal preserved supersymmetries then act by graded adjoint
\(\mathrm{ad}_{q_i}X=q_iX-(-1)^{|X|}Xq_i\), whose complete graded supertrace vanishes.

Suppose the 16 massive-leg preserved generators \(q_i\) have invertible anticommutator \(C_{ij}\) on a stable long multiplet, and that the full amplitude A is annihilated by all total preserved \(Q_i\) (the two crossed central charges and momenta, together with open momenta, sum to zero). Then
\(H_j=\sum_k(C^{-1})_{jk}L_{q_k}\), with \(L\) left multiplication on that one massive state, has
\(\{Q_i,H_j\}=\delta_{ij}\). The open and internal odd operators anticommute on the graded product. No mutual anticommutativity of the H's is needed. Inductively commute \(Q_{16}\) through the adjacent \(H_{16}\); its crossed term kills A after passing the other H's. The same argument repeats. Hence for the particular seed
\(B=H_{16}\cdots H_1A\),
$$
A=Q_1\cdots Q_{16}B .
$$
After complete forward graded trace over the internal long multiplet, every term with even one internal adjoint dies: move that internal odd operator left through the open odd operators (sign but no extra anticommutator) and use graded cyclicity. Therefore
$$
{\rm Str}_V(A)=Q_{1,\mathrm{open}}\cdots Q_{16,\mathrm{open}}{\rm Str}_V(B).
$$
At fixed generic soft direction with \(\lambda_i,\tilde\lambda_i\sim \sqrt{\epsilon}\) for all open particles and \(\eta_i\) scale zero, the 16 open supercharges supply \(\epsilon^8\). This statement requires a regular seed, not just a regular final trace. Fixed nonzero minimal eigenvalue of \(C\), with a smooth massive representation basis, suffices for boundedness of the chosen H's.

## 2. Shorter zero-order proof

For the standard open N=4 on-shell superfield convention \((\lambda_i,\tilde\lambda_i,\eta_i)\mapsto(t_i\lambda_i,t_i^{-1}\tilde\lambda_i,t_i^{-1}\eta_i)\), the superamplitude has weight \(t_i^{-2}\) on each open leg. A truly local, polynomial constant term in the soft spinors can therefore only involve degree two in \(\eta_i\) on each open leg: it is an all-scalar component. Massive spin spectators cannot carry the independent open little-group weights, and the H chosen above does not act on the open variables or change these weights.

For a **homogeneous translation-covariant local vertex**, set all brane scalar fluctuations to constant displacements Y, at exactly zero net transfer of transverse bulk momentum. Translation of the brane multiplies the momentum-space hard bulk-pair source by the collective phase \(e^{i(k_{1\perp}+k_{2\perp})\cdot Y}\), independent of polarisation. This becomes one at forward transfer zero. Every derivative of this phase with respect to Y, including the four-scalar coefficient, vanishes. Pullback terms with derivatives of Y vanish for constant Y. This is equally true for a compact translation/Wilson-line dual direction if external states carry well-defined charges. Thus \(A_0=0\) in the stated local all-soft limit.

Crucially the **particular** seed \(B=H_{16}\cdots H_1A\) then also has \(B_0=0\), since bounded H acts on massive labels only. It is unnecessary to derive the top adjoint projection from an arbitrary seed: regular B with zero constant term directly shows the graded trace has no \(\epsilon^8\) term. The general top-adjoint projector argument is consistent and offers a further check; see WARD.md for its independent derivation. The shorter argument does not assume arbitrary supersymmetric local D-term seeds vanish; it uses the actual chosen homotopy seed and the homogeneous shift Ward input on A.

## 3. Exact checks and possible failure modes

The separate script check_homotopy.py verifies the anticommutator identities on finite Clifford matrix units using graded tensor products (one and two complex internal modes), constructs invariant amplitudes, reproduces the homotopy from A, and verifies complete forward trace suppression. It also exhibits two failures outside the hypotheses:

- A seed internal vacuum projector gives a nonzero constant invariant component (violating the homogeneous all-soft scalar condition) whose *complete* graded trace vanishes at zero soft scale. A weight supported only on the internal vacuum instead gives a nonzero soft-zero trace: arbitrary state-selected cuts or normalisation factors cannot use the theorem. A weight commuting with every internal q is admissible; on irreducible Clifford \(\otimes\) spin spectator decomposition it acts only on the spectator factor, so complete Clifford trace still vanishes with the same proof. No proof of this commutation for actual marked string weights is supplied.
- An internal Clifford scale g makes the anticommutator scale \(g^2\) and homotopy scale \(1/g\). The explicit two-complex-mode example in the script has every untraced component soft at fixed g, yet complete trace \(T^5/g\) for soft spinor scale T. Along the joint path \(g=T\) it becomes \(T^4\), exactly losing the extra soft suppression. The 16-generator conclusion is therefore not automatically uniform across relative-BPS gap closure or tower limits.

The critical physical caveat is not a sign in the Clifford identity. It is whether the object being tested is a separately **homogeneous local response**. Scalar-shift Ward identities of complete brane amplitudes can include lower-point transport and nonlocal factorisation contributions. Subtracting individual poles or gauge-dependent finite diagrams does not by itself define a piece satisfying that Ward identity. A covariant difference of local actions with matching lower-point source data would be much safer. Similarly ordinary regularity of a traced on-shell expression alone is weaker than polynomial open-spinor regularity of the untraced contact; rational little-group ratios singular in directions approaching all-soft can evade the zero-order reasoning.

Crossing must identify conjugate physical representations with the standard graded dual; a trace over only selected NSNS/RR/oscillator states, a trace with state-dependent noncommuting insertion, a nonforward trace or an unnormalised chiral sewing measure is not automatically the same object. For transverse translation, the collective phase argument assumes momentum eigenstates of the bulk pair (or a spectator decomposition transforming covariantly); a local background with fixed external position instead of covariant sources may not meet it.

**Scope.** The theorem survives as a selection rule for fixed-gap, complete relative-long, homogeneous local p8 amplitudes. D364 PAIR-DISK gives an actual regular two-photon NSNS representative, but it is not the complete graded long trace in this theorem and does not contradict it. The corresponding physical subtracted four-photon sum, including relative-short/degenerate modes and the nonuniform shrinking-area limit, remains unestablished.
