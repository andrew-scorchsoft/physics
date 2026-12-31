# D364 second-wave audit: projected hard split versus physical matching

**Decision:** the homotopy projector gives an admissible algebraic Ward-closed split under explicit regularity and translation conditions. It does not alone identify the physical common hard subtraction or exclude an analytic target term from the projected exchange complement. No new physical half-order value.

## Projector identity and its limited strength

At fixed nonzero gap define Π=Q1…Q16 H16…H1 as in WARD.md. It maps every seed A to a common Q-closed amplitude, and is identity on the common kernel. Hence it is idempotent. If a physical A is Q-closed and the raw regulated hard cell C analytic in the open Cartesian spinors, then H=ΠC is Q-closed, regular, and E=A−H=Π(A−C). For external four scalar components at all-zero open momenta and zero net transverse transfer, H also vanishes provided C does: all surviving Q and H there act on massive pair, not on open labels. The translation phase argument for C is sound for an actual regulated constant boundary displacement with cut/domain independent of the displacement, including possible RR/fermionic components, assuming the zero-momentum scalar insertions are exactly those derivatives and all necessary contact prescriptions are included. One must not identify puncture vertex insertion at zero with constant displacement in a regulator where boundary contact terms are omitted.

With these hypotheses H has vanishing fixed-gap p8 graded trace by WARD.md. This does give a consistent algebraic decomposition, not a proof that H equals the canonical hard part. Any poles originally in A stay in E because H is analytic. Provided a local choice of all external polarization charts, this holds also for residues; no additional poles are introduced by Π at fixed gap. Crossing may be enforced by averaging choices of long leg. However this gives no value for the finite analytic piece of E. A Ward projector is not a physical field redefinition of the full worldsheet measure; its difference (1−Π)C must be accounted for in E. For projected hard cells C1 and C2 both satisfying homogeneous shift and regularity, the p8 graded trace of their projected difference is zero. This shows the theorem's class is internally stable, but does not prove that the physical scheme lies in this class.

## Exact tube/collision-cap illustration

For a single collision coordinate u→0, exponent x proportional to a channel inverse propagator, consider the standard sewing integral
```
A(x)=R(x) ∫_0^1 u^(x−1)du=R(x)/x,
Eδ(x)=R(x)∫_0^δ u^(x−1)du=R(x)δ^x/x,
Cδ(x)=R(x)(1−δ^x)/x.
```
Initially Re x>0, then meromorphic continuation. At x=0, write R=R0+xR1+…:
```
Eδ=R0/x+R1+R0 log δ+O(x),
Cδ=−R0 log δ+O(x).
```
Every δ has the same residue R0; the finite terms do not follow from it. Even if R0=0, inverse-propagator numerators leave the common finite R1 in Eδ while Cδ has zero constant term. This is precisely the problem with dropping inverse-propagator terms after pole removal. For the flux-track disk Beta(A−1,B+1), the open collision at ω→1 has u=1−ω and x=B+1, with a regular (1−u)^(A−2) multiplier: the same constant-log ambiguity attaches to each open-channel pole and the analytic numerator-dependent remainder is not fixed by the residue. An everywhere analytic Π preserves principal residues but can move finite terms between Cδ and Eδ. The toy identity is not proof a particular physical D3 six-point p8 coefficient is nonzero; it isolates a real algebraic gap in the assertion that residue preservation is sufficient for matching. The actual finite-current cancellation in CUTS.md is a concrete brane example of inverse-propagator numerators surviving residue subtraction.

This distinction agrees with the general worldsheet Ward analysis: Witten [1501.02499](https://arxiv.org/pdf/1501.02499) §7 Eq.(7.2) writes the Ward boundary term as an integral on the integration-cycle boundary. Restricting to a hard cell adds artificial collision boundary faces; the resulting identity does not automatically close on the cell. His explicit discussion concerns heterotic closed surfaces, not this D3 disk; the Stokes point is relevant, not a theorem transferring his cancellation to branes. Projecting an analytic cell algebraically does not evaluate the new boundary term. The complete physical exchange prescription must be proved for open/closed sewing, or the projected exchange remainder must be computed.

## Which sewing is a supertrace?

A self-contraction of a two-massive-leg vertex through a single quantum loop can yield a supertrace **if** the crossed outgoing leg is precisely the graded dual and the same scalar weight applies to all members of the normalized long Clifford factor. In a conventional quadratic functional determinant expansion for canonical equal-mass bosons/fermions, this is the closed quantum-loop sign. It is not the optical-theorem intermediate-state sum: amplitudes on the two sides of a cut are contracted by the positive physical Hilbert inner product (and charge-one interference has its own signs). Nor is a tree-level closed-channel propagator between distinct boundary states a loop trace. Topological distinction matters; gluing two holes on one disk adds a handle, whereas connecting two boundary states in a cylinder is a tree propagator in that channel.

For a weighted contraction Str(W T), cyclicity kills a graded commutator only if W graded-commutes with the relevant supercharges. Exact one-Clifford-mode counterexample: q=a, T=a†, [q,T]_s=I; Str I=0, but W=P_empty gives Str(WI)=1. An even W commuting with the irreducible Clifford module is scalar on it, allowing spectator weights; no generic physical spin-dependent numerator may be assumed to have this property. In physical propagator residue normalization the on-shell completeness and equal-mass condition motivate the scalar identity. Off-shell plumbing includes BRST-exact states, gauge/ghost and Ramond picture insertions, so this is not an automatic proof of a supertrace for the *finite* matched string contact. Sen [1607.08244](https://arxiv.org/abs/1607.08244) proves physical-state completeness for cut diagrams of compactified type-II SFT, taking wavefunction renormalization into account; this is a statement about cuts, not an off-shell single-forward weighted hard term. Pius–Sen [1604.01783](https://arxiv.org/abs/1604.01783) also needs contour prescriptions for loop integrations. Neither abstract implies the proposed projected disk corresponds to the physically matched loop hard remainder.

**Remaining sharp check:** determine that the physical exact sewing uses full normalized crossed long state identity (or a commuting scalar weight) and show either (i) its exchange completion has no finite p8 traced term after the same projection/subtraction, or (ii) an explicit nonzero such term. The projector and translation argument alone have not established either. Fixed-gap homotopy also remains nonuniform as the gap closes.

Reproduce the tube/contact and weighted-trace algebra using check_soft_projection.py.
