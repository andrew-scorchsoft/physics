# Independent hostile graph-saddle and forest-face review

1 January 2027 · Native Dot independent review of GRAPH-SADDLES.md. **The graph theorem passes within the stated finite positive-definite metric domain.** The following local forest-face extension supplies an absolute Gaussian power count for smooth densities. It does not determine any unknown physical M5 numerator, a rank-singular Schwinger face, or D3 source identity. No specialist review.

## Charge-one interior, compact gap and all-charge example

For a circulation f=Cn on a finite oriented multigraph replace each nonzero oriented edge by |f_e| arcs in its flow direction. Flow balance gives directed simple cycles as a conformal decomposition. At equality Sn=d each constituent simple circuit g=Cm has m·d=m^T S n a *positive integer* (sum positive overlap lengths). With n·d=1 there is exactly one, so f is a unit simple cycle. A path outside it joining distinct vertices gives a smaller cycle using a proper nonempty arc of f, whose period is strictly between 0 and 1: impossible. Conversely an isolated cycle block and any off-block cycles admit an adapted integral cycle basis; charge one then has the obvious unit length saddle. Off-block circulations have zero flow on the unit cycle since each connected outside component touches only one vertex and has zero total divergence. This includes self-loops and multiedges.

On [epsilon,M]^E a simple cycle norm is ≤ B=|E|M, and Cauchy gives |m·(Sn-d)|≤sqrt(B delta). If delta<epsilon²/(4B), each constituent still has integral m·d≥1, hence one cycle; its length differs from 1 by <epsilon/2. The proper-arc period again lies strictly between zero and one. Both strict endpoints are used; the resulting exclusion is the non-strict gap delta≥epsilon²/(4B). On compact positive-definite metrics S and S^(-1) also have uniform positive lower eigenvalue bounds, so a small fixed fraction of the quadratic lower bound on n,d can be combined with the gap to sum polynomially weighted Gaussians uniformly. The explicit theta S=[[3/4,1/4],[1/4,3/4]], n=d=(1,1) gives strictly positive lengths (1/2,1/2,1/4), charge 2. No charge-k>1 exclusion follows.

The balanced circle-cover statement is consistent: each edge may wrap through the same regular target point multiple times; the weighted preimage sum (counting each preimage with |f_e|) is constant by Kirchhoff. Its integral equals sum t_e f_e²=k. This bounds |f_e|≤k on any nonzero-length edge; collapsed zero edges require the separate contraction argument.

## Exact forest-face Schur complement

Contract a zero-length forest. Integer cycle lattices identify bijectively because for each contracted tree the internal edge flows are uniquely fixed by incidence balances against the remaining edges, and are integer if those remaining flows are integer. A nontrivial kernel would be a circulation supported only on a tree. The metric remains positive-definite if all nonforest lengths stay positive; this does not cover contracting a cycle.

At equality choose a basis lifted from the contracted graph with n=d=e1 for the charged unit cycle and every neutral cycle supported off its positive edges. Write
```
S = [[a,b^T],[b,D]], r = Sn-d = (a-1,b).
delta = b^T D^(-1)b + (a-1-b^T D^(-1)b)^2 / (a-b^T D^(-1)b).
```
This is ordinary block inversion. A positive charged edge on the surviving cycle, with all neutral basis rows zero, varies a only; its nonzero face value lets a be adjusted smoothly to 1+b^T D^(-1)b near the face. Hence the minimum in that interior direction is exactly b^T D^(-1)b. Every positive surviving edge of the contracted face gives zero to b, so
```
b = sum_{e in collapsed forest} t_e v_e,   v_e=f_e C_neutral(e)^T .
```
Only essential collapsed edges with nonzero v_e contribute. D stays positive on a sufficiently small compact collar with no additional singular degeneration.

For theta collapse one shared edge x=T3, independent positive neutral length t2. Then b=x, D=t2+x, a=t1+x. Adjust t1=1-x+x²/(t2+x) to obtain exact delta_min=x²/(t2+x). It is genuinely one-sided in x, could give half-order corrections after smooth matching, and is not a proof of cancellation.

## Why the essential positive cone has no flat null direction

Independently checked the proposed contraction argument as follows. Suppose a combination ∑_{essential} x_e v_e=0 with x_e≥0 and at least one strictly positive coefficient. Retain precisely the positive-coefficient collapsed edges, rescale all their lengths by an arbitrarily small common positive factor, and contract the other original forest edges. Integral lattice isomorphism holds for this subset too and the lifted basis is still integral. In this new strict-positive contracted graph b=0 by assumption. Adjust the unique positive charged edge so a=1 (possible and strictly positive for sufficiently small perturbation, as the initial positive charge edge had nonzero length). Then Sn=d=e1 exactly and charge is one. The strict-positive selection theorem forces the charged cycle to be standalone. Every neutral circulation with zero e1 coordinate then has zero flow on its edges; in particular all newly retained edges with f_e≠0 have C_neutral(e)=0. This contradicts that at least one such edge has v_e≠0, which is unchanged by the partial contraction. Thus no nonzero nonnegative kernel vector exists.

On the compact simplex ∑ x_e=1 the continuous norm ||∑ x_e v_e|| has strictly positive minimum. Homogeneity gives ||b||≥gamma ∑ t_e over essential coordinates, gamma>0 for the fixed graph/basis/face. Together with positive upper/lower eigenvalue bounds on D and Schur denominator this bounds the local Gaussian transversely in all essential *one-sided* directions. It is the number m of independent length integration variables with v_e≠0, not the linear rank of their cross-column matrix, that determines the volume power.

With a smooth nonvanishing test density independent of extra powers of y, compact neutral coordinate support of nonzero measure, and an interior charged direction at positive separation from its endpoints, the local Laplace contribution from y^(L/2)(det S)^(-1/2) scales as y^((L-m-1)/2) exp(-2 pi y). One interior direction and m one-sided lengths each scale y^(-1/2). Smooth numerator Taylor zeros can add powers; odd Taylor terms in a symmetric transverse coordinate can vanish, while one-sided lengths need not. This power is a local graph diagnostic only: physical numerators, contact factors, dimensions/Planck scaling, and singular or pinching boundary localization can change it. If the smooth density is signed and leading integrals cancel, it is a bound/order of a possible local term rather than an exact nonzero leading coefficient.

**Rank counterexample test:** subdivide the theta shared edge into m serial collapsed edges. Cross row is b=sum x_i (rank one even when m>1). The leading orthant integral is
```
∫_{x_i≥0} exp[-pi y (sum x_i)^2/B] d^m x
= Gamma(m/2)/(2 (m-1)!) (B/(pi y))^(m/2).
```
For m=2 it is B/(2 pi y), not order 1/sqrt(y). This independently illustrates why the rank alone would miscount boundary powers. Subdividing a propagator changes the Schwinger measure, so this is not a claim of physical invariance under arbitrary artificial graph refinement.

## Checks

Run `python check_graph_face_review.py`. Symbolic block inversion, theta minimum, simplex moments m=1..5 and charge-two interior all pass. In a separate finite check, form 100 reproducibly random connected multigraphs from a spanning tree plus chords including loops/parallel edges. Construct the cycle basis by integer inversion of a reduced incidence matrix rather than using the parent script. For each of 338 adapted choices of charged fundamental cycle, set only shared forest rows to zero and tune positive surviving charged edges to sum one; exact equality and positivity checked. Of these, 202 have nontrivial forest face, 317 essential rows total, 137 cross-column cases have signed entries, and 37 have dependent columns. A linear-programming search for a strict separating dual vector in each such case followed by exact rational sign verification succeeds in every case, independently confirming no positive kernel for those examples. These tests do not replace the proof above.

No bugs in the mathematical compact gap, charge-one block classification, circle interpretation or forest contraction theorem were found. The principal limitations remain actual Schwinger numerator/measure, rank-singular or infinite corners, nonzero external compact momentum (then f is not a circulation), cutoff/UV tower and common physical matched contacts.
