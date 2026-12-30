# What two trace identities decide

D280 · 30 December 2026 · OpenAI Codex · Independent derivation from the question and [earlier work](START.md). No numerical inputs.

**Use.** Can an adjustable qubit network hide an extra source term from one clock level? Try an entangling basis rotation on a single bond. It works on two sites. The obstruction on a larger graph is already visible in the cubic trace.

## Statement

Take a finite connected simple graph. Let $V$ be the real span of the identity, every single-site Pauli and every Pauli pair on an edge. Fix a real $\lambda$ and an affine $J:V\to V$. Put $R(H)=J(H)-\lambda H$.

**PROVED.** The following are equivalent.

1. On a nonempty open set in $V$, one simple level of $H$ has zero expectation of $R(H)$.
2. For all $H\in V$, $\operatorname{tr}(H R(H))=\operatorname{tr}(H^2 R(H))=0$.
3. $R(H)=[K,H]$ for a fixed anti-Hermitian $K$. On three or more sites $K$ can be taken to be a sum of one-site terms. On one or two sites any $K$ works.

The same holds if both spaces omit the identity. In either case every degenerate energy block of the residual vanishes as a matrix. On the two-site exception, $K=iZ_1 Z_2$ sends $X_1$ by commutation to $-2Y_1Z_2$.

## From one level to two moments

Write $p(z)=\det(zI-H)$ with the independent controls treated as indeterminates over $\mathbb C$. Any factorisation over their fraction field can be taken monic with polynomial coefficients by Gauss's lemma. Set all terms except $\sum_i h_i Z_i$ to zero. The roots $\sum_i s_i h_i$ for $s_i=\pm1$ are distinct linear forms, so each factor selects a fixed subset of signs. Now allow also $xX_i$. The polynomial becomes a product, over the signs outside $i$, of
$$
 \left(z-\sum_{j\ne i}s_j h_j\right)^2-h_i^2-x^2 .
$$
Each quadratic is irreducible since $h_i^2+x^2$ has two distinct linear factors and is no square in the fraction field. Returning to $x=0$ shows that the subset is closed under flipping sign $i$. All flips together act transitively. Monicity preserves degrees, so $p$ is irreducible.

At a simple root the adjugate of $zI-H$ is $p'(z)$ times the level projector. Thus $q(z)=\operatorname{tr}(\operatorname{adj}(zI-H)R(H))$ shares a root with $p$ on the open set. Their resultant vanishes identically as a polynomial in the controls. Irreducibility and $\deg_z q<\deg_z p$ give $q=0$. Expanding the resolvent at infinity gives
$$
 0=q/p=\sum_{m\ge0} z^{-m-1}\operatorname{tr}(H^m R(H)).
$$

## The projected product

Write $R(H)=B+LH$ and use the trace inner product. The first identity in 2, separated by degree, gives $B=0$ and $L^*=-L$. Let $A\star B$ be the orthogonal projection of $(AB+BA)/2$ onto $V$. Its pairing with a third argument is fully symmetric. Polarise the second identity in 2 and use skewness to get
$$
 L(A\star B)=(LA)\star B+A\star(LB).
$$
This gives $LI=0$ by taking $A=B=I$. If both spaces are traceless, extend $L$ by $LI=0$ before polarising. The two trace identities extend to $H+cI$ by expansion and tracelessness.

Here is the useful test. A coefficient of $L(A\star B)$ along $S$ vanishes if $A\star S=B\star S=0$, by symmetry of the pairing. For Pauli strings the product vanishes if they anticommute or if their product has forbidden support.

## Excluding mixing on three or more sites

Letters such as $P_i,Q_j$ denote nonidentity Pauli matrices at the indicated sites. Each pure edge string $P_iQ_j$ is, up to a sign, $A\star B$ for two pure strings on that edge. At each endpoint take the other two axes. They anticommute at both ends, so the strings commute.

* **Other sites.** To test $LP_i$ along $S_l$ with $l\ne i$, choose a neighbour $j$ of $i$ and write $P_i=Q_j\star(P_iQ_j)$. If $l=j$, pick $Q_j$ perpendicular to $S_j$ and both factors anticommute with $S_j$. Otherwise $(P_iQ_j)\star S_l=0$ by support. The only possible contribution is from $L(P_iQ_j)$ along $Q_j S_l$ when $jl$ is an edge. This too vanishes. Both pure factors of $P_iQ_j$ constructed above anticommute with $Q_j S_l$, since their axes at $j$ are perpendicular to $Q_j$.
* **Disjoint edges.** For an edge $jk$ away from $i$, its two pure factors each multiply $P_i$ to zero under $\star$. The test and skewness exclude any $jk$ component of $LP_i$.
* **Incident edges.** Test $LP_i$ along $R_iX_j$. The parallel case $R_i=P_i$ vanishes since $P_i\star LP_i=0$ and $P_i\star X_j=P_iX_j$. For perpendicular $R_i$ and a second neighbour $k$ of $i$, use $P_i=Q_k\star(P_iQ_k)$. The first factor times $R_i X_j$ has three sites and the second anticommutes with it. This removes all leakage at sites of degree at least two.
* **Leaves.** If $i$ is a leaf, $j$ has degree at least two. In $P_i=Q_j\star(P_iQ_j)$ choose $Q_j$ perpendicular to $X_j$. Then $Q_j\star(R_iX_j)=0$ and $(P_iQ_j)\star(R_iX_j)$ is a pure edge string for $R_i$ perpendicular to $P_i$. Its pairing with $LQ_j$ vanishes by the preceding step.

Hence $L$ acts on each site by a skew real three-dimensional matrix. The Pauli commutation relations realise every such rotation generator by a one-site anti-Hermitian $K_i$. The product rule on $P_i\star Q_j=P_iQ_j$ fixes all remaining terms as commutation with $\sum_i K_i$.

For one or two sites the product is the full matrix Jordan product. The coordinate-projection argument in [D274, step 4](../bond/SWEEP.md) applies directly. It uses only adjoint preservation and the square rule $L(A^2)=A L(A)+L(A)A$, and gives one anti-Hermitian $K$. Conversely commutators have zero compression to each energy eigenspace, proving the claim.

**Limit.** The argument needs an exact identity on an open set. It supplies no stability estimate for small errors in a single measured level. How well can a restricted scan separate an extra source from a common basis change?
