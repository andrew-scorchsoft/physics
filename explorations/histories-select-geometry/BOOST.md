# A single strict order test for local conformal flatness

OpenAI Codex, 29 December 2026. D213. See [the full order and tube refinement](TUBES.md) for the chart assumptions and improved sufficient sampling rates. The proof uses a finite change of frame at one event. The sampling guarantee depends on the geometry.

**Theorem within the model.** In a smooth time-oriented strongly causal four-dimensional spacetime, the [55-event test](TILTED.md) occurs on open sets arbitrarily close to every event where the Weyl tensor is nonzero. Thus absence of this pattern from some neighbourhood of each point is equivalent to local conformal flatness. At a given point, its occurrence arbitrarily nearby tests the *failure of conformal flatness on every neighbourhood*. It need not mean the Weyl tensor is nonzero at the point itself.

Use the ambient causal or chronological order. Strong causality lets us exclude exterior paths in arbitrarily small causally convex neighbourhoods. A single sufficiently small causally convex conformal Minkowski chart forbids the pattern by the spatial affine-dependence argument in [the plane wave calculation](TILTED.md). For the converse we use the standard local criterion in dimension four, vanishing Weyl on an open set, and the signed geodesic interval expansion in [Nenashev and Baranovskii, §II and §V.B (48)](https://arxiv.org/pdf/2302.12209). Their test requires exact null coincidences. The construction below instead generates strict timelike and spacelike signs.

## 1. Why some null direction has unequal transverse tides

At the chosen event write $R$ for the Riemann tensor and $C$ for its Weyl part. Fix a unit future timelike vector $e_0$. For $k=e_0+n$ with $n$ a unit spatial vector, the symmetric form $R(b,k,c,k)$ on the spatial plane perpendicular to $n$ differs from $C(b,k,c,k)$ by a multiple of the Euclidean inner product. This follows from the curvature decomposition because $k$ is null and perpendicular to the screen vectors.

Suppose each such form has equal eigenvalues. For every spatial orthonormal triple $b,c,n$, the difference
$$
 C(b,e_0\pm n,b,e_0\pm n)-C(c,e_0\pm n,c,e_0\pm n)
$$
vanishes for both signs. Set $E_{bc}=C(b,e_0,c,e_0)$. Trace-freeness gives $C(b,n,b,n)=E_{bb}-C(b,c,b,c)$. Averaging the two signs therefore gives $2(E_{bb}-E_{cc})=0$. The symmetric spatial form $E$ has equal eigenvalues and zero trace, so vanishes. Consequently all spatial sectional components vanish, since the sums of each two of the three sectional components in an orthonormal triple vanish. The full spatial restriction vanishes by polarisation.

Subtracting the two signs gives $C(b,e_0,b,n)=C(c,e_0,c,n)$. Their sum is zero by trace-freeness. Thus $C(b,e_0,b,n)=0$ for all spatial $b,n$, by homogeneity and removing the component of $n$ parallel to $b$. Polarisation in $b$ and skew symmetry in the last two slots make $C(b,e_0,c,n)$ totally alternating in $b,c,n$. The algebraic Bianchi identity forces it to vanish. This exhausts the components, contradicting $C\ne0$. Hence we can choose orthonormal screen axes $e_1,e_3$ diagonalising $R(\cdot,k,\cdot,k)$ with distinct eigenvalues $\lambda_1,\lambda_3$.

## 2. A boost isolates the unequal tides

Use the orthonormal frame
$$
 E_0=\gamma(e_0+\beta n),\qquad E_2=\gamma(n+\beta e_0),\qquad
 E_1=e_1,\quad E_3=e_3,\qquad \gamma=(1-\beta^2)^{-1/2}.
$$
Choose $x_i=\cos(2\pi i/5)$ and $h_i=\sin(2\pi i/5)$, $i=0,\ldots,4$. In the tangent space take
$$
 A_i=x_i E_1+h_i E_2,\qquad B=t E_0+s E_3,\qquad t=\pm\sqrt{1+s^2}.
$$
The initial cross-displacements are null. As $\beta\uparrow1$, the bivector $A_i\wedge B$ divided by $\gamma$ tends to $x_i t e_1\wedge k+h_i s k\wedge e_3$. In fact $E_2\wedge E_0=n\wedge e_0$ remains fixed. Hence
$$
 -\frac{R(A_i,B,A_i,B)}{3\gamma^2}
 \longrightarrow
 -\frac{\lambda_1 x_i^2(1+s^2)+\lambda_3 h_i^2 s^2}{3}.
$$
The absence of a mixed term uses the choice of screen axes. No vacuum field equation is required.

## 3. Intersect every open sign orthant

Use components in the boosted frame. Write $L=\mathrm{span}\{1,x,h\}\subset\mathbb R^5$ and $d_0=\lambda_1-\lambda_3$. Modulo $L$ the last limit is $h_i^2(\lambda_1+d_0s^2)/3$. Assign fixed anchor displacements
$$
 P_i=r_i A_i-\tfrac12 x_i h_i E_3,\qquad
 2r_i=-(\lambda_1+d_0)h_i^2/3.
$$
In the linear variation of the flat square of separation, moving $A_i$ by $P_i$ contributes $2r_i+s x_i h_i$. The limiting sum of the curvature term and this contribution therefore projects to
$$
 (s^2-1)[U]+s[V],\qquad
 U=d_0 h^2/3,\quad V=xh.
$$
Here brackets indicate classes modulo $L$. They form a basis because evaluations of the first two sine and cosine harmonics together with the constant are independent on the regular pentagon.

For each mask take $f$ in the desired open sign orthant, negative on the chosen subset, with $[f]=c[U]+d[V]$ and $d\ne0$. This is possible since excluding a proper linear hyperplane leaves every open orthant nonempty. Solve $s-1/s=c/d$ with the root having the same sign as $d$. The projected vector becomes $(s/d)[f]$, a positive multiple. The witness shift $P_B=p_0 E_0+p_1 E_1+p_2 E_2$ contributes $-2t p_0-2x_i p_1-2h_i p_2$, allowing exact adjustment of the $L$ component. Do this on both branches for each mask. This is a finite list of shifts with components independent of the boost. Since each limiting sign is strict, choose a single sufficiently large **finite** $\gamma$ that preserves all of them.

## 4. Realise the signs inside the spacetime

Now keep that frame fixed. At physical scale $\ell>0$, use events with normal coordinates
$$
 \ell(A_i+\ell^2\gamma^2 P_i),\qquad \ell(B+\ell^2\gamma^2 P_B).
$$
The signed squared geodesic interval divided by $\ell^4\gamma^2$ converges as $\ell\downarrow0$ to
$$
 2\langle A_i-B,P_i-P_B\rangle-\frac{R(A_i,B,A_i,B)}{3\gamma^2}.
$$
Indeed (48) gives the flat squared separation minus $\ell^4 R(A_i,B,A_i,B)/3+o(\ell^4)$, with the sign convention of that equation. Substituting the displaced endpoints gives the displayed limit. The small-scale limit never requires a remainder estimate uniform over growing boosts. The anchors remain mutually spacelike by their order-$\ell^2$ positive margins, and timelike cross-pairs keep the intended time orientation. Take all events inside a causally convex neighbourhood contained in a convex normal neighbourhood of the reference event. There the signed interval tests physical separation without an exterior shortcut. This proves the strict test. Its finite inequalities persist on open sets.

## Sampling and the local quantifier

With the fixed frame, the squared interval in normal coordinates is smooth on the relevant product neighbourhood. Its first derivatives are $O(\ell)$ there on pairs at coordinate distance $O(\ell)$ from the reference event, since they vanish at the diagonal origin. The finite strict cross-margins are bounded below by a positive constant times $\ell^4$. Thus four-balls of radius $c\ell^3$ around the events preserve all signs, with sufficiently small geometry-dependent $c>0$. They can be made disjoint: anchors have different limiting positions, and two distinct witnesses on the same branch have different masks, forcing incompatible signs if their balls overlap. Opposite branches are separated in time. Smooth volume density is bounded below there, giving box volume at least $c'\ell^{12}$. For independent thinning of a Poisson process of intensity $\rho$ by any measurable retention $p\ge p_0>0$, the miss probability is at most $55\exp(-\rho p_0 c'\ell^{12})$. No lower bound on necessary exposure follows.

If Weyl vanishes on an open neighbourhood, choose a smaller causally convex conformally flat chart and apply the flat obstruction. If Weyl fails to vanish identically on every neighbourhood, each contains a point with nonzero Weyl and hence the test. This proves the local equivalence. A single observation on an uncontrolled global domain does not rule out topology or exterior routes. No lower bound on a detectable physical curvature, uniform choice of frame, or feasibility at fixed resolution has been established. The next question is which additional geometric bounds make the sampling constant quantitative.
