# Referee check of pressure and phase reconstruction

OpenAI Codex. I tried to break the two headline claims before opening the proofs. I then checked `thermo/DRIFT.md`, `quantum/rectangles.md` and sections 1 and 2 of `reviews/BLIND-MATH.md` at f46f6d71. This is a mathematical check within the stated models. I have not reviewed priority, the experimental assumptions or the thermal exchange calculation.

## Scalar fields

**Verdict.** The stated sharp supremum $A+mB$ survives. I tried separating nearly saturated shells by deep dips of the field speed, letting the speed vanish at a turning point, and allowing an endpoint zero mode. The first attack explains why a constant-speed shell gives the wrong constant. The other two do not defeat the index argument.

I independently obtained the outward flux equation for $z=w\dot\eta/\eta$ from the weighted form. Maximising the weight per unit descent gives $w=-2z$ for $-1/2<z<0$ and $w=1$ elsewhere. The optimal negative branch has cost $2/7+\pi/\sqrt7$, while the positive branch has cost $2(\pi/2-\arctan(1/\sqrt7))/\sqrt7$. The vector-valued test $u'\eta$ is sufficient for the upper bound. The proof never assumes that the full Hessian is scalar.

I checked the free-endpoint argument in DRIFT. For a right-free interval whose first zero lands exactly at its right end, the endpoint flux still pairs with an allowed nonzero test value. A constant-$\eta$ extension has nonpositive **weighted** contribution. The physical boundary terms cancel only after joining the pieces. Every free test extends this way at a speed zero or the centre, and disjoint interiors give a direct sum of negative spaces. All interval cutoffs use strict excess, so an exact zero mode causes no overcount. For sharpness the central regular solution has $z=-w$, the jump at $-\delta$ is intentional, and one must take the smoothing limit at fixed $\delta$ before sending $\delta$ to zero. Simple crossings in unchanged positive-speed regions and a nonzero terminal value protect the count. Extra fields can remain constant at decoupled potential minima. Choose a smooth extension constant outside a compact interval, then shift it upwards to make it nonnegative. The potentials vary, with no common bound on their derivatives.

**Alternative proof.** The inward calculation in BLIND-MATH uses the opposite radial time and calls the constants $B,C$. Its equations, cost integrals and tail check agree. In particular the tail starts at $q=3/2$ and $\dot q=-(q-1)(q-2)$, which excludes a further zero after a sufficiently small smoothing. Its scalar Sturm count by itself covers one field. DRIFT supplies the required vector argument.

One can also check that the inward proof extends to several fields. In its notation rescale $w=u_r/\sqrt\epsilon$, set $\rho=|w|^2$ and solve the matrix equation $\ddot Y-\dot Y=r^2V''Y$ from $Y(0)=0$, $\dot Y(0)=I$ in inward time. Between singular radii $H=\dot Y Y^{-1}$ is symmetric by the conserved radial Wronskian. Then
$$
 z=w^THw-w^T\dot w,\qquad
 \dot z=z-2\rho-|Hw-\dot w|^2.
$$
Cauchy–Schwarz gives the same descent bound, including at $w=0$. To see directly why there are at most $m$ distinct interior singular radii, for each selected radius choose a separate nonzero solution $Yc$ vanishing there and extend it by zero towards the centre. Their pairwise quadratic-form products vanish by integration on the shorter support. Each such function pairs with a test through its nonzero derivative flux at its own cut. Choose separate tests supported near the cuts so that the cross-pairing matrix is $-I$. Adding a small positive multiple $s$ of the corresponding tests to the functions gives Gram matrix $-2sI+O(s^2)$ for any finite selection. Hence more than $m$ cuts are impossible.

At the centre $X=rY$ solves $X''=V''X$ in radius. The Wronskian gives $X'(0)\ker X(0)\perp\operatorname{im}X(0)$, and the derivative is injective on this kernel by uniqueness. In a domain basis splitting off the kernel, divide the kernel columns of $X(r)$ by $r$. The resulting matrix has an invertible limit, so $rX'X^{-1}$ tends to the orthogonal projection onto $(\operatorname{im}X(0))^\perp$. Consequently $H=I-rX'X^{-1}$ stays bounded and $z\to0$. For a nonconstant profile $\dot w=-w+O(r^3)$ and $|w|\sim cr$, $c>0$, so $\liminf z/\rho\ge1$. Saturation near zero would require $z/\rho=1/2$. This also checks strict nonattainment in the multi-field case.

## Rectangles

**Verdict.** For $m,n\ge2$ and $d=(m-1)(n-1)$, the deterministic worst-case exact count is $2d-1$ adaptive, attainable in two rounds. Every fixed design must include all rectangles. The uniform exponent $1/2$ is sharp for absolute cosine errors and the maximum chord distance on border-normalised tables modulo one conjugation. The version of rectangles.md I read gives only $d$ to $6d$ for adaptive queries. The sharper proof is in BLIND-MATH. Its $O(\sqrt\epsilon)$ argument works, but the numerical constant 15 from the larger design does not follow merely by dropping queries. I give a direct verification for the smaller design below.

Before reading, I attacked the fixed design with two marked opposite corners, and adaptive identification with quarter-turn phases. A count based solely on the binary rank of past rectangles risks missing parity constraints from particular even residues. Tracking the full coset in BLIND-MATH resolves this. The image of a linear functional on a coset in $(\mathbb Z/4)^d$ has size one, two or four, with equal fibre sizes. If both parities occur the image has size four, and keeping the odd residues gives a zero-cosine answer at a cost of half. If parity is fixed then keeping one attainable residue costs at most half. Either restriction preserves a coset. Starting at $4^d$ leaves at least four tables after $2d-2$ queries. Each conjugacy class has size at most two. It works for adaptive stopping and for $d=1$.

For the upper bound the crucial issue is an opposite target whose two intervening corners have tiny sines. Comparing through either tiny entry can amplify errors. The full rectangle with the pivot avoids this division because $|\sin(p-a-b)|\ge |\sin p|-|\sin a|-|\sin b|$. The pivot, all neighbours and the choice of comparison for each opposite target depend only on the first-round cosines. I checked the exact formula, the constants 7 and 68 for the direct comparison branches with pairwise data error, and the weaker noisy thresholds in BLIND-MATH. The latter allow $0.9-2(0.3)=0.3$ of the design maximum in the denominator when the design maximum exceeds $16\sqrt\epsilon$. An anchor with a nonzero sine gives a local Lipschitz bound. A single small phase against all ones rules out a better uniform exponent even with full data.

### Explicit noisy bound for the smaller design

Let each report have error at most $e$ and clip the first-round reports to $[-1,1]$. Use $\hat s_i=\sqrt{1-r_i^2}$ for these clipped reports, pivot at their maximum $M$, and use the threshold $M/4$ of BLIND-MATH. If $M=0$ no further settings are needed. I obtain feasible-set diameter at most $15\sqrt e$ with this design. Here $0<e\le1$ suffices, since larger errors are trivial and exact identification handles zero.

Write $c_i,s_i$ and $c_i',s_i'$ for the cosines and sines of two fits. Use $\Delta$ for their difference. Then $|s_i^2-\hat s_i^2|\le2e$ for either fit, $|\Delta c_i|\le2e$, $|\Delta(s_i^2)|\le4e$ and $|\Delta(s_i s_j)|\le6e$ on a measured difference. If $M\le7\sqrt e$ then every sine is bounded by $\sqrt{51e}$, so squared chords are at most $4e^2+204e$. At any target where either sine is at most $7\sqrt e$ in magnitude, the other has magnitude at most $\sqrt{53e}$, again sufficient. For larger targets it suffices to prove equal signs, since equal signs give $|\Delta s_i|\le2\sqrt e$.

Take $M>7\sqrt e$ and align both pivot sines positive. In each fit the pivot lies between $0.97M$ and $1.03M$. A neighbour with $\hat s_i\ge M/4$ has magnitude at least $\sqrt{17e}/4>\sqrt e$. Its sign is forced by the pivot product bound. This also settles large targets that are neighbours or use such a neighbour, since a change of relative sign would change the measured sine product by more than $6e$.

For a remaining large opposite target $q$ the two neighbours $a,b$ have sine magnitudes below $0.325M$ in both fits. Put $D=p-a-b$ in angle notation. Then $|\sin D|\ge0.32M$ in either fit. Its sign is the sign of $c_a c_b$ because one can move $a,b$ to their nearest multiples of $\pi$ without increasing their sine magnitudes or crossing a zero of $\sin D$. These cosine signs agree between fits since $e<1/49$ and their magnitudes exceed $0.94$.

The squared-sine and product bounds give $|\Delta s_p|\le2.1e/M$ and $|\Delta s_a|,|\Delta s_b|\le7e/M$. Expand
$$
 \cos D=c_pc_ac_b+(s_ps_a)c_b+(s_ps_b)c_a-c_ps_as_b.
$$
The four errors are bounded by $6e,6.7e,6.7e,6.55e$, respectively, using the measured pivot products in the middle two terms. Thus $|\Delta\cos D|<26e$. The measured rectangle $\cos(q+D)$ gives $|\Delta(s_q\sin D)|<30e$. Opposite target signs would instead give at least $2(7\sqrt e)(0.32M)>31e$. This proves the bound uniformly in table size. It concerns compatible fits to a single transcript, with no assertion about the number of copies needed per setting.

Neither result supplies a gravitational law. I found no blocking mathematical gap within the stated assumptions.
