# Separate check of the argument for arbitrary views

D103 · 27 December 2026 · Internal AI review of [ALLVIEWS103](ALLVIEWS103.md)

I found no missing contribution of relative order $1/X$ under the stated restrictions. The result is conditional on the earlier estimates for the sampled inverse, in particular [EVEN91 §§2–5 and (10)](EVEN91.md). I checked how these estimates are used here. I have not independently proved the earlier operator estimates. No spatial symmetry or ability to reverse the physical perturbation is needed for this particular cancellation.

## Where a sign-dependent term could survive

A zero average on one line is insufficient. The useful fact in (1) is that for the actual central endpoints $x,y$ in lab units,
$$
 F(x,y)=\int_0^1 G((1-a)x+ay)\,da
$$
vanishes on a whole neighbourhood of these pairs. The margin in lab time is fixed by the gap after restricting the endpoints as in EVEN91 §2. The coordinate of the line is affine in lab time and the spatial polynomial has degree at most $m$. This argument also applies after moving either end a sufficiently small distance independently. Keep the spatial cutoff flat on this enlarged compact set. In particular
$$
 0=\partial_{x_j}\partial_{y_k} F(x,y)
   =\int_0^1 a(1-a)\,\partial_{jk}G((1-a)x+ay)\,da.
$$
This verifies the Hessian cancellation without expanding the polynomial. The actual time slope bounded away from zero and compact support give uniform trapezoid errors of order $n^{-2}$ for the averages.

The endpoint factors in [RESPONSE (5)](RESPONSE.md) depend only on the two central endpoints and exterior marks after the reduction. The cutoffs in EVEN91 §2 also depend only on endpoints and order. Thus permutation of all homogeneous steps under the integral is legitimate. The maximum displacement bound of EVEN91 §3 applies **after integration** for each permutation by relabelling. A pointwise bound on all permutations by the centred maximum of one ordering would be false. The calculation keeps the signed endpoint factors. Using the $o(1)$ endpoint replacement of [PROFILE (1)](PROFILE.md) on the original linear term before cancellation would not suffice.

## Independent check with random labels

Here is a second way to evaluate the linear part. It uses a continuous integral in place of the discrete quadrature. In lab units write $v_i$ for the step vectors. Discard cases with any $|v_i|>r_X=C(\log X)^2/X$, for a sufficiently large fixed $C$ depending on the pose. The exponential moment of a homogeneous step and the weighted bound for the exceptional step in EVEN91 (4) pay for this by a union bound. There are only polynomially many choices of order and marked place. The unrestricted endpoint estimate in [RESPONSE §3](RESPONSE.md) loses only $O(\sqrt X)$ for unit mass at one order, so the tail is negligible against every inverse power.

Mark one homogeneous step $j$. Give all the steps independent uniform labels in $[0,1]$ and order them by their labels. The sum over all possible starts in the linear term is $n$ times the average at the marked start, under the integrated homogeneous measure. Conditional on label $a$ of step $j$, each other step independently precedes it with probability $a$. The marked start equals
$$
 p_j(a)+W,\quad p_j(a)=x+a\sum_{i\ne j}v_i,\qquad
 W=\sum_{i\ne j}(B_i-a)v_i,\quad B_i\sim\mathrm{Bernoulli}(a).
$$
The line ends at $y-v_j$, still inside the neighbourhood above. The conditional mean of $W$ is zero and its conditional second moment matrix is $a(1-a)\sum_{i\ne j}v_iv_i^\top$. Causality bounds $\sum |v_i|$ by a constant, so $\sum |v_i|^2=O(r_X)$. Expanding fourth moments of independent centred variables gives $\mathbb E|W|^4=O(r_X^2)$ uniformly in $a$. Taylor expansion and integration over $a$ now kill the constant, linear and quadratic terms by $F=0$ and the mixed derivative identity. The remaining bound for the whole sum is $O(n r_X^{3/2})=o(1)$ before multiplying by $b/X$. The relative integrated mass of the homogeneous paths is bounded by [RESPONSE (8)](RESPONSE.md).

For the single exceptional density, mark that step and give it a random label as above. The factor $n$ now sums its possible positions among the other steps. At a fixed displacement $w$ the linear density $d_{p_j(a)}(w)$ integrates to zero over $a$. Indeed the first variation in [COLUMNS §1](COLUMNS.md#the-term-of-degree-one) evaluates the field or a diamond average at relative points inside the causal interval of this step. Every relative shift $r$ there is $O(r_X)$ in lab units, so integration gives $F(x+r,y-v_j+r)=0$. This also kills the diagonal terms. At each fixed scale the retarded series on this bounded time slab is absolutely convergent by time ordering. The norm estimates, rather than that fixed-scale convergence, give uniform bounds as the scale changes.

Moving the start from $p_j(a)$ to $p_j(a)+W$ costs $O(\sqrt{r_X})$ times the pointwise supremum of the lab derivative at fixed displacement, whose weighted mass is $O(X^{-1})$ by EVEN91 (4). The factor $T$ in that estimate is exactly the scale needed for lab derivatives, up to the fixed change of coordinates. The projected estimate [RESPONSE (8)](RESPONSE.md) with one insertion includes the multiplicity $n$. Restoring the coefficient $b/X$ gives $O(\sqrt{r_X}/X)=o(X^{-1})$. This is the step that a calculation of just the mean segment would miss.

The discarded scalar products next to this insertion differ from one by at most a constant times $|b\sum G_i/X|+O(1/X)$, including omission of the marked place. EVEN91 (3), (5) supply a further $O(X^{-1/2}+(\log X)^3/X)$ in the integral. With no exceptional step the cubic and mixed terms of the odd contrast cost $O(X^{-3/2})$ by the same moments. This checks that the sign average in EVEN91 (10) indeed gives either individual sign through this order.

## Check on a possible interaction between two distinct pulses

One can check the ambiguity directly on the two kernels. For one pulse write $l_i$ for the axial derivative and $h_i$ for the transverse gradient in EVEN91 (10). The endpoint derivatives of its identically zero $F$ give
$$
 \int a l_i=\int(1-a) l_i=0,\qquad \int h_i=0 .
$$
For two disjoint pulses in temporal order the bridge kernel is $a(1-c)$ and the free kernel is $a$ on the product of their respective supports. Each cross term therefore vanishes. On an individual pulse the $ac$ part of the bridge also vanishes. Shifting the origin of both fractions in $\min(a,c)$ adds a constant, annihilated by the zero integrals. Thus all the dependence on the pulse offset comes from the spatial polynomial and its derivatives. The degree of each square or product is at most $2m$. This recovers the power-sum criterion directly.

For the quadrupole, $\varphi'$ has zero moments through degree two by integration by parts, evenness and $\int\varphi=0$. The two positive triples have sums 12 and sums of squares 62. Including the negatives gives offset powers of orders zero through four equal to $6,0,6,0,31/4$. The smallest spacing $(\sqrt7-\sqrt6)/2$ exceeds $0.06$, and the outermost support lies within $|s|<1.5$.

These checks establish agreement of the indicated coefficients of separate population covariances. They leave open mixed measurements between different views on one sample, higher-order terms, and finite-density performance.
