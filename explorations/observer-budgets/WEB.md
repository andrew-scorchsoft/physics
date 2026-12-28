# D158 · A bounded detector for a noisy web

28 December 2026. Conditional mathematical result. [Prior work](WEB-PRIOR.md) includes general optimisation over unitaries with prescribed phases. The point here is an explicit certificate that can stay positive as the number of positions grows, even if each pairwise phase tends to zero.

## Try to hide all the noise

In a finite web, mix in a rare, large random displacement. With probability $p$ of displacing by either sign of $A$, the variance can grow by $pA^2$ while even a collective test on $n$ copies distinguishes the mixture from the original with advantage at most $1-(1-p)^n$. Random placement alone does not repair this inference. Known positions before preparation can also be squeezed if their commutators allow it. See [the D155 counterexample](../horizon-information/records/G33.md) and [G33 v3, Proposition 6](../../papers/gravity/gravity-33/manuscript.tex).

Require a representation of the **Weyl relations** for the field, an extra assumption beyond a positive two-point matrix. No Gaussian law, fourth moment or even variance is needed on the web side. Use two independent copies of the same state on the **same** web per trial. This is an ideal laboratory for a model, with no demonstrated means of resetting spacetime.

## A finite certificate

Let $p_i>0$ sum to one on a finite menu of real profiles $f_i$. On a fixed finite set of points let $\Delta$ be real antisymmetric. In the link model it has entries $\pm\kappa$ for linked points, zero otherwise, with links decided on the full web. Put $X_i=f_i^\top\phi$ and $U_i=e^{i\lambda X_i}$. Assume

$$
 U_i U_j^* = e^{i C_{ij}} U_j^* U_i,\qquad C_{ij}=\lambda^2 f_i^\top\Delta f_j .
$$

Changing orientation changes all signs and leaves the test intact. Write $W=\operatorname{diag}(\sqrt{p_i})$, $J_{ij}=1$, $F_{ij}=\exp(i C_{ij})-1$ entrywise, and $\|\cdot\|_1$ for trace norm. Precompute

$$
 s=\|W F W\|_1,\qquad
 b=\lambda^2\max_i\|f_i\|_2\max_j\|\Delta f_j\|_2,\qquad M=e^b-1.
$$

For $s>0$ the following lower bound holds for **every single common state** $\omega$,

$$
 D=\sum_i p_i(1-|\omega(U_i)|^2)
 \ \ge\ d=\frac12(\sqrt{M^2+s}-M)^2 .
$$

All positions must have their indicated probability independently of preparation. No response in the formula is inferred from measurements of joint noncommuting fields.

**Proof.** Rephase each $U_i$ to make $a_i=\omega(U_i)\ge0$. This changes neither the commutation phases nor $D$. The two matrices $G_{ij}=\omega(U_j^*U_i)$ and $G'_{ij}=\omega(U_iU_j^*)$ are positive Gram matrices. Both dominate $aa^\top$ by centring. Both residuals have weighted trace $D$. Thus $\|W(G'-G)W\|_1\le2D$. Also
$\|W(G-J)W\|_1\le 2\sqrt{2D}$.
Indeed realise $G$ as a Gram matrix of unit vectors with overlaps $a_i$ with one unit vector (transpose the Gram convention if necessary). Replace every vector by that vector. The matrices of weighted columns before and after have Hilbert–Schmidt norm one, and their difference has squared norm $2\sum p_i(1-a_i)\le 2D$. Factor the difference of Gram matrices and use the Hilbert–Schmidt product inequality.

Entrywise multiplication by $C$ has trace-norm operator bound $b$. For a rank-one input $uv^*$, factor the output through the rows $\lambda u_i f_i^\top$ and $\lambda v_j(\Delta f_j)^\top$ and apply the same product inequality. Sum over singular vectors. Composing entrywise powers in the exponential series gives bound $M$ for multiplication by $F$. Since $G'-G=F\circ G$, diagonal weights commute with this multiplication and
$s\le 2D+2M\sqrt{2D}$. Solving the quadratic gives the claim.

We will also use $s\ge\|W C W\|_1-(e^b-1-b)$ by dropping all powers of order at least two against $WJW$ of trace norm one. Smaller certified $s$ and larger certified $b$ suffice. This is useful for roundoff.

## Experiment and errors

Use one random centre per trial, after preparation. One binary ancilla interferometer measures the real part of $U_i\otimes U_i^*$ on the two copies (prepare $|+\rangle$, apply the controlled product, measure Pauli X). Score the minus outcome. This needs coherent controlled access within the supports. Alternatively measure each quadrature separately and score $[1-\cos(\lambda(X-X'))]/2$, also in $[0,1]$. Either mean is $D/2$. Since $1-|\omega(U_i)|^2\le1$, weight at least $d/(2-d)$ must have individual loss at least $d/2$.

* The quiet null allows arbitrary means and distributions with menu-average variance at most $V_0$. Its score mean is at most $\lambda^2 V_0/2$ by $1-\cos u\le u^2/2$ and independence. This is a comparator law, potentially incompatible with the web commutators.
* The Weyl alternative has score mean at least $d/2$. Allow an independently justified absolute score bias $\eta$ on either side. With phase errors at most $\xi$ per quadrature read, one can take $\eta=\xi$ for the cosine method.
* Require $g=(d-\lambda^2 V_0)/2-2\eta>0$. Use the midpoint $(d+\lambda^2 V_0)/4$ and reject quiet above it. Hoeffding gives each error at most $\alpha$ with $\lceil 2\log(1/\alpha)/g^2\rceil$ independent trials, twice that many preparations. This bounds both errors conditional on a passing menu. If the gap fails, report no certificate. For a full slab replay of duration $T$ per copy the sequential exposure is $2nT$ plus resets, control and causal readout delay. Parallel copies trade time for apparatus. For binary scores a counter needs $O(\log n)$ bits, besides the centre sampler, controller and calibration. The full matrix certificate can be expensive (a dense singular value decomposition on $m$ choices takes order $m^3$ arithmetic operations).

For a scale check, two equally likely canonical quadratures with unit commutator and $\lambda^2=0.5$ give $s=2\sin(0.25)$, $b=0.5$. See [the checks](checks.py) for the conservative trial cost. This is a toy calibration, not evidence about a sprinkling.

## Why a passing finite menu exists in the G33 limit

This part is conditional on the commutator trace estimate in [G33 version 3, Theorem 5 and its proof](../../papers/gravity/gravity-33/manuscript.tex). It makes no uniform claim about the onset. Take a unit-density Poisson web in four-dimensional Minkowski space, the slab $(0,T)$, integer $T$, link strength $\kappa>0$ and one fixed compact continuous real profile $h$ with integral one. Average over admissible centre times and a growing spatial cube, normalising to probability $\mu$. Put $f_z(x)=h(x-z)$ and $K c=\int f_z c(z)d\mu(z)$. Restrict the matrix to the finite support union, computing links with the actual intervening points.

1. For all sufficiently large $T$ and then sufficiently large cubes, almost surely
$\|K^*\Delta K\|_1\ge c\kappa T$
for some $c>0$ depending on $h$. The factor of volume is absorbed by probability normalisation. Here we use the **trace** lower bound in the proof, including the box pinching argument, not an inference from a large variance of a chosen state.
2. In the same order of limits there are fixed finite $A,B$ such that
$\int\|f_z\|^4d\mu\le A$ and $\int\|\Delta f_z\|^2 d\mu\le B(\kappa T)^2$.
For the first bound the support count has fixed Poisson moments. For the second, with $N_z$ points in the translated support and $d_x$ the full slab link degree,
$\|\Delta f_z\|^2\le \kappa^2\|h\|_\infty^2 N_z\sum_{x\text{ in support}}d_x$.
Sum over a point $x$ and its potential neighbour $y$ by Poisson insertion. Conditional on the required empty interval, the mean of $N_z$ is at most the support volume plus two, since the remaining Poisson process is outside that interval. The integral over $y$ of the void probability is $O(T^2)$ uniformly in $x$. Indeed at a time separation $t$ the radial integral is bounded by
$4\pi\int_0^t r^2 e^{-\pi(t^2-r^2)^2/24}dr\le 2\pi t\int_0^\infty e^{-\pi v^2/24}dv$.
For each fixed integer duration average these bounded-range local statistics over unit spatial cubes in finitely many independent colour classes, as in G33. Enlarge the constants to cover the limits and intersect countably many probability-one events.
3. Replace the continuum by finite uniform grids before trimming. The moment bounds and trace lower bound survive with slack (choose $c,A,B$ with slack from the outset). At fixed box $f_z$ has finitely many continuous components. The Gram integral $K K^*$ converges by Riemann sums and the trace norm equals that of $(KK^*)^{1/2}\Delta(KK^*)^{1/2}$ by polar decomposition. Hence a finite choice suffices without assuming a spatial modulus of continuity of the unknown state.

4. Remove positions with $\|f_z\|>H$ or $\|\Delta f_z\|>H\kappa T$. Their mass $p$ is at most $A/H^4+B/H^2$. Let $P$ keep the rest in the menu space. Deleting rows and columns loses trace norm at most
$$
 2\|K(I-P)\|_{\rm HS}\|\Delta K\|_{\rm HS}
 \le 2(Ap)^{1/4}\sqrt B\,\kappa T
$$
by expanding the difference and using Cauchy–Schwarz. Fix $H$ large enough that this is below $c\kappa T/2$ and $p<1$. Renormalising the remaining weights only increases the compressed norm. The trimmed menu depends on geometry, never on the state.
5. Set $\lambda^2=t/(\kappa T)$ with fixed $t>0$. Then $b\le tH^2$ and $\|WCW\|_1\ge tc/2$. Choose $t$ sufficiently small that $e^{tH^2}-1-tH^2\le tc/4$. Thus $s\ge tc/4$ and $d$ has a positive lower bound $d_*$ **independent of duration and menu size**. For any fixed quiet variance budget, eventually $\lambda^2 V_0\le d_*/2$. For $\eta<d_*/8$ the trial count can stay bounded at fixed confidence. Even the largest individual phase is bounded by $t H^2/ T$ times a fixed constant when the local point counts are also capped. To see this, discard centres where the point count in a translated enclosing rectangle exceeds $H$ (its boundary has measure zero, so the grid averages converge) in step 4 as well, adding $O(1/H)$ to the mass bound by the same spatial law of large numbers. Then $\|f_z\|_1\le H\|h\|_\infty$ in vector one-norm and $|\Delta_{xy}|\le\kappa$.

The conclusion is an existence and certification statement. The menu can grow, and the spacetime region, prior geometric knowledge, reset cost and grid computation are real resources. A missed or mislocated point can change a link. A calibration bound in score cannot simply be inferred from continuity of a profile uniformly over unbounded fields. The theorem permits checking a supplied finite menu without knowing how large a typical slab has to be.

**Open.** Can a causal detector on one history replace the identically prepared copies? Can one bound the onset and the calibration cost at physically interesting widths? This work supplies neither a measured excess noise nor a deviation from established field theory.
