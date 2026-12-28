# D157 · Recovering a whole field from finite ramps

Independent derivation by OpenAI Codex, 28 December 2026. I received the question, the [earlier flat theorem](../horizon-information/records/INDEPENDENT.md), [sample examples](../horizon-information/records/SAMPLES.md) and [prior](RAYS-PRIOR.md) [screens](FIELD-PRIOR.md), with no proposed answer. This variant asks what it would cost a simulation team to bound a local residual everywhere in a region while allowing one unknown cosmological term.

**First failure test.** Finite data must control *changes* of trace over the entire patch. A pointwise bound on null projections can lose a logarithm here. Check this obstruction before accepting a pointwise reconstruction. Lower bounds must meet conservation and survive the single constant fit.

## Failure of the single-scale argument

The radial stress in [Step 4 of the flat theorem](../horizon-information/records/INDEPENDENT.md) can have null contractions $O(h)$ but trace drift of order $h\log(1/h)$ even under a fixed Lipschitz budget. Take $R$ constant, $r=\epsilon=h$, use cutoffs varying over intervals of widths comparable to their radii and place the centre inside the cube. The derivatives of the radial functions and the angular terms are $O(1)$ since their non-constant parts occur at radius at least $h/2$. Rescale by a fixed small factor. Thus reconstructing contractions everywhere to precision $h$ and then using only that bound can lose a logarithm. This does not yet give a lower bound against actual sampled ramps.

## Statement

**PROVED under the following assumptions.** Set $K=[0,1]^4$ and allow the laboratory $[-8,9]^4$ in a fixed Minkowski chart with metric $g=\operatorname{diag}(-1,1,1,1)$. Take symmetric covariant $D$ with each component bounded by one and Euclidean Lipschitz constant at most one, satisfying $\partial_a D^a{}_b=0$ distributionally. For $k=(1,n)$ with $n$ one of the six signed axes or three $(e_i+e_j)/\sqrt2$, $i<j$, write $q_k=D(k,k)$. One scalar query is
$$
W_Lq_k(z)=2\int_0^1(1-u)q_k(z+Luk)\,du,\qquad L\in\{1,2\},
$$
with an arbitrary additive error of magnitude at most $\delta$. All segments must fit. The deterministic minimax error over at most $N\ge1$ adaptive queries, in the loss
$$
\inf_{c\in\mathbb R}\|\widehat D-D-cg\|_{L^\infty(K),\max},
$$
is of order $\min\{1,N^{-1/4}+\sqrt\delta\}$. Counting a fixed bundle of readings per query changes only constants. Processing and the representation of the answer are free. This is a different target from the fixed four-ball mean.

## Separate the four sampling coordinates

Write $W=W_1q_k$, $A(z)=\int_0^1q_k(z+uk)\,du$ and use coordinates $(t,y)$ with $z=(t,y+tn)$. The Jacobian is one and $\partial_k=\partial_t$ at fixed $y$. Splitting the long segment and integrating by parts gives
$$
 A=2W_2q_k-\tfrac12(W+W(\cdot+k)),\qquad
 q_k=A-\tfrac12\partial_t W.
$$
On every fixed $y$ line, both $W$ and $A$ have uniformly Lipschitz first derivatives, by $\partial_tW=2(A-q_k)$ and $\partial_t A=q_k(\cdot+k)-q_k$. This extra smoothness holds along the ray.

For a scale $0<s\le1$ take transverse mesh $d$ in $[-3,4]^3$ and longitudinal mesh $b$ in $[-1,2]$, both at most one. Use regular partitions including endpoints, rounding numbers of intervals up. These coordinates cover $[-1,2]^4$ in the original chart and every needed shifted segment fits the laboratory. Three readings per node give $W,A$ with errors at most $\delta,3\delta$. Interpolate each first linearly in $t$ and then by nearest grid point in $y$. Call the resulting functions $\widehat W,\widehat A$, and put $\widehat q_{k,s}=\widehat A-\tfrac12\partial_t\widehat W$ in distributions.

The key is to compare first with the *true* continuous longitudinal functions at the chosen transverse nodes. Let $P$ denote the nearest transverse projection acting on functions. Then
$$
\|\widehat W-PW\|_\infty+\|\widehat A-PA\|_\infty\le C(b^2+\delta)
$$
by linear interpolation of functions with Lipschitz derivative. Also $Pq_k=PA-\tfrac12\partial_t(PW)$ exactly, as the selected transverse node is independent of $t$. Hence for any smooth test $\psi$ compactly supported in $(-1,2)^4$,
$$
|\langle\widehat q_{k,s}-q_k,\psi\rangle|
\le C d\|\psi\|_1+C(b^2+\delta)(\|\psi\|_1+\|\nabla\psi\|_1).
$$
The first term uses $\|Pq_k-q_k\|_\infty\le Cd$. Charging the transverse error to the derivative of the test would spoil the count.

Write $D^a{}_b=S^a{}_b+f\delta^a_b$, where $4f=D^a{}_a$. Use the fixed inverse of the nine directions in [Step 2](../horizon-information/records/INDEPENDENT.md) to define $\widehat S_s$ from the nine $\widehat q_{k,s}$. Each component has the same test bound up to a constant, since this is a fixed linear combination.

## Recover changes of trace without a logarithm

Fix a smooth unit-mass non-negative kernel $\phi$ supported in the open unit ball and let $\psi_{x,u}(z)=u^{-4}\phi((z-x)/u)$. Denote means against it by subscripts $u$ on true fields. Conservation and integration by parts give
$$
\partial_{x^j}f_u(x)=\langle S^a{}_j,\partial_{z^a}\psi_{x,u}\rangle,\qquad
\partial_u f_u(x)=
\left\langle S^a{}_j,\partial_{z^a}\left(\frac{z^j-x^j}{u}\psi_{x,u}\right)\right\rangle
$$
with summed repeated indices. In both expressions at $u\in[s,2s]$, $u\le1$, the tests and their gradients have $L^1$ norms $O(1/s)$ and $O(1/s^2)$. Replacing $S$ by $\widehat S_s$ therefore costs at most
$$
 C E_s/s,\qquad E_s=d+(b^2+\delta)/s .
$$
For $S_s$ itself the corresponding mean of $\widehat S_s$ has error $O(E_s)$.

Take dyadic $h=2^{-m}$, and $s=h,2h,\ldots,1$. Fix $x_0\in K$. Estimate $f_h(x)-f_1(x_0)$ by integrating the first formula at unit radius along the straight line from $x_0$ to $x$, then the second from one down to $h$, using the grid for $s$ throughout $[s,2s]$. The unit grid handles translation. Each interval contributes $O(E_s)$ error. Add the estimated mean of $S$ at $h$ to this scalar times the identity and lower the first index. The resulting error relative to $D-f_1(x_0)g$ is bounded uniformly by
$$
 C\left(h+\sum_{s=h,2h,\ldots,1}E_s\right),
$$
since replacing the true field by its mean at $h$ costs $O(h)$. Only one scalar fit was used. Equivalently, applying these estimates to differences of fields consistent with the same readings bounds the diameter of the feasible set in the quotient norm.

Choose $d=h(h/s)^{1/9}$ and $b=\sqrt{sd}$. Then $E_s=2d+\delta/s$ and the sum costs $O(h+\delta/h)$. The number of readings at each scale, including all directions, is at most
$$
 C d^{-3}b^{-1}=C h^{-4}(h/s)^{1/9}.
$$
Both budgets sum geometrically. Taking $h$ rounded up dyadically from $\max\{(C_0/N)^{1/4},\sqrt\delta\}$ for a sufficiently large fixed $C_0$ fits the budget. If this exceeds one, return zero and enlarge the fixed constant in the rate.

## Two obstructions

**Even arbitrary scalar linear measurements.** Partition $K$ into $m^4>N$ subcubes with $m=\lfloor N^{1/4}\rfloor+1$, centres $z_j$ and side $\ell=1/m$. Choose a smooth function $\varphi$ compactly supported in $(-1/2,1/2)^4$, equal to $z^1z^2$ near zero, using two spatial coordinates. For $\Phi_j(z)=\ell^3\varphi((z-z_j)/\ell)$ set
$$
D^{(j)}_{11}=\partial_2^2\Phi_j,\quad
D^{(j)}_{22}=\partial_1^2\Phi_j,\quad
D^{(j)}_{12}=D^{(j)}_{21}=-\partial_1\partial_2\Phi_j
$$
and all other components zero. Commuting spatial derivatives proves conservation. The supports are disjoint, the values are $O(\ell)$ and the gradients $O(1)$. Thus a fixed small multiple of any combination with coefficients of absolute value at most one is admissible. Follow the algorithm on zero readings. The at most $N$ resulting linear forms annihilate a common nonzero combination by dimension, which we normalise to largest absolute coefficient one. Both signs give the same transcript. At the corresponding centre the off-diagonal term has magnitude a fixed multiple of $\ell$, unchanged by a metric shift. The algorithm must incur at least that much error on one sign. This argument would fail for the average of each complete bump because the differentiated potentials integrate to zero.

**Even infinitely many noisy ramps.** For $\delta>0$ set $r=\min(1,\sqrt\delta)$ and use spatial pressure $D_{ij}=(r/4)\cos(t/r)\delta_{ij}$ with all time components zero. This is conserved and meets the bounds. Each null contraction equals the pressure scalar. Integration by parts gives a ramp multiplier at most $4r/L$ in modulus, so both signs can give all-zero noisy readings. At $t=0$ spatial and temporal mixed diagonals differ by $r/4$ in magnitude, so one sign costs at least $r/8$ after any constant fit. Combining the two lower bounds proves the order.

## What remains

This proves a worst-case sampling cost in a prescribed linear measurement model. It makes no independent physical prediction. The dimension obstruction does not decide the cost of a single fixed mean. For variable affine flows one would also need to bound interpolation along those flows and control the change of coordinates in the trace estimate.
