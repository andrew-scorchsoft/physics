# What two observers can agree on at a coarser resolution

D165–166 · 28 December 2026. A useful transfer should predict a different experiment's exponents from its response kernel. We can do that for a radial AdS equation test, a restricted boundary-state experiment and a spherical deflection experiment. The material models differ. We need a particular integral response and a regularity budget. See [prior work](PRIOR-ADS.md) and the [independent point derivation](BLIND.md).

## PROVED · a scale-dependent recovery bound

For $\alpha$ a positive integer or half-integer let $I^\alpha$ denote left integration from zero against $t_+^{\alpha-1}/\Gamma(\alpha)$. Use $I^0$ for the identity. On $[0,1]$ let $f$ be smooth, zero in some neighbourhood of zero and $\operatorname{Lip}(f)\le M$, $M>0$. A query at any $x\in(0,1]$ returns $F(x)=I^\alpha f(x)$ with arbitrary absolute error at most $\delta$. Algorithms may choose $N$ points adaptively but are deterministic. Measure worst-case uniform error over centres $t\in[1/4,3/4]$ in

$$
 J_{t,w}f=\int f(x)\phi((x-t)/w)\,dx/w,\quad 0<w\le1/16,\qquad J_{t,0}f=f(t).
$$

Fix a non-negative smooth unit-mass $\phi$ compactly supported inside $(-1,1)$. With $h=\max(N^{-1},(\delta/M)^{1/(\alpha+1)})$ and $h$ sufficiently small, the minimax error is

$$
 \boxed{e(N,\delta,w)\asymp M h\min\{1,(h/w)^\alpha\}.}
$$

At zero width use the first term. Constants may depend on the kernel and order, never on the three resources. At fixed positive width a smooth average costs order $MN^{-(1+\alpha)}+\delta$, while point error can be orders of magnitude larger. Two compatible models agree to within twice the upper error on such averages. Independent reconstructions of the same input agree to within the sum of their guarantees. This says nothing about agreement if either model class is wrong.

### Upper bound

Use the [interpolation proof](BLIND.md) with $m=\lceil\alpha\rceil$, $b=m-\alpha$. It works also for $m=1$. We have a piecewise polynomial $P$ with $\|P-F\|_\infty\lesssim \eta=\delta+MN^{-(1+\alpha)}$. Backward differences of $I^bP$ at step $h$ give point error $O(Mh)$, hence this bound on averages too. Alternatively, put $\psi(x)=\phi((x-t)/w)/w$. Pair $P$ with

$$
 H_{t,w}(x)=I_{\rm right}^{b}((-1)^m\psi^{(m)})(x),
$$

where the right integral runs towards increasing arguments. This gives $J_{t,w}f$ exactly for $P=F$ by the beta integral $I^b I^\alpha=I^m$, Fubini and integration by parts. Write $H_{t,w}(x)=w^{-1-\alpha}H((x-t)/w)$. The fixed $H$ vanishes to the right of the support and is integrable. For $b=1/2$ and argument below $-2$, move $m$ derivatives onto the kernel to get decay $O(|x|^{-1-\alpha})$. For $b=0$ it has compact support. Thus the error is $O(\eta w^{-\alpha})$, proving the upper half. These are linear combinations of the readings with weights fixed before measurement. For one requested centre, precomputed weights require $O(N)$ multiply-adds. Weight preparation and rounding must be included for finite arithmetic.

### Lower bound · hide data inside the measured band

For a non-negative nonzero smooth bump $B$ supported inside $(0,1)$, let $g=(I^b B)^{(m)}$ on the line from the left, with zero past. This is smooth since derivatives may act on the bump. Then $I^\alpha g=B$ by the same semigroup identity. It is nonzero somewhere inside $(0,1)$ or the causal integral would vanish there. Both $g$ and $g'$ are bounded and for $x>2$ decay at least as $x^{-1-\alpha}$ and $x^{-2-\alpha}$ by differentiating the kernel there. For integer order they vanish past the bump.

Consequently data bumps $cM\ell^{1+\alpha}B((x-x_i)/\ell)$ on any collection of disjoint cells of the same length $\ell$ inside $[1/8,7/8]$ are realisable simultaneously with arbitrary signs and $c>0$ fixed sufficiently small. Each contributes $cM\ell g((x-x_i)/\ell)$ to $f$. The derivative sum costs only $O(cM)$, since in each bin of past distances of width $\ell$ there are at most two starts and the bounds sum. The field vanishes near zero. On the zero transcript choose only empty cells to evade exact samples. For the noise test one may instead fill any such cells with $\ell\le(\delta/M)^{1/(1+\alpha)}$, reducing $c$ if needed. Both signs remain indistinguishable.

Take the larger scale in the definition of $h$. If it is $1/N$ use empty cells, otherwise use bounded noise. Choose a small fixed $\gamma>0$.

* For $0\le w\le\gamma h$ take one cell of length $h/32$ inside $[3/8,5/8]$. In the sampling case a gap of this size exists. Centre on a point where the scaled $g$ has fixed nonzero sign on the averaging window, possible for $\gamma$ sufficiently small by continuity. The separation is at least a constant times $Mh$.
* For $w>\gamma h$, $H$ has a fixed-sign interval $J$ inside $(-1,1)$ where $|H|\ge c_1>0$. Otherwise applying $I_{\rm right}^\alpha$ to $H$ there would give zero, contradicting $\phi\ne0$. Tile $[3/8,5/8]$ with cells of length $\ell=\lambda h$ ignoring a final fragment, with $\lambda$ sufficiently small relative to $\gamma |J|$ and $1/32$. Even after discarding all cells with queries in their interior in the sampling case, at least a constant times $1/\ell$ cells remain. For each such cell a set of centres of length at least $w|J|/2$ has the entire cell inside $t+wJ$. These centres all lie in $[1/4,3/4]$. By integration some centre works for at least a constant times $w/\ell$ cells. Fill just those cells. The adjoint pairing has magnitude at least a constant times
$$
 (w/\ell) M\ell^{\alpha+2} w^{-1-\alpha}\asymp M h^{\alpha+1}w^{-\alpha}.
$$

Halving the separation of opposite signs proves the lower bound. In particular the point obstruction can be interior, even with an exact continuum of noisy measurements extending past it. Adaptive choices on other transcripts cannot repair this one.

## Three calibrations and a control

1. **AdS.** [The calculation](BLIND.md) gives $\alpha=(d+3)/2$ for the scaled time-time defect in $d+1$ bulk dimensions, using squared radii. The map is $F(x)=-\sqrt{x}\,\delta A(\sqrt{x})/c_d$. Constant absolute area errors cost at most a constant times as much in $F$. All lower data bumps have $x\ge1/8$, so the reverse conversion costs a fixed factor too. The theorem applies unchanged in order to raw area errors. Its smooth averages are of the specified scaled component in squared depth.
2. **CFT quantum state.** Linearise the [interval experiment](INTERVALS.md) about $F_{\rm map}(x)=x+\lambda v(x)$, fixing the left endpoint at zero. For $q=-v'''/2$ and $s$ as there, integration by parts gives
$$
 x\,\partial_\lambda s(0,x)|_0
 =v(x)-v(0)-x[v'(0)+v'(x)]/2
 =\int_0^x(x-y)yq(y)\,dy .
$$
Thus $\alpha=2$, $f(y)=yq(y)$. For the lower examples any smooth $f$ zero near the origin is realised by integrating $v'''=-2f/y$ and cutting off beyond the patch. The diffeomorphism exists for small enough amplitude. As above, converting bounded errors in the first variation of $s$ costs no change in order. This is a fixed-left-endpoint **tangent** experiment. [Two translated lengths](INTERVALS.md) give the same point exponent on a different, nonlinear class without access to shrinking intervals.

3. **Spherical optics.** Use the [D164 construction at 588c5a74](https://github.com/andrew-scorchsoft/physics/blob/588c5a7472568b806f8171b602ff8ef19f7c8add/explorations/galactic-inference/OPTICS.md), here with a **known exterior**. Write the static metric in optical radius $R=r e^{-\Phi}$ as $e^{2\Phi}(-dt^2+A^2dR^2+R^2d\Omega^2)$. Fix the smooth lapse with $q=r\Phi'<1$ and a regular strictly positive background $A_0$. A null ray with impact $b$ traverses $d\varphi/dR=bA/(R\sqrt{R^2-b^2})$ on the outgoing half by energy and angular momentum conservation. Both halves contribute. Measure the signed deflection angle on a known winding branch. Magnitudes alone would identify opposite changes about a flat optical baseline. For differences with $A-A_0=0$ at $R^2\ge2$, use only deflections with $1\le b^2\le2$. Put $x=2-b^2$ and $y=2-R^2$. Then
$$
 \frac{\Delta\mathrm{angle}(b)}{b\sqrt\pi}
 =I^{1/2} f(x),\qquad f(y)=\frac{A(\sqrt{2-y})-A_0(\sqrt{2-y})}{2-y}.
$$
Impose the same Lipschitz budget on this $f$. Matching the exterior guarantees $f(0)=0$, sufficient for the upper bound. The lower examples even vanish on a collar. This predicts $N^{-1}+\delta^{2/3}$ for the interior profile and $N^{-3/2}+\delta$ for fixed smooth averages of $f$ at fixed $M$. For the interior profile the same pointwise uniform order applies to compactness $m/r=[1-((1-q)A)^{-2}]/2$ by a smooth conversion with derivative bounded away from zero on the designated bounded positive range. A smooth mean of $f$ does not equal the mass mean. No assertion concerns a particle species.

The lower constructions are admissible as small static Einstein metrics with unspecified anisotropic matter, even requiring the dominant energy condition. For clarity, use areal coordinate $r$ and the D164 background $m_0=\mu r^3/(1+r^2)^{3/2}$, $0<\mu<1/10$, $q=(m_0/r)/(1-2m_0/r)$, $\Phi(\infty)=0$. Then $\rho_0=m_0'/(4\pi r^2)>0$, $p_{r0}=0$, $p_{t0}=q\rho_0/2$, giving a strict margin on the affected compact annulus. Extend the lower constructions smoothly to $y>1$ using the same integral formula, taper to zero by $y=3/2$, and leave the core unchanged. Their $C^1$ size stays $O(cM)$ by the summable tail. At fixed lapse the density and both pressures depend continuously on $A,A'$ there. Indeed $4\pi r^2p_r=q(1-2m/r)-m/r$ and $2p_t=2p_r+r p_r'+q(\rho+p_r)$. Choosing the fixed multiplier small retains the strict margin. There is no equation of state or stability result for these changes. Unlike the missing-tail example in D164, only **interior finite sampling and noise** are at issue.

4. **Affine control.** For the spatially uniform conserved pressure in [R356](../horizon-information/records/INDEPENDENT.md), use ramps starting at time zero with continuously selectable length $x\le1$ and observe $x^2 W_x/2$. This gives exactly $I^2 p(x)$. On our smooth class the rates coincide with the fixed-endpoint boundary stress experiment above, also for absolute errors on $W_x$ by the same support argument. The translating, two-fixed-length tensor theorem R357 has a different experiment, target and rate. This does not rederive it.

## What did and did not transfer?

With $\alpha=2$ and equal normalised priors and errors, the last and second experiments have identical achievable error sets for these targets. The identity map on transcripts simulates each allowed protocol in either direction. With different orders, a tenfold improvement in point resolution in the noise-dominated regime costs a factor $10^{1+\alpha}$ in precision up to order constants. That is $10^4$ in radial AdS with $d=3$ versus $10^{3/2}$ in the optical example. None of this implies a shared force or loss of quantum coherence. Does a comparable law hold with unknown boundary dependence and a specified angular bandwidth? What price replaces the deterministic tolerance when the raw data are copies of a state?
