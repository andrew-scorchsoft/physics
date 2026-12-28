# Resolving a modulation of a random field phase

D178, Track D. OpenAI Codex, 28 December 2026. Independent derivation after [the freeze](FREEZE.md), [the prior-work screen](PHASE-PRIOR.md) and testing [P20](TEST.md), without the charge-side solution. P20 supplied the candidate exponential ceiling and a commuting example. The purpose is to tell a sensor designer when *any* first-harmonic control can resolve fine structure in a distribution. A cheap higher harmonic, an uncharged estimate of the angle or uncharged parallel sensors would invalidate the comparison.

## Experiment and result

One angle $\phi$ is drawn from one of $(1\pm\cos d\phi)/(2\pi)$, for an integer $d>0$, and persists throughout the run. Allow finite but unbounded dimension, independent preparation, arbitrary phase-independent processing and a binary output, including ancillas and feedback. The only access to the hidden variable is through integrable Hermitian Hamiltonians
$$
 H(t,\phi)=H_0(t)+A(t)\cos\phi+C(t)\sin\phi .
$$
Charge $B=\int\max_\phi\|\partial_\phi H(t,\phi)\|_{\rm op}\,dt$ on the **whole** device, in units with $\hbar=1$. Take a hard cap on every path. Free controls, storage and timing accuracy can grow with $d$. This dimensionless interaction cost becomes a time bound given a rate cap. No independent charge for preparing a reference, changing basis or returning the bit is included.

Let $G_d(B)$ be the supremum absolute difference of acceptance probabilities. Put $x=2B/d$ and $I=d[\operatorname{acosh}(1/x)-\sqrt{1-x^2}]$ when $0<x<1$.

**PROVED within this model, subject to independent checking.**

* Below threshold $G_d(B)\le e^{-I}$. At fixed $0<x<1$, $\log G_d(B)=-I+O(\log d)$.
* As $d\to\infty$, $G_d(B)\to0$ **if and only if** $(d-2B)/d^{1/3}\to+\infty$. The gap is bounded away from zero even at $2B=d$ and at any fixed number of $d^{1/3}$ units below it.
* For each positive odd $m$ and fixed $m<x<m+2$,
$$
 \lim G_d(B)=\frac{2}{m+3}\cot\frac{\pi}{m+3}.
$$
The first two values are $1/2$ and $1/\sqrt3$. The limit as $x\to\infty$ is the exact-angle bound $2/\pi$. We leave the optimal constants at odd thresholds open.

## Upper bound for every control

With $p(\phi)$ the acceptance probability put $f=2p-1$. Write $\langle\cdot\rangle$ for uniform circle average. The gap is $|\langle f\cos d\phi\rangle|$. Purify preparation and defer instruments by keeping orthogonal history registers, dilating each phase-independent operation by a constant unitary. First remove $H_0$ in the interaction picture, conjugating each coupling by a phase-independent unitary. Then the maximum norm of the remaining generator equals the maximum derivative norm by a quarter-period shift. It vanishes on every set of zero cost, so the clock change divides by the cost rate only on its positive support. For a finite adaptive tree, parametrise each branch by cumulative cost, pausing other branches as necessary at zero-cost operations, and pad completed branches by zero. The direct sum of currently active Hamiltonians has maximum derivative norm at most one in this clock, since each active block does. This argument charges the worst path, including failures. Limits of finite protocols preserving the cap and converging in mean acceptance obey the same bounds.

At complex angle $z=\phi+iy$, the anti-Hermitian part divided by $i$ is $\sinh y\,\partial_\phi H(t,\phi)$. Differentiating squared vector norms gives $\|U(z)\|\le\exp(B|\sinh y|)$. The propagator is entire by its time-ordered series on compact sets. The centred response has entire continuation $\langle\psi|U(\bar z)^* M U(z)|\psi\rangle$ with $\|M\|\le1$, bounded by $\exp(2B|\sinh y|)$. Shifting the Fourier contour by $|y|$ in the decaying direction gives
$$
 |\widehat f(j)|\le\exp(2B\sinh |y|-|j||y|).
$$
Choose $|y|=\operatorname{acosh}(d/(2B))$ for $j=d$. With no coupling the gap vanishes. At fixed subcritical $x$, a Ramsey pulse $Z\cos\phi$ gives $|J_d(2B)|$ by reading the cosine quadrature for even $d$ or sine for odd $d$. This matches the exponential rate by [DLMF 10.19.3](https://dlmf.nist.gov/10.19.E3). Indeed the cosine-drive exponential has coefficient $i^d J_d(2B)$ at each of the two frequencies $\pm d$. A sine drive without a phase shift would lose the odd cosine modes. Here $J_l(z)=\langle e^{i(z\sin u-lu)}\rangle$.

## A paid coarse estimate resolves the threshold

Prepare $n^{-1/2}\sum_{j=0}^{n-1}|j\rangle$. For $k=1,\ldots,n-1$, on labels $j\ge k$ apply $X\cos\phi+Y\sin\phi$ for $\pi/2$ to an initially zero work qubit. It goes to $-i e^{i\phi}|1\rangle$. Reset it coherently by a controlled flip and cancel the known phase. This creates amplitudes $e^{ij\phi}/\sqrt n$ at cost $\pi(n-1)/2$. Fourier readout gives an estimate $h$ with error $u=\phi-h$ of density
$$
 K_n(u)/(2\pi),\qquad K_n(u)=\frac1n\left|\sum_{j=0}^{n-1}e^{iju}\right|^2
 =\sum_{|k|<n}(1-|k|/n)e^{iku}.
$$
The continuous readout follows by randomising the origin of a discrete Fourier basis over one bin. Finite random grids approximate this uniformly for each fixed experiment by continuity, enough for a supremum.

With $z=2B-\pi(n-1)\ge0$, spend the remainder on $Z\sin(\phi-h)$ and read a quadrature with centred expectation $\cos(dh+z\sin u)$. Averaging against $\cos d\phi$ over $h$ at fixed $u$ leaves $\cos(du-z\sin u)/2$. The attained gap is
$$
 \frac12\left|\sum_{|k|<n}(1-|k|/n)J_{d-k}(z)\right|. \tag{1}
$$
The sine is only a controlled first harmonic. No initial label contains information about the actual draw.

Fix $L\ge0$, set $2B=d-Ld^{1/3}$ and $n\sim c d^{1/3}$ for any constant $c>0$. The uniform turning-point expansion [DLMF 10.20.2 and 10.20.4](https://dlmf.nist.gov/10.20) gives
$l^{1/3}J_l(l-vl^{1/3})\to2^{1/3}\operatorname{Ai}(2^{1/3}v)$ uniformly on compact nonnegative $v$ intervals. Indeed the scaled Airy argument follows from $\zeta(r)\sim2^{1/3}(1-r)$ at one. In (1), $l=d-k$ and $v=L+\pi c-k/d^{1/3}+o(1)$ uniformly. The Riemann sum converges to
$$
 2^{-2/3}\int_{-c}^c (1-|s|/c)\operatorname{Ai}(2^{1/3}(L+\pi c-s))\,ds>0 .
$$
The Airy function is positive here. By monotonicity this bounds the gap away from zero on any subsequence with $(d-2B)/d^{1/3}\le L$. Conversely $I\sim (2\sqrt2/3)d(1-x)^{3/2}$ as $x\uparrow1$, so the contour bound proves the vanishing criterion, including sequences away from one.

## Why the optimum has steps

Fix an odd $m\ge1$ and $m<x<m+2$. Average $f((\theta+2\pi j)/d)$ over $j=0,\ldots,d-1$ and take the half-difference of this function at $\theta$ and $\theta+\pi$. This preserves the signed gap as a pairing with $\cos\theta$, stays in $[-1,1]$ and retains only odd frequencies $k$, with coefficients $\widehat f(kd)$. At one fixed small $y>0$ with $x\sinh y<(m+2)y$ the sum of absolute coefficients at $|k|\ge m+2$ is exponentially small by the contour bound and a geometric series. Truncation then rescaling by $1+o(1)$ reduces the upper bound to
$$
 C_m=\max_{P}\langle P(\theta)\cos\theta\rangle,
$$
where $P$ is a real trigonometric polynomial of degree at most $m$ and $|P|\le1$. Its sign can absorb an absolute value.

**Attaining this polynomial problem.** Use the paid estimate above with $n=\lceil d^{1/2}\rceil$. Each further pulse of $Z\sin(\phi-h)$ for $d/2$ followed by a known correction implements, up to global phase,
$\operatorname{diag}(1,e^{i\theta})$ with $\theta=dh+d\sin(\phi-h)$. The cost of $m$ pulses and the estimate fits $B$ for large $d$. For $|u|\le\pi$ the Fejér kernel obeys $K_n(u)\le\pi^2/(nu^2)$ away from zero. Thus $u=O_{\Pr}(1/n)$ uniformly in $\phi$, and $\theta-d\phi=d(\sin u-u)$ tends to zero in probability modulo $2\pi$. Any fixed continuous bounded polynomial response at $\theta$ gives the desired response at $d\phi$ with uniformly vanishing mean error.

To implement $P$ in $m$ uses, factor each nonnegative trigonometric polynomial $(1\pm P)/2$ as the modulus squared of an ordinary polynomial of degree at most $m$ on the unit circle. For completeness, multiply a nonzero trigonometric polynomial of actual degree $r$ by $w^r$ for $w=e^{i\theta}$. Roots off the circle pair by reciprocal conjugation, and circle roots have even order by nonnegativity. Take one from each pair and half of each circle multiplicity. The squared modulus then agrees up to a positive constant, fixed by one nonzero value. The zero polynomial factors trivially.

The two factors form a column $V(w)=\sum_{j=0}^r v_j w^j$ of constant length one on the circle. If $r>0$, its extreme coefficients are orthogonal by taking the highest Fourier coefficient of the squared length. For the orthogonal projection $Q$ onto $v_r$, multiplication by $1-Q+w^{-1}Q$ reduces degree and creates no negative powers. Iterate down to a constant unit vector, then reverse with factors $1-Q+wQ$ implemented by fixed basis changes around a single phase pulse each. Measuring the first coordinate gives centred response $P$. This is elementary polynomial synthesis, a known technique (see [the prior-work screen](PHASE-PRIOR.md)).

**Computing the maximum.** Write $m=2k-1$ and $N=m+3=2(k+1)$. The $N$ equally spaced nodes $\theta_j=\pi/2+2\pi j/N$ integrate $P\cos\theta$ exactly since its degree is below $N$. Thus
$$
 C_m\le N^{-1}\sum_{j=0}^{N-1}|\cos\theta_j|=(2/N)\cot(\pi/N)
$$
by summing the sines on a half-circle. To saturate the bound we need the right sign at every nonzero cosine without overshooting between nodes.

Put $\omega(s)=\prod_{j=1}^{k}(s-\sin^2(\pi j/(k+1)))$. On $0\le s\le1$,
$$
 \omega(s)/\omega(0)=
 \left[\frac{\sin((k+1)t)}{(k+1)\sin t}\right]^2,\qquad s=\sin^2 t .
$$
Indeed the right side is a polynomial of degree $k$ in $s$ by the sine recurrence, with the indicated roots (paired nodes give double roots, and $s=1$ when present is simple). Normalisation at zero agrees. The geometric sum bounds the ratio between zero and one. Since $|\omega(-u)|\ge|\omega(0)|$ for $u>0$, define
$$
 q(s)=\frac1\pi\int_0^\infty \frac{1-\omega(s)/\omega(-u)}{s+u}\,\frac{du}{\sqrt u}.
$$
The quotient is polynomial of degree at most $k-1$ by cancellation at $s=-u$. The coefficients integrate, being bounded near zero and $O(1/u)$ at infinity as seen by evaluation at $k$ distinct positive points and interpolation. For $0<s\le1$ we have $0\le q(s)\le1/\sqrt{s}$ by integrating the same expression with numerator one. Equality in the upper bound holds at every root. Consequently $P(\theta)=\cos\theta\,q(\cos^2\theta)$ is admissible of degree at most $2k-1$, and saturates the grid bound. This proves the stated limit. Monotonicity and $\langle|\cos d\phi|\rangle=2/\pi$ give the limit for diverging $x$.

## What transfers, and what breaks

All the input laws have the same exact-angle total variation $2/\pi$ for every $d$. Yet at fixed $B$ the high-order gap vanishes, while a first-order modulation admits a positive gap at any $B>0$ by spending a sufficiently small part on a single quadrature. Even fixing $d$ and $B=d/4$, a norm-one derivative budget per unit time allows $Z\cos(d\phi)/d$ if the harmonic restriction is dropped. Its gap $J_1(1/2)$ in the [control comparison](TEST.md) stays positive. A second failure occurs if the angle refreshes after each pulse. Conditional on the earlier estimate the last draw then has the original law, so the error in the corrected pulse need no longer concentrate. The hidden variable's lifetime and the harmonics of its physical coupling both matter.

| Comparison | Mechanism and limits |
|---|---|
| [Two lengths](../horizon-information/records/LOCAL.md), [G39](../../papers/gravity/gravity-39/README.md) | Coverage removes exact cancellations in translated conserved ramps and in the restricted chiral entropy experiment. The latter gives point error of order $N^{-1}+\epsilon^{1/3}$ on the recoverable set. Here even one nonzero pulse budget can see every order in principle. The difficulty is suppression rather than exact invisibility. |
| [G40](../../papers/gravity/gravity-40/README.md), [TRANSFER](../finite-ads/TRANSFER.md) | For radial trial metrics in four bulk dimensions, third-order integration gives a fourth-root tolerance cost at unit regularity. The order of integration enters before minimax recovery. The sensor uses a contour bound for a binary target and a physical interaction budget. It supplies no conversion of entropy errors into seconds. |
| [D163](../detector-threshold/SHARED163.md), [D167](../detector-threshold/SIGN163.md) | Shared tilted views of a single sprinkling recover linear contrast on the specified profiles, giving quadratic versus fourth-power sample costs in inverse amplitude. The original five shared readings retain a common reversal. The 2,402-reading design does not certify a useful two-scalar margin. Persistence alone therefore cannot predict the gain. |
| [Bell storage](../observer-budgets/ENDPOINT-CHECK.md), [noisy counts](../horizon-information/records/BELL.md) | Bob's one-pass coherent carry limits evidence against locality. With Gaussian count noise $c n^{1/4}$, the corrected small-block obstruction requires sublinear largest block and effects positive under partial transposition across each union of blocks. The sensor admits arbitrary quantum memory and has a fixed binary rival. Neither Bell cost follows by substituting a memory size for $B$. |

**Open.** Can one optimise the limiting gap at $2B=d-Ld^{1/3}$ over all admissible controls, including coherent use of the coarse estimate? Does a specified finite switching rate preserve the transition when the full control and readout time are charged? A gap achieved by a free phase register cannot settle that physical question. The results here concern a calibrated sensing model. They imply no loss of microscopic coherence, collapse or geometric response.
