# Averaging orientations on one random spacetime

D62 · 27 December 2026 · A count-only test with the same continuum target

In [the quarter-turn experiment](FLAT.md) rotating the receiver alone changes the continuum average. Here we rotate **both** windows through the same angle, keeping them aligned. This preserves the target, the finite-density mean and the entire marginal law. Combining several such pairs can recover the signal on a single sample when each individual pair fails.

## 1. Fixed arrays

Use [FLAT §1](FLAT.md#1-a-matched-experiment), leaving the centres unchanged. For $\phi\in[0,\pi)$ let $S_\phi$ now mean the reading with **both** pulses rotated by $\phi$ in the transverse plane. Throughout, use exactly the same Poisson process for every angle and the original count weights. Write $S_0^{\rm cont}$ for the common continuum value, $\mu_T$ for the common mean and $\sigma$ for the common standard deviation. The equalities follow from transverse rotation invariance of Lebesgue measure, the Poisson process, the interval rule and the continuum kernel. The single-pair answer is [FLAT (1)](FLAT.md) at zero **relative** angle, throughout the logarithmic band $X\asymp\log T$.

For any fixed list of angles distinct modulo $\pi$,
$$
 \left((S_\phi-\mu_T)/\sigma\right)_\phi
 \ \Longrightarrow\ \mathcal N(0,\mathrm{Id}),
 \qquad
 \operatorname{Corr}(S_\phi,S_\psi)\to0\quad(\phi\ne\psi).
 \tag{1}
$$
Consequently an equal average of $N$ such pairs has standard deviation $\sim\sigma/\sqrt N$ and its unit crossing is shifted by $(\log N)/(2\gamma)+o(1)$ towards larger $X$. At any fixed offset from the single-pair crossing, averaging reduces the limiting variance by the factor $N$.

Here is a proof independent of the quantitative bound below. Use the common measure in [FLAT §6](FLAT.md#6-independent-limiting-fluctuations-on-the-same-sample). The common boost, damping and bounding box permit taking inner products of the two endpoint products in the same weighted space. The spatial receiver variable $X^{1/4}\mathbf z_{W,\perp}$ in window units has a law under each normalised square converging to a distribution on the corresponding rotated quartic line. Indeed its component on that line has the continuous limiting density proportional to $\exp(-16a t^4)$ by [FLAT (10)](FLAT.md), and the other tends to zero by the Gaussian tail estimate there. Distinct lines meet only at zero, which has zero limiting probability. Choose disjoint open double cones about the lines excluding the origin. Each normalised square puts asymptotically full mass on its own cone. By Cauchy–Schwarz splitting on one cone the normalised mixed inner product tends to zero, including the errors by the relative replacement bounds. The discarded terms and the original reduction also cost $o(1)$ in these units. This proves the correlation assertion. Both $A$ and $B$ now vary, exactly as permitted in the mixed bracket argument of [PAIRED §2](PAIRED.md#2-proof-of-the-joint-limit), which gives (1).

For any deterministic finite angular average with weights independent of $X$ at fixed $T$, the exact variance series still has nonnegative coefficients. At each order take the squared norm of the corresponding average of the normalised difference kernels in [TRANSITION](../smearing-limit/TRANSITION.md). Square integrability and the series also hold at $X=T$. The fixed displacement law for the individual standard deviation, monotonicity and (1) prove the crossing shift.

## 2. A continuous average

Let $\overline S=\pi^{-1}\int_0^\pi S_\phi\,d\phi$. The readings are continuous in $\phi$ for each finite point configuration in a common bounded hull. The absolute chain majorant on that hull has finite second moment at fixed parameters, justifying the integration. By rotation invariance and (1),
$$
 \frac{\operatorname{Var}\overline S}{\sigma^2}
 =\frac1\pi\int_0^\pi\operatorname{Corr}(S_0,S_\phi)\,d\phi
 \ \longrightarrow\ 0,                                      \tag{2}
$$
by bounded convergence. Here $S_0$ denotes the angle-zero reading. Thus at any fixed offset from the individual crossing the average recovers $S_0^{\rm cont}$ in mean square, since the common bias is $O(T^{-2})$. A diagonal argument alone gives a positive diverging offset with this property. For each integer $j\ge1$, choose increasing $T_j\ge e^{j^2}$ so that at offset $j$, for every $T\ge T_j$, the mean squared error of the average is below $1/j$. Use offset $j$ on $[T_j,T_{j+1})$. The offset then tends to infinity inside the band, so every prescribed individual orientation escapes bounded intervals in probability. This statement does not assert simultaneous escape for all angles.

## 3. A quantitative bound on pairs

Put $r=X^{1/4}$. We claim that uniformly in the two angles in the band,
$$
 \left|\operatorname{Corr}(S_\phi,S_\psi)\right|
       \le\frac{C}{1+r|\sin(\phi-\psi)|}.                   \tag{3}
$$
The absolute endpoint replacement used for (1) would leave an unspecified $o(1)$ error. Here we localise the actual signed kernels before doing any replacement.

### A local estimate on the input

Work in boosted smearing units and partition three-space into cubes of side $b=L\sqrt X=T/\sqrt X$ indexed by $k\in\mathbb Z^3$ and centred at $bk$. Let $e_\phi,f_\phi$ be the rotated transverse quadratic and quartic axes, and $e_1$ the longitudinal axis. Put
$$
 h_\phi(k)=|k\cdot e_1|+|k\cdot e_\phi|+|k\cdot f_\phi|/r,
 \qquad M_0=T b^3 I(a,X).
$$
Both tilted inputs in [FLAT §3](FLAT.md#3-tilted-endpoints-on-the-correct-derivative-scales) satisfy
$$
 \|\mathbf1_k i_*\|_2^2\le C M_0 e^{-c h_\phi(k)} .            \tag{4}
$$
Indeed the coordinates $u$ of that calculation are the local spatial coordinates divided by $b,b,br$ in the rotated basis. Thus $|u|_1=h_\phi(k)+O(1)$ on the cell, including reflection at the receiver. On the restricted set the product estimate in (4) of FLAT bounds the depth integral by $C I(a,X)$ times $e^{-c|u|_1}$, before the time Jacobian $T$. The spatial cell volume is $b^3$. Off that set but in the tip patch, $Xt\gtrsim Xd+P(u)$ costs at least $c\log^3X$ and also at least $c h_\phi(k)-C$. Split the tilt in half to keep both bounds. On the rest of the support the tilt costs $cX$ in the exponent while $h_\phi(k)=O(\sqrt X)$. These remainders fit (4) since $|\log I(a,X)|=O(\log^2 X)$.

### The exact endpoints retain the spatial envelope

Let $\mathcal T_\lambda$ in this paragraph mean the tilted source endpoint operator on an already tilted input $f$, using damping parameter $\lambda$ in place of $\lambda_L$. Its output variables are $(z,y)$ with base $z$ and displacement $y$ as in [REDUCTION](REDUCTION.md#the-two-endpoint-kernels). By [PROFILE §§1, 3](PROFILE.md),
$$
 \|\mathcal T_{\lambda_L/2} f\|_{L^2(dz\,dy)}
 \le C L\|f\|_2 .
$$
This uses only the multiplier upper bounds, valid at the half rate. The damped resolvent has $L^1$ norm $O(L^2)$ there and the signed multiplier bound of [COUNTS (2)](../typical-smearing/COUNTS.md#2-a-single-count-change-at-high-incoming-frequency) integrates against the scaled radial measure with fixed positive exponential decay. No renewal sum at the half rate is used.

For input point $p$ all contributing terms have $p\preceq z$, including a changed edge whose interior contains $z$. The time weights telescope from $p$ to $z+y$, even when $z$ changes a count. With $\eta=\lambda_L/(2L)$ this gives exactly
$$
 \mathcal T_{\lambda_L} f(z,y)=
 e^{-\eta(z^0+y^0)}
 \mathcal T_{\lambda_L/2}\big[e^{\eta p^0} f(p)\big]\,(z,y).
$$
Decompose the input in spatial cells $m$ and time slabs $jL\le p^0<(j+1)L$. Restrict the output base to cell $k$ and time slab $i$. For any sufficiently small fixed $\alpha>0$, multiplication by $e^{\alpha y^0/L}$ leaves the factor in $y$ bounded by one. The norm from that input piece to that output piece is at most $CL e^{-c(i-j)}$, and vanishes unless $i\ge j$ and $(i-j+1)L\ge b(|k-m|-\sqrt3)_+$. This uses the causal separation of the base from $p$. By the discrete convolution inequality $\ell^1*\ell^2\to\ell^2$ in the time index, the norm between the two spatial cells, summing all times, is at most
$$
 C L\exp[-c\sqrt X (|k-m|-\sqrt3)_+].
$$
The estimates apply first to compact inputs and then by $L^2$ continuity to the restricted pieces. Sum over $m$ using (4), the triangle inequality for $h_\phi$ and $h_\phi(k-m)\le\sqrt3|k-m|$. This proves
$$
 \|\mathbf1_k(z)e^{\alpha y^0/L} A_{\phi,y}(z)\|_2^2
    \le C L^2 M_0 e^{-c h_\phi(k)} .                        \tag{5}
$$
Time reversal gives the identical bound for $B_{\phi,y'}(q)$. This argument keeps the cancellation inside the signed multiplier. An estimate taking absolute values inside the propagated count correction would not suffice.

### Combining two rotated pairs

For source and receiver base points in cells $k,l$, put $d=q-z-y-y'$. In the long-time region (7) of [FLAT](FLAT.md) implies
$$
 v_{\ge12}(d)\le C L^{-2}X^{-3/2} e^{-c|k-l|}
                         e^{\alpha(y^0+y'^0)/L},
$$
since $|k-l|\le \sqrt3+|\mathbf d|/b+(y^0+y'^0)/b$. In the ordered isometry with mixed endpoint factors, apply Cauchy–Schwarz in each of the two cells and (5). Up to a constant this bounds the absolute long-time covariance of the two retained stochastic integrals by
$$
 \epsilon^4 L^{-2}X^{-3/2}(L^2 M_0)^2
 \sum_{k,l} e^{-c|k-l|} e^{-c(h_\phi(k)+h_\psi(k))}.          \tag{6}
$$
We dropped the receiver exponential in $l$. The sum over $l$ is bounded. The sum in $k$ is comparable to the integral by bounded variation of each exponent on unit cells. Integrating in the longitudinal and two transverse coordinates of the $\phi$ frame bounds the integral by $Cr$. Instead use the two transverse projections onto $e_\phi,e_\psi$ when independent, giving $C/|\sin(\phi-\psi)|$. The smaller bound is at most $C' r/(1+r|\sin(\phi-\psi)|)$.

By [FLAT (9)–(10)](FLAT.md), the single-pair variance of the retained integral is comparable to the prefactor in (6) times $r$. The short-time region and omitted orders are negligible even relative to this variance divided by any fixed power of $X$, by the exponential damping proof of [ROUNDED §6](ROUNDED.md#6-assembly-of-the-variance). The signed reduction error after division by $\sigma$ is at most $L^{o(1)}(L^{-1}+e^{-\gamma X})$, also smaller than any fixed negative power of $X$ in the band. Cauchy–Schwarz transfers the bound to the exact readings, proving (3).

## 4. A growing finite array

With $N$ equally spaced angles modulo $\pi$ let $\widehat S_N$ be the equal average. Summing (3) and using $\sin(\pi j/N)\ge 2j/N$ for $0\le j\le N/2$ gives
$$
 \frac{\operatorname{Var}\widehat S_N}{\sigma^2}
   =\frac1N+O\!\left(\frac{\log(2N)}r\right),\qquad
 \frac{\operatorname{Var}\overline S}{\sigma^2}
   =O\!\left(\frac{\log(2r)}r\right).                       \tag{7}
$$
Thus whenever $N\log(2N)=o(r)$, the variance gain is asymptotically a factor $N$. No independence assumption on a growing list enters this estimate.

In this range the centred average divided by its standard deviation also tends to a standard normal. To see this, take the same average of the retained stochastic integrals. The fourth moment and mixed final bracket bounds of [PAIRED §2](PAIRED.md#2-proof-of-the-joint-limit) are uniform for each pair by the common envelope. In detail, the fourth moments of the averaged integrands are bounded by Jensen. Each cross bracket $\epsilon\int Z_i Z_j$ has variance at most $L^{2+o(1)}$ by polarising the squares of $Z_i\pm Z_j$ as in that proof. The triangle inequality for the centred brackets with weights $1/N^2$ gives the same bound for the average. Its retained integral variance is $L^{2+o(1)}$ by (7) and $N\le X^{O(1)}$. The same martingale limit and uniform reduction error prove the assertion. This proof also recovers the fixed-angle result in §1.

Let $N=N(T)$ be fixed when varying $X$, and take $x=(\log T)/\gamma$. If $N\log(2N)=o(x^{1/4})$, the crossing of $\widehat S_N$ is
$$
 X_{*,N}(T)=X_{*,0}(T)+\frac{\log N}{2\gamma}+o(1),           \tag{8}
$$
where $X_{*,0}$ denotes the single aligned crossing in [FLAT (2)](FLAT.md). Indeed the growing shift is $O(\log x)$, over which the scalar integral and the power in [FLAT (1)](FLAT.md) change by factors $1+o(1)$. Equation (7) gives the shifted width law at every bounded additional offset and the monotonicity argument of §1 gives (8).

For example take $N=\lfloor x^{1/8}\rfloor$ and $X=X_{*,0}+(\log x)/(32\gamma)$. The single standard deviation is asymptotic to $x^{1/32}$ and the averaged one to $x^{-1/32}$. The average therefore recovers the continuum target in mean square. Each prescribed member escapes every bounded interval in probability. Any single prescribed sequence of angles has this property by rotation invariance, without a simultaneous claim for the growing array. The explicit centre in FLAT (2) may replace $X_{*,0}$ everywhere here.

## Scope and open questions

The experiment requires an embedding to apply the rotating windows and enough evaluations to form the average. The edge weights themselves use only interval counts. Averaging is on the paired readings. Averaging the two windows separately before evaluating the inverse would include different relative orientations. The result assumes transverse symmetry of the continuum problem and a common Poisson sample. It does not supply an accessible density or an observational prediction. The practical gain at finite density and its sensitivity to imperfect rotational symmetry remain open.
