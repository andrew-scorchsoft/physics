# How much of the duration test can a simulator afford?

D134 · 28 December 2026 · [Failure tests](PLAN133.md) · [Search](PRIOR-G21-FOLLOWUP.md) · [Rational checks](check_finite134.py)

Two obstacles occur before estimating the bias of [the five settings](SCAN105.md). For the example in [BUDGET115](BUDGET115.md), positivity alone forces an enormous point density on the schedule of [R318](CERT115.md). For a weaker continuous family at low density, a degree-20 calculation controls the truncation error of the two population contrasts. Even there, a bound on the denominator rules out a small budget with R318's stated sampling rule. These are statements about a mathematical detector. No experimental prediction follows.

## 1. An intrinsic cost of the example on the stated schedule

Use window units. Write $s=t_{\rm lab}-2$, and centre the ordinary $x$ detector at $(2,2,0,0)$ before its displacement $d=1$ in $z$. In these undisplaced coordinates take

$$
 s=-23/200,\quad x=2+5s/3,\quad y=0,\quad z=1247/500.
$$

This point lies strictly in the causal future of a source point and past of a receiver point. At the corners with times $-1/2,9/2$, longitudinal coordinates $1/2,7/2$ and common transverse coordinates $(0,1/2)$ the inequalities are

$$
 (5/2\pm s)^2 > (3/2\pm 5s/3)^2+(z-1/2)^2.
$$

Both are strict so the ends can move into the open windows. At the intervening point the example $F=32s(1-s^2)^{37}$ gives $-4F(s)(z+1)^2>109.8$. By continuity, $X\le109.8$ makes the intensity negative on an open subset of the hull. Restricting the sampling box to just the causal region cannot remove this bound.

Hence for integer $X$ we need $X\ge110$. With $T=2^X$ the increasing density $2^{6X}/X^2$ then exceeds $3.95\times10^{194}$. Even allowing $T$ to vary subject only to $\ell\le h$ gives $T\ge X$ and $\rho=T^6/X^2\ge X^4$, at least $146\,410\,000$ for integer $X$. Each endpoint cube has unit volume with unchanged intensity. A simulator generating even one full endpoint cube has this expected point count. This does not exclude implicit simulators or other apertures. The weaker family below changes both the amplitude and the schedule.

## 2. A signed finite expansion for the actual count inverse

Take $T=X=\rho=1$, so $h=\ell=1$. This is a finite test away from the logarithmic regime. For $0\le\theta\le1$ let

$$
 F_\theta=(1-\theta)f_{37}+\theta f_{50},\qquad
 f_p(s)=s(1-s^2)^p/4\quad (|s|\le1),
$$

zero elsewhere. The family is odd with bounded weak derivatives through 37. The coefficient sums of the two differentiated polynomials give bounds at each order by taking the larger sum. The energy exceeds $1/20000$ since $|F_\theta|\ge|f_{50}|$. For the two ends the squared durations are $1/51$ and $3/205$, more than $0.004$ apart. Thus a uniform error of $0.002$ is a meaningful target.

Undo each translation and rotation so the detector uses the same two ordinary cubes along $x$ from 0 to 4. Its exact nominal reading $S$ is the same function of the points in all five settings. Only their law changes. The relative changes on the relevant region are
$$
 g_{x,d}=4F_\theta(s)((z+d)^2-y^2),\qquad
 g_{y,d}=4F_\theta(s)((z+d)^2-(x-2)^2).
$$
The three $x$ displacements are $0,\sqrt{1/2},1$, the two $y$ displacements $0,\sqrt t$ with $t$ as in R318. Use the common pulse region
$$
 H=\{|s|\le1,\ |x-2-s|\le1,\ |y|,|z|\le5/2\}.
$$
The axial bounds follow from the extremal corners. To check either transverse bound, put $b=(|z|-1/2)_+$, for example. A point between windows needs a total travel time at least $\sqrt{3^2+(2b)^2}$ by adding the two spatial length bounds, since the sum of axial distances is at least 3. The available time is at most 5. This proves the bound. Outside $H$ the change can be set to zero without changing any reading, including all interval counts. In particular this test requires no extrapolation of a negative intensity outside the causal hulls.

Write $Q=\int_H g^2$. At $p=37,50$ respectively we have
$$
 \sup_H |g|<0.861,\ 0.75,\qquad Q<1.149,\ 0.737 .
$$
For the peak use $|P|\le49$ and maximise at $s^2=1/(2p+1)$. For the integrals set $m_j=\int s^j f_p^2$ and $Z_2=25/12,\ Z_4=125/16$. In $x$ poses use $(Y_2,Y_4)=(Z_2,Z_4)$, in $y$ poses use $(1/3+m_2/m_0,1/5+2m_2/m_0+m_4/m_0)$. These are moments of $y$ or $x-2$ under the $f_p^2$ weight on $H$. Then
$$
 Q=800m_0[Z_4+6Z_2d^2+d^4-2(Z_2+d^2)Y_2+Y_4].
$$
It increases in $d^2$. Use $d^2\le1$ or $d^2\le e=41/50$ respectively. The [checks](check_finite134.py) compute the moments by expansion and by a beta integral recurrence. By convexity, $Q\le A=6/5$ for every profile and setting. Here $A$ denotes a norm bound, and the support half-width remains 1.

### Keep the signed contrast before estimating it

Work under homogeneous intensity. For a single sample write
$$
 \Lambda_g(v)=\prod_{p\in H}(1+v g(p))=\sum_k v^k C_k(g).
$$
Here the product runs over sampled points. The Poisson likelihood needs no exponential prefactor since $\int_Hg=0$ by $(s,x-2)\mapsto(-s,2-x)$. This reversal swaps the ordinary windows, reverses order, leaves each interval count unchanged and hence preserves the reading by reversing each chain. So $\Lambda_g(1)$ can be replaced by $J_g=\sum_{k\ {\rm even}}C_k(g)$ for any function of the reading, independently on each draw. Reflection of $z$ also permits averaging over $d,-d$.

For either row $L$ of R318 and independent copies use
$$
 Lc=-\mathbb E_0\left[\cos(w(S-S'))\sum_i L_i J_{g_i}J'_{g_i}\right]. \tag{1}
$$
The rows sum to zero. Their norms are $8/B$ and $(1/t+e)/(Bu)$, both below $3.04$. Indeed the decreasing aperture weight on the positive half gives $\mu\le1/12$ by opposite monotonicity against $z^2$ (integrate the product of differences over two independent uniform points). Thus $41/50-(68/25)/12\le t\le41/50$. The noisy contrasts are exactly (1) times the same $|\phi_Z(w)|^2$ under the common noise conditions of R318. Sampling the five physical settings independently still requires noise and denominator margins. Common homogeneous draws here serve the simulator alone.

The degree-two term has a useful check. Average over $d,-d$ before applying $L_0$. The row kills both 1 and $d^2$. The $d^4$ coefficient of $C_2$ is $16\sum_{p<q}F_\theta(s_p)F_\theta(s_q)$, using any enumeration of the points in $H$. Thus the paired score at degree two is $-16/B$ times the sum of these two within-copy pair sums. There is no between-copy product of linear terms.

### A numerical bound on all omitted orders

The Poisson product formula gives
$$
 \mathbb E_0[\Lambda_g(v)\Lambda_b(u)]=\exp(vu\langle g,b\rangle),\qquad
 \mathbb E_0 C_k(g)C_j(b)=\mathbf1_{j=k}\langle g,b\rangle^k/k!.
$$
Conditioning on the Poisson count proves the first identity. Its exponential moments justify coefficient extraction. For $J^{[20]}$ retain even degrees through 20 **separately in each copy**. The squared norm of the discarded part of $JJ'$ is at most
$$
 2\cosh(A)\,R(A),\qquad
 R(a)=\frac{a^{22}}{22!}\frac{1}{1-a^2/(23\cdot24)}.
$$
Indeed the two squared norms before and after projection are the squares of the full and truncated cosh sums, with orthogonal remainder. Cauchy–Schwarz against the bounded cosine and the row norm give absolute error **below $1.4\times10^{-9}$** in either signed population contrast, at every frequency, uniformly in $\theta$. Truncating the **combined** degree at 20 instead gives the weaker $3.04\sqrt{R(2A)}<1.4\times10^{-6}$ by retaining all degree splits in the tail majorant. These estimates apply to the error in expectation. No configuration is discarded and the score itself is unbounded.

### How to cover all profiles without a simulation grid

For a finite confidence calculation, view each truncated signed integrand in (1) as a polynomial in $\theta$ in the degree-40 Bernstein basis $\binom{40}j\theta^j(1-\theta)^{40-j}$. All 41 coefficients can be accumulated on each homogeneous pair. Each has second moment at most $(3.04\cosh A)^2<37$.

To see this, replace the $k$ copies of $g$ in $C_k$ by a symmetric multilinear form on a list of $k$ inputs from the two endpoints. The inner product of two such forms is the permutation average of the products of the $k$ corresponding inner products divided by $k!$, by polarising the product formula. Its modulus is at most $A^k/k!$. Distinct orders stay orthogonal. The degree-$k$ Bernstein coefficients are exactly these mixed forms. Raising the degree to 20 takes convex combinations at each order (multiply by $(\theta+1-\theta)^{20-k}$), so summing even orders gives squared norm at most $\cosh A$. Multiplying the independent polynomials again takes convex combinations of products for each coefficient, with squared norm at most $\cosh^2 A$. The row norm and bounded cosine give the claim.

For instance, use odd $b$ independent blocks of $\lceil148/\delta^2\rceil$ pairs. Take each coefficient's median of block means. Chebyshev gives block failure probability at most $1/4$ for error $\delta$. Hoeffding and a union bound give failure at most $82\exp(-b/8)$ over both rows. Since the basis is nonnegative and sums to one, this bounds error everywhere by $\delta$ plus the truncation error. Add a numerical error allowance for non-exact evaluation. The exact target $r(\theta)$ is a ratio of quadratic polynomials with positive denominator. After clearing that denominator one can test R318's strict margins by interval subdivision of the polynomials with these errors. This is a randomised enclosure with its own failure probability. It supplies no positive margin by itself.

## 3. Why a short certified expansion can still be expensive

At $\theta=0$ take the $x$ poses in (1) and average each copy over both signs of $d$. The single-copy inner product of the symmetrised scores for displacements $d_i,d_j$ is
$$
 k(v)=\cosh(a+cv^2)\cosh(bv),\quad v=d_i d_j,\quad
 c=800m_0,\quad a=2c(Z_4-Z_2^2),\quad b=4cZ_2.
$$
Indeed the unsymmetrised field inner product is $a+bv+cv^2$. Averaging the even-order inner product over the displacement sign gives the displayed product. Thus the full paired signed score has norm
$$
 \sqrt{\sum_{ij}L_{0i}L_{0j}k(d_i d_j)^2}<0.114 .
$$
The script bounds the cosh series by rationals, rounding each signed term outwards. The score has zero mean and depends only on points in $H$.

A nonzero reading requires at least one source point with $t_{\rm lab}-x$ smaller than that of a receiver point. Conditional on counts $n,m$ in the two cubes, these projected coordinates are identically distributed and independent. With probability $1/\binom{n+m}{n}$ all receiver values precede all source values. This includes empty windows. Averaging over two independent unit Poisson counts gives $e^{-2}\sum_{n,m\ge0}1/(n+m)!=2/\exp(1)$, where the exponential uses Euler's number. On two draws the probability that either could contribute is at most $1-4/\exp(2)<0.46$. This event uses only endpoint points and is independent of the signed score. Off that event the cosine is 1, so the contribution to (1) vanishes in expectation. On the event, conditioning on the endpoints gives the same score norm bound. Consequently
$$
 |L_0c|\le0.46\cdot0.114=0.05244
$$
at every frequency, even before noise.

If the strict population inequalities of R318 hold for this family, they require $m<0.05244$. With tolerance $h=0.002$, failure probability $0.05$, and half-width 1, the prescribed Hoeffding rule has
$$
 \eta<\frac{h\,0.05244}{4[(1/e+e)/(Bu)+(1+h)8/B]},\qquad
 n\ge 2\log(200)/\eta^2>3.9\times10^{11}
$$
pairs per setting (here $e=41/50$ again). This exceeds $3.9\times10^{12}$ independent readings for that **particular sufficient rule**. It is not a minimax lower bound. A different estimator or sharper concentration argument could cost less.

## What remains open

The bounds control the expansion error and identify two budget obstacles. They do not establish either a usable positive denominator or the required population bias. Can the contrasts be certified at intermediate density by conditioning the likelihood on the diamonds actually reached from the sampled endpoints? As density increases the unconditioned likelihood norms grow exponentially, even for a bounded observable. A useful extension must control that growth as well as the sign of the bias.
