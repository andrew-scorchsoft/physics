# How much continuous rotation can save beyond a finite grid

D77 · 27 December 2026 · Computer-assisted bounds

Keep the [primary quartic experiment](ANGLE_SAMPLES.md), $R=4$, $T=1$, $L=2$. Let $V_N$ denote the population variance of the mean of $N$ equally spaced readings on $[0,\pi)$ and $V_\infty$ that of the continuous mean. We obtain

$$
\begin{aligned}
 0\le V_2-V_4 &< 6.45\times10^{-10},\\
 0\le V_4-V_\infty &< 4.04\times10^{-12},\\
 0\le V_8-V_\infty &< 1.22\times10^{-15},\\
 0\le V_{16}-V_\infty &< 1.35\times10^{-19},\\
 V_1 &>6.18\times10^{-11}.
\end{aligned}
$$

Even without sample estimates, going from eight angles to continuous rotation saves **less than 0.002 percentage points** of single-orientation variance. The bounds include rare counts and arbitrary signed readings. The first inequality is too loose to settle what fraction two angles capture. None decides the predeclared 10% test for $1-V_8/V_1$.

## 1. Working with the angular harmonics

Write $S(\phi)$ for a reading and $s_k$ for its Fourier coefficients in $e^{2ik\phi}$. By rotational invariance we can give the grid an independent uniform phase. Conditional on the point configuration the mean over phase is $s_0$, and Parseval gives

$$
 V_N-V_\infty=\mathbb E\sum_{k\ne0,\ N\mid k}|s_k|^2 .
$$

All means agree exactly. The readings are smooth in phase and square integrable by the finite Poisson exponential moments on the common causal hull. For $2\to4$ retain the indices congruent to two modulo four. Majorise each required indicator on integer frequencies by

$$
 P_N(k^2)=\prod_{r\in A_N}\frac{k^2-r^2}{N^2-r^2},
\qquad
 A_2=\{0,1,3,4\},\quad A_4=\{0,1,2,3,6,7\},\quad
 A_8=A_{16}=\{0,1,2,3,4,5\}.
$$

The polynomials are nonnegative there, have value one at $N$, and increase above their largest root in $|k|$. At the next required frequency each already exceeds one. In particular $P_2$ vanishes at four and only bounds the indicated increment.

For endpoints $p,q$ let $a_k(p,q)$ be the Fourier coefficient of the product of their two rotating pulses. With the [count weights](../smearing-limit/PROOF.md) $U(n)=U_{1/4}(n)$ let $G$ sum products of edge weights over all chains from $p$ to $q$. It is zero for non-timelike pairs. Then $s_k=(\kappa/4)\sum_{p,q}a_k G$. Cauchy–Schwarz bounds the squared sum by the number of possible endpoint pairs times the sum of squares. Insert the selected pair by Mecke's formula, cancelling $1/16$ by intensity squared.

For each window use its union over all angles. With $s=y^2+z^2$, the smallest transverse penalty is $4s^2$ up to $s=1/8$, then $s-1/16$ (minimise $s-v+4v^2$ over $0\le v\le s$). Its union volume is
$\pi^2(1/32-4/(3\cdot8^3)+9/512)$, giving mean count below $1.83$. Condition on the $n$ points inside the selected diamond, including their locations. All remaining counts outside are independent between the two windows. If $a,b$ of the $n$ fall in the respective windows, the conditional mean number of endpoint pairs is at most
$(2.83+a)(2.83+b)\le(2.83+n/2)^2$. The value of $G$ is fixed by those interior points.

## 2. Controlling all diamond counts

At fixed $n$ the interior points are independent uniform in the diamond. The law of the inverse $G_n$ depends only on $n$ by Lorentz symmetry and scaling. Write $m_n=\mathbb E G_n$ and $g_n\ge\mathbb E G_n^2$. Start with $m_0=U(0)$, $g_0=U(0)^2$. A uniformly selected interior vertex has $a$ predecessors and $b$ successors in the diamond. The subdiamond before it, given those counts and this vertex, has $a$ uniform points. Splitting a path at its last interior vertex gives the following recurrence. For the square, retain the direct term and its cross term exactly, then use Cauchy–Schwarz for the $n$ last-vertex terms.

$$
 m_n=U(n)+n\,\mathbb E[m_a U(b)],\qquad
 g_n=2U(n)m_n-U(n)^2+n^2\,\mathbb E[g_a U(b)^2].
$$

Given the vertex, the other $n-1$ counts are multinomial with probabilities $X,Y,1-X-Y$ for the two subdiamond fractions and the remainder. The [cone convolution identity](SEPARATION.md) gives
$\mathbb E[X^aY^b]=12w_a w_b/w_{1+a+b}$, $w_j=(2j)!(2j+1)!$. Multiply successively by $1-X-Y$ by subtracting the two shifted tables from the previous one. The script uses common denominator $w_{159}$ and integer numerators for those integrals. Through $n=159$ it verifies, with falling factorials,
$$
 (2.83+n/2)^2 g_n
 < 0.52+0.44n+0.063(n)_3+0.00029(n)_4+0.0000084(n)_6+1.31\,\mathbf1_{n=1}.
$$

Write $D=\Delta(t-x)$, $E=\Delta(t+x)$ for the differences of local endpoint coordinates. Dropping transverse distances on timelike pairs gives $D>0$ and a Poisson mean $\mu\le Z=(\pi/6)D^2(8+E)^2<70$. Indeed $D^2+E^2\le2$ and $D(8+E)\le\sqrt2(8+|E|-2E^2)\le\sqrt2(8+1/8)$.

For higher counts put $u=0.515$. We have $|U(n)|<u$ by direct checks through 159 and then $14\Pr(\mathrm{Bin}(160,1/4)\le5)$ by monotonicity. The expected sum of weights $t^j$ over chains of $j$ internal vertices is
$$
 C_n(t)=\sum_{j=0}^n (n)_j(12t)^j/w_j
 \le \exp(4(tn)^{1/4}).
$$
The equality follows by repeated cone convolution, and $w_j/w_{j-1}\ge12j^4$ gives the bound by retaining equal indices in four exponential series. In a pair of paths, select the first path, a subset of its vertices shared with the second, and a chain of unselected points. Drop the compatibility conditions between these last two choices. Conditional on any fixed set of labels forming the first chain, the unselected labels remain independent uniform. Therefore
$\mathbb E G_n^2\le u^2 C_n(u(1+u))C_n(u)\le e^{8n^{1/4}}$.
From $n=160$ the terms $e^{-70}70^n(3+n/2)^2 e^{8n^{1/4}}/n!$ have successive ratio below $1/2$ by concavity of the fourth root. Twice the first is below $0.001$. This covers the tail uniformly since each Poisson mass is increasing up to mean 70 in this range.

Take Poisson expectations, using $\Pr(n=1)\le1/e$. An upper bound for the variance difference is now
$$
 \kappa^2\int_{D>0} B(Z)\sum_k P_N(k^2)|a_k(p,q)|^2\,dp\,dq,
 \qquad
 B(Z)=1.01+0.44Z+0.063Z^3+0.00029Z^4+0.0000084Z^6 .
$$
Here the integration includes non-timelike pairs. Nonnegativity is needed only for the complete polynomial on integer frequencies.

## 3. Evaluating the moments

Under these weights both transverse azimuths integrate independently. Consequently the squared Fourier coefficients of the product integrate as a convolution of the two squared spectra, since the cross terms have nonzero azimuthal frequency. For one endpoint, Parseval turns the $2m$th frequency moment into the squared norm of $2^{-m}(z\partial_y-y\partial_z)^m f$ with
$$
 d=1/4-t^2-x^2-y^2-4z^4,\qquad u=-\log d,\qquad f=e^{-u^2}
$$
on the support. The factors $(t-x)^{2j}(t+x)^{2k}$ are independent of azimuth. For the product, expand the even moments of frequency sum, $D$ and $E$ by the binomial theorem. Odd moments vanish separately by the reality of the pulse and reflection of either local null coordinate. Restricting to $D>0$ halves each even integral. The function `weighted(m,j)` evaluates the resulting integral with weights $k_{\rm freq}^{2m}Z^j$.

For clarity, each term in the differentiated square, apart from $4^{-m}$, is a coefficient times $y^{2a}z^{2b}d^{-i}u^l e^{-2u^2}$. Both exponents are even by parity. Put $h=2(j+k+a)+b$, $\alpha=7/4+h/2$. The integral including the two local null powers above is
$$
\frac{2^{j+k-b-3/2}\Gamma(j+1/2)\Gamma(k+1/2)\Gamma(a+1/2)\Gamma(b/2+1/4)}
 {\Gamma(\alpha)}
 \int_0^{1/4}(1/4-d)^{\alpha-1}d^{-i}u^l e^{-2u^2}\,dd.
$$
This is the simplex integral in $(t-x)^2/2,(t+x)^2/2,y^2,4z^4$. Expand the integer part $\lfloor h/2\rfloor$ of the additional power, leaving exponent $\beta=3/4$ or $5/4$. The remaining integrals use $-15\le i\le12$, $0\le l\le12$.

Substitute $u=\log 4+v^4$. Up to $v=2$ use four equal panels of 256-point Gauss–Legendre quadrature. The integrand is
$4v^3(1/4-e^{-u})^\beta u^l e^{-2u^2+(i-1)u}$.
On each Bernstein ellipse of parameter two, $|\Re v|\le2.0625$, $|\Im v|\le0.1875$. The fourth-order zero at zero is removable after taking this power by extracting $v^{4\beta}$. All other zeros satisfy $v^4=2\pi i n$ with nonzero integer $n$, outside these ellipses. Use the analytic branch agreeing on the positive real line. The bounds $\Re u>1$, $|\Im u|<7$, $|u|<22$ follow by expanding the fourth power. Thus the modulus is below $10^{71}$ (the real exponent is below $121/8+98$). The geometric Chebyshev tail and exactness through degree 511 bound the error per standard panel by $16\cdot10^{71}2^{-512}$, before multiplying by its half-width. For $u\ge17$ the remaining integrand in $u$ is bounded by $u^{12}e^{-2u^2+11u}$, decreasing at logarithmic rate above 50. Inflating each base integral by $10^{-42}$ covers both errors before taking linear combinations.

## 4. A deterministic lower bound for the denominator

At one orientation write $X=(t-x)/\sqrt2$, $Y=(t+x)/\sqrt2$ in each window. Consider one timelike pulse pair $p,q$ with $|X|\le1/4$ and $s=Y^2+y^2+4z^4\le1/16$ at each end. Require all other active source points to have $X>\max(0,X_q)$, and all other active receiver points to have $X<\min(0,X_p)$. This leaves exactly one contributing endpoint pair since timelike connections require $X$ to increase. Let $B_0$ be the volume of one unrotated support, with $8B_0<3.14$ by the [beta integral](ANGLE_SAMPLES.md). Write $F(x)$ for its volume above $X=\max(0,x)$. The cost of the exclusions after inserting $p,q$ is $\exp[-8B_0+4F(X_q)+4F(-X_p)]$.

The allowed active parts lie outside the diamond. The remaining interior count has mean $\lambda$ equal to four times the diamond volume outside both supports. In particular $c\mu\le\lambda\le\mu$ with
$$
 c=1-6\left(\frac{1+\sqrt2/4}{8-\sqrt2/2}\right)^2.
$$
Indeed the normalised $t+x$ coordinate in a uniform diamond has density $6r(1-r)$ on $[0,1]$ as in [SEPARATION](SEPARATION.md). This holds in any null direction since boosting to rest changes the null functional only by scale and rotation. Each window cuts at most $1+\sqrt2/4$ off its end of the $t+x$ range, whose length is at least $8-\sqrt2/2$.

Keep just counts zero and one, for which $G$ is $U(0)$ and $U(1)+U(0)^2$ respectively. Their weighted square about any common centre is at least their squared difference times $e^{-\lambda}\lambda/(1+\lambda)$ by completing the square. This applies in particular to the actual mean after multiplying by the endpoint factors. Thus Mecke insertion gives the lower integral
$$
 \kappa^2[U(0)-U(1)-U(0)^2]^2 e^{-3.14}
 \int f(p)^2 f(q)^2 e^{4F(X_q)+4F(-X_p)}
 \frac{e^{-\mu}c\mu}{1+c\mu}\,dp\,dq
$$
over the specified timelike pairs. There is no multiplicity, even if an unrestricted configuration has many active points.

Use bins of width $1/128$ in $X$ and $1/(16\cdot128)$ in $s$. At fixed $X$ the volume through $s$ is $8\pi s^{5/4}/(5\sqrt2)$ by transverse integration. Lower-bound the pulse at largest $|X|$ and $s$ in the bin. Bound $F$ below at the upper bin edge by right-endpoint sums of the same volume formula with $s=1/4-X^2$. For a positive bin difference $j$, bound the squared proper time between
$$
 (8-\sqrt2/2)\sqrt2(j-1)/128-1/2,\qquad
 (8+\sqrt2/2)\sqrt2(j+1)/128 .
$$
In fact $y^2+z^2\le1/8$ at either end by maximising $s-4z^4+z^2$. Drop bins with nonpositive lower endpoint. On at least half the transverse reflections the dot product of the two transverse vectors is nonnegative, improving the lower endpoint by $1/4$. These reflections preserve all bin weights. For each of the two bounds multiply the squared endpoints by $\pi/6$ to enclose $\mu$. Take the lesser endpoint value of $e^{-\mu}c\mu/(1+c\mu)$ by unimodality, then average the two lower bounds. This gives $V_1>6.18\times10^{-11}$.

## Replay and limitations

Run with python-flint 0.9.0 and assertions enabled. The optional comparison uses NumPy.

~~~sh
python explorations/detector-threshold/check_harmonics.py --check
~~~

The [certificate](check_harmonics.py) uses 224-bit balls. As an independent numerical check, integrate the pulse itself by an angular FFT with 256 samples and two 80-node Gauss rules in $t^2+x^2$ and $y^2+z^2$. Convolving the resulting power spectrum with itself reproduced all seven unweighted even moments through order twelve within $10^{-8}$ relative difference. Only the analytic reductions and ball calculations enter the bounds.

The remaining loss at two angles is concentrated in a different part of the argument. Cauchy–Schwarz counts other endpoint pairs without their pulse sizes, and the last-vertex recurrence discards cancellations between different paths. To establish the population share captured by two angles one could instead estimate the nonnegative $2\to4$ increment with a tail guarantee and use the bound above for all higher grids.
