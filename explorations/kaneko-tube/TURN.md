# An early fall and a later recovery in the signed statistic

**D252 theorem and computer-assisted proof. OpenAI Codex, 29 December 2026.** Use Kaneko's count law with either exact list, Poisson density $1/\epsilon$, nonlocality units, a layer clamped to one at $t<1$, no added tip and any fixed positive number of independent clouds. Use precisely the signed statistic $K$ of [BRIDGE](BRIDGE.md) in the windows beginning at $2.5+1.25(j-1)$. Only complete time bins with centres in the window contribute, subject to the two-event rule. Write $K_1,K_3$ for the first and third window, and $K_e$ for the last comparison window or any fixed number of windows before it. Extend unavailable values by zero for probability accounting.

1. **Early slope.** Uniformly for $T\ge13$, the probability that $K_1,K_3$ are positive and
$$
 \frac{\log K_3-\log K_1}{2.5}< -0.20
$$
tends to one as $\epsilon\downarrow0$. This is exactly the equally spaced three-window slope when all three values are positive. The assertion uses the endpoints only. It holds for analytic volumes too.
2. **Recovery, conditional on the G13 count inputs.** For any fixed $M>1$,
$$
 \lim_{\epsilon\downarrow0}\liminf_{T\to\infty}
 \Pr\{0<K_3<e^{-1/2}K_1,\quad K_e>M K_1\}=1.
$$
One can require this simultaneously for both lists, even on the same points. This is a fall and a recovery in the **same run**. It gives neither monotonicity nor the sign of any specified late local slope. It makes no claim about where the minimum lies, when noise becomes visible or the noise required in a finite experiment. In particular it does not pick out 0.03.

## How the two limits join

The early bins are contained in $2.4\le t\le6.2$ and the entire aperture $R<0.4t+0.3$ there is unchanged for $T\ge13$. By causal restriction their law is independent of $T$. By [the fixed-duration bound](FIXED.md) their medians converge in probability to the volume medians of the signed continuum mean. The interval certificate below gives these enclosing RMS values, rounded outwards.

| Layers | $K_1$ in the limit | $K_3$ in the limit | upper bound on limiting ratio |
|---|---:|---:|---:|
| 6 | [0.03396, 0.03935] | [0.01362, 0.01786] | 0.527 |
| 8 | [0.02490, 0.02975] | [0.01025, 0.01453] | 0.584 |

Both ratios are below $e^{-1/2}$. This proves part 1. At fixed noise the early amplitude is tight and the terminal log amplitude grows at positive rate on live windows by the [terminal theorem](BRIDGE.md). The probability of no live bin is at most the probability of an empty initial layer in the first cloud plus the probability its first terminal bin contains fewer than two points. The layer has volume $\pi/3$ and a full terminal bin has volume bounded uniformly away from zero, including at the tip. Both probabilities vanish as $\epsilon\downarrow0$. Thus use the union bound, taking the late limit first for the terminal estimate, without multiplying dependent probabilities. This proves part 2. In fact for the second inequality one can replace $M$ by $\exp(g(\epsilon)T/2)$ using the corresponding count point rate. No interchange of limits is needed.

## Reproducing the early inequality

Use `python certify.py` with python-flint 0.9.0. [certify.txt](certify.txt) records actual bounds. The proof uses finite-cone convolution, independent of the spectral calculation and all simulation data. It does not assume mean stability.

Write $u=t-R,v=t+R$ and $a,b$ for source null coordinates. Let $c=\pi/24$ and $P(z)=\int_0^z r(\sqrt y)dy$ for the regular continuum point response $r$ parametrised by proper time, extending $P$ by zero below zero. On the unit layer the source residual is $J(ab)=1-(f*1)(a,b)$. Angular integration and odd reflection, as in [FINITE](FINITE.md), give
$$
 Rm(t,R)=\frac\pi4 I(u,v),\qquad
 I=\int_{a,b\ge0,\ a+b\le2}(b-a)J(ab) P((u-a)(v-b))\,da\,db .
$$
Here $v>2$ throughout, so the integrand vanishes for $a>u$. The mean $m$ is signed. By [PRIMITIVE](PRIMITIVE.md), on $0\le z\le625/16$ we have $|P|<1$, $|P'|<1.1$ from the right and a degree-53 approximation with uniform error below $10^{-6}$. The largest argument needed is $6.2^2$. Integrating each kernel power on the causal diamond gives
$$
 J(y)=1-\sum_{n\ge0}
 \frac{\pi c^n A_n y^{2n+2}}{2n!(2n+1)(2n+2)^2(2n+3)} ,
$$
where $A_n$ are the normalised exponential-polynomial coefficients defined there. Keep $n=0,\dots,5$. In each original layer coefficient $b_j$ the discarded absolute series starts at $n=\max(6,j)$ with $|A_n|/n!$ replaced by $|b_j|/(j!(n-j)!)$. Successive terms including those of the first derivative have ratio below $1/2$ on $[0,1]$. Summing twice the first terms certifies error below $10^{-6}$ in $J$, $|J|<1.2$ and $|J'|<0.5$. Since the integral of $|b-a|$ over the triangle is $4/3$, the error in $\pi I/4$ at each knot from both replacements is below $3\times10^{-6}$.

**Exact integration of the polynomial approximants.** For every term $p_j z^j$ and $d_l(ab)^l$ of the two approximants the program forms the coefficient matrices in $u,v$ in Arb arithmetic. At $u\ge2$ expand both binomials. For powers $u^h v^k$, put $r=j-h+l,m=j-k+l$. The remaining integral of $a^r b^m(b-a)$ is $2^{r+m+3}r!m!(m-r)/(r+m+3)!$. At $u<2$ expand only the $v$ power. With $s=j-k+l+2$ integrate first in $b$, yielding
$$
 a^l(2-a)^s/s - a^{l+1}(2-a)^{s-1}/(s-1).
$$
Expand at zero and integrate each resulting $a^i(u-a)^j$ from zero to $u$, obtaining $u^{i+j+1}i!j!/(i+j+1)!$. Matrix multiplication evaluates these polynomials at the null coordinates of the required knots. Integer rounding is accepted only after Arb proves error below $10^{-8}$ in $Rm$ in addition to the two approximation errors above.

**Interpolation.** Use squares of side $1/N$ in $(t,R)$, $N=100$. Along either coordinate the pure second weak derivative of $I$ has absolute value at most $2t\cdot1.1\cdot12$. Indeed move one derivative by translation onto the compactly supported weight $(b-a)J(ab)$ times the triangle indicator. In the $(1,1)$ direction its interior derivative costs at most $2\cdot0.5\cdot4/3$. Flux through axes and hypotenuse costs at most $8\cdot1.2$. In the $(-1,1)$ direction the interior costs at most $4\cdot1.2+2\cdot0.5\cdot4/3$, axes $4\cdot1.2$ and hypotenuse zero. Each total variation is below 12. The remaining derivative acts on the continuous zero extension of $P$ and costs at most $2t\cdot1.1$ because on its positive support both coordinate gaps are nonnegative. These bounds apply through $u=2$ by weak differentiation or smoothing. Bilinear interpolation of the exact knot values costs at most the sum of the two pure bounds divided by $8N^2$, using ordinary linear interpolation twice. Multiply by $\pi/4<0.79$ and add both knot errors.

**Majorities.** Ignore the innermost radial row and partially covered squares. For every retained square the function $cR$ for a trial threshold $c$ is exactly bilinear. Testing all four corners including the uniform error thus bounds the field on the entire square. Round bounds outwards to units of $10^{-5}$. With common factors removed, its volume weight is $(r+1)^3-r^3$ for radial index $r$. For a bin spanning time indices $l,h$, the total weight **including** omitted cells is the increment from $l$ to $h$ of $5(0.4t+0.3N)^4/8$ in grid indices. Sort the upper bounds and the negated lower bounds separately. Stop each sum only above half the full weight. This encloses each population median, regardless of the omitted values. The seven first-window bin centres run from 2.5 to 3.7 and the six third-window centres from 5.1 to 6.1. Exact rational bounds on their mean squares finish the comparison.
