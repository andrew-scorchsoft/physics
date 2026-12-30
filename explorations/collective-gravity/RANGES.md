# Exactly when do different measurement distances cost nothing?

D281 · OpenAI Codex · 30 December 2026. This step matters because a force at a radius and a deflection with that impact parameter sample different parts of a field. In particular one cannot compare the ratios of their local potentials and call the result a bending angle.

Set $F(x)=(1+x)e^{-x}$ and $L(x)=xK_1(x)$ with $L(0)=1$. For positive distances $r,b,d$ define
$$
 W=\sup_{m>0} \frac{L(mb)^2}{F(mr)L(md)}.
$$
Here $r$ is the force radius, $b$ the matter–ray impact parameter and $d$ the opposing-ray impact parameter. Masses use inverse length units. The [exchange theorem](EXCHANGE.md) explains the observable and the sharpness of this constant.

**PROVED.** For the unrestricted positive mass axis the full classification is

| Conditions | Sharp factor |
|---|---|
| $r+d>2b$ | $W=\infty$ |
| $r+d\le 2b$ and $d>\sqrt{2}b$ | $1<W<\infty$, attained at a positive mass |
| $r+d\le 2b$ and $d\le\sqrt{2}b$ | $W=1$, strict at each positive mass |

Thus matching the average separation alone is insufficient. A mass cutoff, a lower gap or other spectral restrictions change the optimisation. Use the supremum over the permitted support in that case.

## Proof

Write $x=mb$, $a=r/b$, $c=d/b$. The [large argument expansion](https://dlmf.nist.gov/10.40#E2) gives the ratio asymptotic to
$\sqrt{\pi/2}\,x^{-1/2}e^{(a+c-2)x}/(a\sqrt c)$.
At zero it tends to one. From the [small argument series](https://dlmf.nist.gov/10.31#E1) its logarithm is
$(1-c^2/2)x^2\log x+O(x^2)$.
This proves the first two lines and necessity of both conditions in the last line. For sufficiency define
$$
 k(x)=-\log L(x),\quad f(x)=-\log F(x),\quad R(x)=K_0(x)/K_1(x).
$$
Then $f'=x/(1+x)$, $k'=R$, $R'=R^2+R/x-1$. Indeed the [integral representation](https://dlmf.nist.gov/10.32#E9) gives $K_0'=-K_1$ and integration by parts gives $(xK_1)'=-xK_0$. Also $1/R$ is the expectation of $\cosh t$ at density proportional to $\exp(-x\cosh t)$ on the positive half-line. Its derivative is minus the variance. Thus $k$ and $f$ are increasing and convex, continuous at zero.

For $x>0$ we need only
$$
 \frac{2x}{1+2x}<R(x)<\sqrt{\frac{x}{1+x}} .
$$
For either comparison function $y$ the difference satisfies
$(R-y)'=(R+y+1/x)(R-y)+y^2+y/x-1-y'$.
The inhomogeneous term for the lower comparison is $-1/(1+2x)^2$. For the upper it is
$(2x+1-2\sqrt{x(x+1)})/[2\sqrt{x(x+1)}(1+x)]>0$.
Integrate backwards from infinity. The integrating factor from $x$ to $s$ is $\exp[-\int_x^s(R+y+1/t)dt]$. Boundedness of the difference and $y\to1$ kill its terminal term. The signs give the bounds. Riccati comparisons are standard, see [Segura](https://doi.org/10.1007/s00025-021-01531-1).

It suffices to take $a=2-c$. For fixed $x$, $f((2-c)x)+k(cx)$ is convex in $c$. Its maximum on $[0,\sqrt2]$ occurs at an endpoint. Both endpoint values are strictly below $2k(x)$.

* At zero use $2R(x)>4x/(1+2x)$ and integrate from zero.
* At $c=\sqrt2$ put $a=2-\sqrt2$. Using $(R/x)'=(R^2-1)/x$ and the upper comparison gives
$$
 2R(x)-cR(cx)=2x\int_x^{cx}\frac{1-R(t)^2}{t}\,dt
 >2x\int_{1/c}^1\frac{du}{x+u}
 \ge\frac{a x}{1+x}\ge\frac{a^2 x}{1+a x}.
$$
The substitution is $u=x/t$ and $2(1-1/c)=a$. The rightmost term is the derivative of $f(ax)$. Integrate again from zero. This proves the strict inequality and completes the classification.

## Resource warning

The divergent case uses a sequence of large masses with correspondingly large bare residues when the measured responses are held fixed. At a given mass the matter and ray squared couplings needed for unit diagonal readings are $3/[4F(mr)]$ and $1/L(md)$. They grow exponentially at fixed positive distances. No fixed-budget or fixed-validity-range claim follows. If instead the integrated squared coupling budgets above a cutoff $M$ are bounded by $B_g,B_h$, their omitted mixed impulse is at most $L(Mb)\sqrt{B_gB_h}$ by monotonicity and Cauchy–Schwarz. Use that as additive error with the truncated supremum and the full diagonal readings. If the budgets diverge, independent short-distance diagonal measurements can bound the tail by applying the same theorem there with the supremum restricted to $m>M$.
