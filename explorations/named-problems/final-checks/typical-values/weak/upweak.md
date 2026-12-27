# Checking the mean kernel for both signed rules

Gravity 13 · 27 December 2026 · Computer-assisted calculation

The all-order estimate in [D51, COUNTS §§1–6](https://github.com/andrew-scorchsoft/physics/blob/ffd790a3f551a112f986da819ca8f327f7f15d10/explorations/typical-smearing/COUNTS.md) needs a decaying mean resolvent, a signed moment and control of all derivatives of the mean step. This note verifies those hypotheses for **both** the six-layer and eight-layer coefficients. It follows the stability argument of [D49, MEAN §§2–3](https://github.com/andrew-scorchsoft/physics/blob/ffd790a3f551a112f986da819ca8f327f7f15d10/explorations/smearing-limit/MEAN.md) with a separate implementation, also treating degree seven. This check makes no claim of priority for a stability result.

Run `python3 -I upweak.py` in this directory with Python 3.9 or later. The [certificate](upweak.py) uses integer intervals and rational arithmetic in the standard library. Inputs are the exact decimals in the [coefficient file](https://github.com/andrew-scorchsoft/physics/blob/ffd790a3f551a112f986da819ca8f327f7f15d10/explorations/named-problems/kaneko-test/kernels.py).

| Rule | Normalisation $B$ | $\kappa/\sqrt6$ | Small-disc bound | Large-radius bound | Intervals on upper lip |
|---|---:|---:|---:|---:|---:|
| K5 | $79403/80000$ | $170737/635224$ | 0.595510 | 0.986363 | 25 |
| K7 | $2148991/1792000$ | $1977119/6612280$ | 0.656754 | 0.658243 | 27 |

## Assumptions and normalisation

Work in smearing units. Put $c=\pi/24$, let $H_j$ be harmonic numbers with $H_0=0$ and define

$$
 B=3\sum_j a_j H_j,\quad b_j=a_j/B,\quad
 k(v)=e^{-v}\sum_j b_jv^j/j!,\quad f(s)=k(cs^4),\quad
 P(m)=\sum_j b_j(m)_j/j!.
$$

Here $a_j$ are the input decimals and $(m)_j$ is the rising factorial. Consequently $|k^{(n)}(v)|\le C^{n+1}e^{-v/2}$ by the product rule. Using exact rational arithmetic the script checks
$$
 P(1/2)=P(1)=P(3/2)=0,\qquad P'(1)=1/3,\qquad
 \kappa=-3\sqrt6\,P'(3/2)/8>0.
$$
Indeed $\int_0^\infty s^{4m-1}f(s)ds=c^{-m}\Gamma(m)P(m)/4$. Integrating by parts gives $\int_0^\infty p^2 k'(cp^2)dp=-(2c)^{-1}\int_0^\infty k(cp^2)dp=0$, exactly the cancellation required for one changed count.

## Stability on the entire slit plane

Take $z=q^2$, $q$ the principal square root. The Laplace transform of the retarded kernel and its denominator are
$$
 F(z)=\frac{4\pi}{q}\int_0^\infty s^2 f(s) K_1(qs)ds,\qquad D(z)=1-F(z).
$$
We check that $D$ has no zeros except at the origin, including both boundary values on the negative axis. Here and below the transform, [Bessel expansion](https://dlmf.nist.gov/10.31.E1) and contour identities are as in D49. Put $R=625,\ \delta=1/4,\ N=192$. The moment identities give the expansion
$$
 D(z)=\kappa z+\sum_{j\ge2}(z/R)^j(\alpha_j\log z+\beta_j).
$$
The script keeps the large gamma factor together with the small factorial prefactor. With $m=(j+2)/2$, set
$$
 T_j=\frac{\pi R^j\Gamma(m)}{2 c^m 4^j j!(j+1)!},\quad w_k=b_k(m)_k/k!,\quad
 L_j=\log2+\frac{\psi(j+1)+\psi(j+2)}2.
$$
Then $T_0=\pi/(2c)$, $T_1=T_0 R\sqrt\pi/(16\sqrt c)$ and $T_j/T_{j-2}=R^2/[32c(j-1)j(j+1)]$. The coefficients are
$$
 \alpha_j=-T_j\sum_k w_k/2,\qquad
 \beta_j=T_j\sum_k w_k\left(L_j-\frac{\psi(m+k)-\log c}4\right).
$$
The code includes an extra $(-1)^j$ to evaluate the series at $z=-Ry$. All sums over $k$ end by $7$. Termwise integration is justified by absolute convergence of the gamma-majorised series at every finite radius, with the log factors controlled by $|\log s|\le s+s^{-1}$.

For $j\ge N$ the absolute term on $\delta\le |z|\le R$ is bounded by $(j+20)T_j\sum|w_k|$. This follows from $0<\psi(u)\le\log u$ for $u\ge2$ and $|\log z|\le\log R+\pi$. The same bound works for the term divided by $z$ on $0<|z|\le\delta$ since $x^{j-1}|\log x|$ increases there. Using $\Gamma(u+1/2)\le\sqrt u\,\Gamma(u)$, the ratio of successive bounds is at most
$$
 \frac{2R\sqrt{m+7}}{4\sqrt c\,(j+1)(j+2)}<1/2 .
$$
The ratio bound decreases with $j$ and the code checks the inequality at $N$. Twice the initial majorant bounds either tail by less than $10^{-40}$. For the small disc the script bounds $|D/(\kappa z)-1|$ using the tail and each absolute retained coefficient at radius $\delta$, with $\pi-\log\delta$ for the logarithm. The small-disc column is an upper bound for this ratio error.

For $|z|\ge R$ in the upper half-plane, rotate the $s$ ray by $-\theta=-\pi/16$, using the conjugate rotation below. The quartic exponential decays in this sector, and $\Re(qs)\ge|qs|\sin\theta$ on the rotated ray. The integral representation for $K_1$ and $\int_0^\infty x^2K_1(x)dx=2$ give
$$
 |F(z)|\le\frac{8\pi}{R^2\sin^3\theta}
 \left[|b_0|+\sum_{k\ge1}\frac{|b_k|}{k!}
 \left(\frac{k}{e\cos4\theta}\right)^k\right].
$$
The large-radius column encloses this quantity using half-angle radicals and the first ten terms of the series for $e$ as a lower bound. The same rotation extends the transform a fixed angle beyond each lip, retaining the decay $O(|z|^{-2})$.

For $z=-Ry+i0$, $\delta/R\le y\le1$, split the retained series as $A(y)(\log(Ry)+i\pi)+B_1(y)$. On each subinterval the code translates each polynomial by Horner's rule to a local centre and bounds its variation by the sum of absolute coefficients times powers of the half-width. The real and imaginary bounds include their series errors. The script accepts the interval if the imaginary part excludes zero or the real part is strictly positive. Otherwise it subdivides. The whole upper lip is covered and the imaginary part at $z=-\delta+i0$ is positive. Conjugation covers the other lip. Thus each lip avoids the nonpositive real axis and the outer arc is in the right half-plane. On the small arc from the lower to the upper lip, the argument $\arg z+\arg(D/(\kappa z))$ agrees at both ends with the principal argument by the small-disc bound and the sign at the upper endpoint. The argument change around the slit annulus is zero. The argument principle gives the claimed absence of zeros.

## Arithmetic and the tail of the regular kernel

The integer grid has spacing $10^{-150}$. Machin's formula for $\pi$ uses the alternating arctangent series with the next term as error. Logarithms reduce to $2\operatorname{atanh} u$ with $0\le u\le1/3$ after powers of two are removed, so $n$ retained terms leave at most $3^{1-(2n+1)}$. Digamma values use the integer and half-integer recurrences from $\psi(1)=-\gamma$ and $\psi(1/2)=-\gamma-2\log 2$. For $\gamma=-\int_0^\infty e^{-x}\log x\,dx$, integrate the first $n=2300$ terms of the exponential on $[0,512]$ using grid spacing $10^{-415}$ before rounding outwards. The integrated remainder is bounded by $512^{n+2}/n!$ and the omitted integral by $513(2/5)^{512}$.

Finally put $w(u)=-\Im(D(-u+i0)^{-1}-1)/\pi$. The small-argument series, the continuation and large-argument bound above give the hypotheses of D49 MEAN §3 for both rules. Briefly the leading singular term of $D^{-1}$ at zero is $1/(\kappa z)$, the logarithm has constant jump and the remaining jump has derivatives of orders $0\le j\le4$ bounded by $O(u^{1-j}(1+|\log u|^2))$ near zero. At infinity the corresponding derivatives of $w$ are $O(u^{-2-j})$. These estimates follow by Cauchy bounds on the continued branches on discs of radius proportional to $u$. The cut integral for $D^{-1}-1$ has $\int w=-1/\kappa$ and inverts to the ordinary causal resolvent
$$
 r(s)=\sum_{j\ge1} f^{*j}(s)=-\frac1{2\pi s}\int_0^\infty m^2 w(m^2) J_1(ms)\,dm .
$$
Here convolution is over spacetime. Integrating by parts four times as in D49 leaves an absolute integral bounded by a constant times $\int m^6 |w^{(4)}(m^2)|\,dm<\infty$, with zero boundary terms. The local convolution series is bounded near zero. Thus $|r(s)|\le C(1+s)^{-5}$ and $\int(1+u)|r(\sqrt u)|du<\infty$. These are precisely the decay estimates needed in D51. No assertion about a typical rate follows from the mean alone.

## Numerical cross-check of the exact leading constant

There is a useful alternative to integrating the squared causal resolvent in proper time. With the same spectral density $w$ as above, put $c_*^2=\pi\int_0^\infty s r(s)^2ds$. Then
$$
 c_*^2=\frac1{32\pi}\int_0^\infty
 \left(\frac1\kappa+\int_0^t w(u)\,du\right)^2dt .
$$
To see this, apply Plancherel to the indicator functions of the concentric two-dimensional discs of radii $m,n>0$. Their Fourier transforms in angular-frequency units are $2\pi m J_1(ms)/s$ and $2\pi n J_1(ns)/s$ at radius $s$. The area of their intersection is $\pi\min(m,n)^2$, so
$$
 \int_0^\infty J_1(ms)J_1(ns)\,\frac{ds}s=\frac{\min(m,n)^2}{2mn}.
$$
The integral of the absolute product is at most $1/2$ by Cauchy–Schwarz. Also $\int m^2 |w(m^2)|\,dm<\infty$, so we can insert the Bessel representation of $r$, exchange the integrals and substitute $u=m^2$, $v=n^2$. The resulting kernel is $\min(u,v)/(32\pi)$. Write $\min(u,v)=\int_0^\infty\mathbf1_{t<u}\mathbf1_{t<v}dt$ and use $\int w=-1/\kappa$. The same absolute bounds justify this exchange.

Run `python3 -I upweak_rate.py` with NumPy and mpmath alongside the certificate. On the upper lip the script evaluates $w(u)=A(u/R)/|D(-u+i0)|^2$ using the midpoints of the finite series coefficients at 95 decimal digits, then integrates in double precision. Each panel uses a Legendre interpolant of $w$, its integrated polynomial and Gauss–Legendre quadrature of the cumulative square. The following are numerical consistency checks. Series, interpolation, quadrature, rounding and tail errors for this table are not certified.

| Rule | Degree 23, cutoff 500 | Degree 47, cutoff 625 |
|---|---:|---:|
| K5 | 1.259323971628 | 1.259323971628 |
| K7 | 1.039822804283 | 1.039822804283 |

The sum-rule residuals at the larger cutoff are about $-2.0\times10^{-9}$ and $1.1\times10^{-8}$. This independently reproduces the three-decimal constants in Gravity 13, using the cut of the mean transform in place of the time-domain calculation.
