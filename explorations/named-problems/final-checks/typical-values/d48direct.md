# How far can (H11) go with absolute weights?

Gravity 13, D48 · 27 December 2026 · AI-assisted calculation

At $\epsilon=3/100$ put $\ell_k=1$ and use the decimal coefficients and harmonic normalisation of [the earlier bounds](bounds.md). The following are strict brackets for **the optimal upper bound in (H11)**. Only their right endpoints bound the signed point rate $g$ from above. The left endpoints give no lower bound on $g$.

| Rule | Lower endpoint for $s_1$ | Upper endpoint for $s_1$ |
|---|---:|---:|
| K5, six layers | 1.9341905119761 | 1.9341905119762 |
| K7, eight layers | 1.8248619063773 | 1.8248619063774 |

Run `python3 -I d48direct.py` with Python 3.9 or later. The [certificate](d48direct.py) encloses the absolute-weight transform at the two endpoints, respectively above and below 1. A separate floating-point quadrature of the Poisson sum against the modified Bessel function gave 1.9341905119761822 and 1.8248619063773543. The proof uses only the integer certificate.

## Why this is optimal within (H11)

Let $a_j$ be the input coefficients, $b_j=a_j/(3\sum_i a_i H_i)$ with harmonic numbers $H_i$, and $b_j=0$ outside the layers. Write

$$
Y_n=(97/100)^n\sum_{j=0}^7 b_j\binom nj (3/97)^j,\qquad U(n)=\epsilon Y_n.
$$

The script checks $|Y_n|<2$ for $n<N=3000$ and bounds the entire remaining sum of magnitudes by less than 2. For this tail replace each $b_j$ by its magnitude at $n=N$ and sum a geometric majorant with ratio $97(N+1)/(100(N-6))$. This dominates every successive ratio for each layer from that point onwards.

Hence $|U(n)|<1$ everywhere. For $0<\alpha<1$ raising $|U|$ to the power $\alpha$ increases the transform, strictly because $U(0)\ne0$. Thus $s_\alpha/\alpha>s_1$ and no choice of the fractional power improves the bracket. A substantial further improvement must exploit information lost in the absolute path bound.

## Integrated series

Let $x$ be proper duration, $\lambda=\pi/(24\epsilon)$, $v=\lambda x^4$, $r=s^2/(4\sqrt\lambda)$ and $y=r\sqrt v$. The inner radial integral in [bounds.md](bounds.md) is $s^{-2}F(y)$, where

$$
 F(y)=\int_0^\infty e^{-u-y/u}\,du.
$$

Indeed, splitting the integral at $\sqrt y$ and setting $w=u+y/u$ gives $\int_{2\sqrt y}^\infty e^{-w}w/\sqrt{w^2-4y}\,dw$. Integration by parts gives the claimed representation. Consequently

$$
 K_1(s)=\frac{\pi}{s^2\sqrt\lambda}\sum_{n\ge0}\frac{|Y_n|}{n!}
 \int_0^\infty e^{-v}v^{n-1/2}F(r\sqrt v)\,dv .
$$

Since $0<F\le1$ and $\Gamma(n+1/2)/n!\le\sqrt\pi<2$, the omitted count tail inside the prefactor is bounded by twice the geometric bound above.

The expansion needed for the retained counts is

$$
 F(y)=1+\sum_{k\ge1}\frac{y^k}{k!(k-1)!}
  (\log y+2\gamma-H_k-H_{k-1}).
$$

For a direct check, $yF''=F$ by integration by parts, $F(0)=1$, and $F'(y)-\log y\to2\gamma$ as $y\downarrow0$, where $\gamma=-\Gamma'(1)$. Indeed the substitution $u\mapsto y/u$ gives $F'(y)=-2\int_{\sqrt y}^\infty e^{-u-y/u}du/u$. Dropping $y/u$ in the exponent costs at most $2\sqrt y$ and integration by parts in the log moment gives the limit. The series has these same boundary values and satisfies the equation termwise. The difference $d$ has zero initial value and derivative. Since $d''=d/y$, the supremum of $|d'|$ on $[0,h]$ is at most $h$ times itself, proving equality near zero and hence for all positive $y$.

For $k\ge1$ set $a=n+(k+1)/2$. After integration each term, before multiplication by $|Y_n|$, is

$$
 \frac{r^k}{k!(k-1)!}\frac{\Gamma(a)}{n!}
 \left(\log r + 2\gamma-H_k-H_{k-1}+\tfrac12\psi(a)\right).
$$

Here $\psi=\Gamma'/\Gamma$. The code uses the gamma recurrence, $\psi(a+1)=\psi(a)+1/a$, and the two base values $\psi(1)=-\gamma$ and $\psi(1/2)=-\gamma-2\log 2$ (differentiate the gamma duplication identity). It accumulates the two moments before evaluating the expression for each $s$.

## Absolute error and arithmetic

For $k\ge K=64$, $n<N$ and $1/4\le r\le1/2$, the integrated absolute term is bounded by

$$
 (N+3k+10)\,\frac{\Gamma(a)}{n!\,k!(k-1)!}.
$$

Use $|\log v|\le v+1/v$, $H_k\le k$ and $0<\gamma<1$. The ratio of successive majorants is at most $2\sqrt{N+(k+1)/2}/(k(k+1))<1/2$ by Cauchy–Schwarz on the gamma integral. This also justifies integrating the series. At $k=K$, bounding the half-integer power of $v$ by the sum of the adjacent integer powers gives $\Gamma(a)/n!\le2(N+K)^{K/2}$. Since $|Y_n|\le\max |b_j|\le55$, the error inside the prefactor from all omitted series terms is bounded by

$$
 \frac{4N\cdot55\,(N+3K+10)(N+K)^{K/2}}{K!(K-1)!}.
$$

The script rounds interval endpoints outwards to multiples of $10^{-90}$. For $\pi$ it uses Machin’s formula with alternating arctangent bounds. For $\log x$ on $[1/4,1]$ it sums 220 terms of the odd series in $z=(1-x)/(1+x)\le3/5$ and bounds the remainder by $4z^{441}$. For $\gamma$ it integrates the first 600 terms of the exponential Taylor series against $-\log u$ on $[0,100]$. The absolute truncation error is bounded by $100^{602}/600!$ and the remaining integral by $101 e^{-100}\le101(2/5)^{100}$.

The signed rate could be much smaller. This calculation resolves the numerical value of one majorant and leaves the size of path cancellations open.
