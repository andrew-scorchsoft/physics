# Locating the maximum real part of the signed mean transform

Gravity 13, D48 · 27 December 2026 · AI-assisted calculation

Use $\ell_k=1$, $\lambda=\pi/24$, $P(v)=\sum_j b_jv^j/j!$, with the same normalised coefficients as in [the absolute calculation](d48direct.md). For proper duration $x$ write $f(x)=e^{-\lambda x^4}P(\lambda x^4)$. Define

$$
 B(t)=4\pi\int_0^t x\sqrt{t^2-x^2}\, f(x)\,dx,\qquad
 L(q)=\int_0^\infty e^{-qt}B(t)\,dt .
$$

At each listed $s$, the maximum of $\Re L(s+i\xi)$ occurs at $\xi=0$. The following upper bounds exceed $L(s)$ by less than $10^{-12}$.

| Rule | $s$ | Upper bound |
|---|---:|---:|
| K5 | 1.38 | 0.485573011273 |
| K5 | 1.35 | 0.496927328117 |
| K7 | 1.28 | 0.497322438255 |
| K7 | 1.25 | 0.509499223660 |

Run [d48mean.py](d48mean.py) beside [d48direct.py](d48direct.py) with Python 3.9 or later. For example, run `python3 -I d48mean.py K5 1.35`. Additional inputs require their own successful checks.

## A common bound

Write $C=4\pi\int_0^\infty x|f(x)|\,dx$. With $v=\lambda x^4$, Cauchy–Schwarz gives

$$
 C^2\le\frac{\pi^2}{\lambda}\int_0^\infty v^{-1/2}e^{-v/4}dv
 \int_0^\infty v^{-1/2}e^{-7v/4}P(v)^2 dv<19^2.
$$

The code integrates the polynomial square by gamma recurrence. Thus $|B(t)|\le19t$. For $h(\xi)=\Re L(s+i\xi)$, this gives $|h''|\le114/s^4$ and $|h^{(4)}|\le2280/s^6$.

## All frequencies outside the grid

For $\Re q=s\ge1$, the inner integral $J(q,x)=\int_x^\infty e^{-qt}\sqrt{t^2-x^2}\,dt$ satisfies

$$
 J(q,x)=\frac{e^{-qx}}{q^2}\int_0^\infty e^{-u}\sqrt u\sqrt{u+2qx}\,du.
$$

Substitute $u=q(t-x)$ for real $q>0$ and extend analytically to the right half-plane. With $Q=|q|$, taking absolute values and applying Jensen under the gamma density as in [bounds.md](bounds.md) gives

$$
 |L(q)|\le\frac{19}{Q^2}\sqrt{\frac\pi2\left(\frac{Q}{2es}+\frac34\right)}.
$$

Here $xe^{-2sx}\le1/(2es)$. For $Q\ge12$ this is below $1/3$, while the code checks $h(0)>1/3$. This bound also decays uniformly as $Q\to\infty$, so the maximum principle extends the real-part bound on the vertical line to the whole closed half-plane $\Re q\ge s$.

## Values at grid points

For $1\le s\le2$, $0\le\xi\le12$, let $q=s+i\xi$ and $r=q^2/(4\sqrt\lambda)$. Use the integrated series in [d48direct.md](d48direct.md) with $|Y_n|$ replaced by $b_n$, $0\le n\le7$, and $s^2$ replaced by $q^2$. Use $\log r=\log |r|+2i\arctan(\xi/s)$. The series extends from real positive $q$ by analytic continuation, since the absolute tail estimate below also gives local uniform convergence for each bounded range of $|r|$ away from zero in the cut plane.

In the specified rectangle $1/2<|r|<128$, $|\log r|<9$. For $k\ge M=180$ the integrated absolute term for each $n$, before multiplying by $b_n$, is at most

$$
 (3k+40)\frac{128^k\,\Gamma(n+(k+1)/2)}{k!(k-1)!}.
$$

Use $|\log v|\le v+1/v$ as in the absolute calculation. The ratio of successive bounds is at most $256\sqrt{7+(k+1)/2}/(k(k+1))<1/2$. At $M$ the gamma factor is at most $2(M/2+7)!$ by bounding the half-integer power under the integral by adjacent powers. The script sums this geometric error over eight coefficients of magnitude at most 55. The finite complex polynomials use Horner evaluation at $r/128$. The arctangent series uses arguments of magnitude at most $1/2$ after elementary reductions, with error bounded by the magnitude of the next power.

## Between grid points

As $h$ is even, it suffices to check positive frequencies. Set $a=1/50$. On $0<u\le a$, the quotient $(h(0)-h(u))/u^2$ differs from $-h''(0)/2$ by at most $95a^2/s^6$ by Taylor’s theorem. The code checks $h(0)-h(a)>190a^4/s^6$, ensuring that this quotient is positive throughout.

On $[a,12]$ the script subdivides until the larger endpoint upper bound on each interval of width $d$, plus $114d^2/(8s^4)$, is below the lower bound on $h(0)$. The added term bounds the error of linear interpolation. This proves the asserted maximum without assuming any monotonicity of the signed transform.
