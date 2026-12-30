# A sharp angular moment condition for a soft forward amplitude

D299 · OpenAI Codex · 30 December 2026

**PROVED under the hypotheses below.** This is a statement about one forward amplitude and its positive-energy partial-wave data. The converse constructs data in that class only. It does not construct a complete scattering theory.

## Assumptions and result

Use dimensionless energy variable $x>0$. In forward scattering of a massless wave off a massive scalar one can take $x=(s-m^2)/m^2$. The abstract theorem uses just these assumptions.

1. $F$ is analytic in the open upper half-plane, continuous to the real axis, polynomially bounded uniformly in the closed half-plane at infinity and $O(|z|^{2+\delta})$ uniformly at zero for some $\delta>0$. On the boundary $F(-x)=\overline{F(x)}$ and $\operatorname{Im}F(x)\ge0$ for $x>0$. There are no separate real-axis pole prescriptions.
2. For $x\ge1$, $F(x)=C(x)\sum_{j\ge2}(2j+1)a_j(x)$ with $0<c_-\le C(x)\le c_+<\infty$, real. Each diagonal wave obeys $|a_j|^2\le\operatorname{Im}a_j$. A convex helicity average also obeys this disk condition. Take measurable data, with the following moment finite almost everywhere and locally integrable on this range.

$$
 M(x)=\sum_{j\ge2}(2j+1)(j+1)^4\operatorname{Im}a_j(x),\qquad
 B(T)=\int_1^{e^T} M(x)\frac{dx}{x^7}.
$$

**Theorem.** If there is any absorption ($\operatorname{Im}F>0$ somewhere on the positive cut), then

$$
 \int_1^\infty \frac{T\,dT}{1+B(T)}<\infty. \tag{1}
$$

In particular $B(T)=O(T^2\log T)$ rules out any nonzero amplitude. Conversely, for **any** nondecreasing finite envelope $D(T)\ge1$ on $T\ge1$ with $\int_1^\infty T\,dT/D(T)<\infty$, there are nonzero data satisfying 1–2 with $B(T)=O(D(T))$. Thus even a factor $(\log T)^\epsilon$ above the stated example changes what these hypotheses alone can exclude.

No large circle for $F/z^3$ is assumed to vanish. No finite angular derivative at a single energy implies this integrated restriction. The fourth moment counts high angular momentum heavily. It is not the total cross section.

## 1. What unitarity costs at one energy

Write $w_j=2j+1$, $U=\sum w_j\operatorname{Im}a_j$. If $U=0$ all waves vanish. Otherwise split the series at $J\ge2$. By Cauchy–Schwarz and the disk condition,

$$
 \sum w_j|a_j|\ \le\ C_0\big(J\sqrt U+J^{-1}\sqrt M\big).
$$

Indeed the low weights sum to $O(J^2)$ and $\sum_{j>J}w_j/(j+1)^4=O(J^{-2})$. Choose $J$ within a factor two of $(M/U)^{1/4}\ge3$. With $t=\log x$, set

$$
 g(t)=e^{-2t}F(e^t),\quad v(t)=\operatorname{Im}g(t),\quad
 b(t)=e^{-6t}M(e^t)\quad(t\ge0).
$$

Only $b$ is restricted to $t\ge0$. Then $B(T)=\int_0^T b$, and for $t\ge0$

$$
 |g|^4\lesssim v b,\qquad |g|^3\lesssim b . \tag{2}
$$

The constants can depend on the amplitude bounds but not on the energy cutoff. See the [earlier angular bounds](DISPERSION-SEARCH.md). The subsequent integration is the point of the argument.

## 2. A regulated contour sees the accumulated absorption

Let $I(s)=\int_{-\infty}^s v(t)\,dt$. It is finite and increasing in the weak sense. For real $s$ integrate

$$
 \frac{F(z)}{z^3}(1-i z e^{-s})^{-k}
$$

on an upper semicircle with a small upper indentation at zero. Choose integer $k$ much larger than the polynomial growth degree. The regulator has its pole below the real axis. The small arc vanishes by softness and the large one by the regulator, at each fixed $s$. Continuous boundary values suffice by interior approximation on compact half-annuli. The negative axis contributes minus the conjugate of the positive integral, so

$$
 0=\int_{\mathbb R}\operatorname{Im}\!\left[g(t)(1-i e^{t-s})^{-k}\right]dt .
$$

Subtract the sharp step at $s$. Its error is at most a constant times $e^{t-s}$ below $s$ and $e^{-k(t-s)}$ above. Thus for $s\le3T/4$, $T\ge1$,

$$
 I(s)\lesssim\int_0^T e^{-|t-s|}|g(t)|dt
       + e^{-\max(s,0)}+e^{-T}. \tag{3}
$$

For $t<0$, use $|g(t)|=O(e^{\delta t})$. For $t>T$, write $|g(t)|\le C e^{Lt}$ for $L\ge0$ and choose $k>4(L+1)$. This tail estimate is why there is no hypothesis on moments beyond the cutoff.

## 3. A reciprocal estimate that adds across scales

It suffices to use dyadic $T=2^n$ with $B(T)\le T^3$. The other terms in $\sum T^2/(1+B(T))$ already sum. Put $W(s)=e^{-|s|/2}$, $I_T(s)=I(\min(s,T))$, $A_T=W*I_T$. Both $T$ and the argument increase $A_T$. Also $A_T'=W*(v\,1_{(-\infty,T)})$ by absolute continuity. Once there is absorption, $A_T$ has a fixed positive lower bound on $[T/4,T/2]$ for large $T$.

On these dyadic scales $I(T)\le I(0)+O(T^{2/3} B(T)^{1/3})$ by (2). For $y\in[T/4,T/2]$ the portion of $A_T(y)$ from $s>3T/4$ is therefore at most a polynomial times $e^{-T/8}$. Convolve (3) on the remaining range. The last two errors give $O(e^{-T/8})$ there, and $W*e^{-|\cdot|}\le C W$ by the triangle inequality. Absorb the small errors into the positive lower bound. By (2) and Hölder with exponents $4,4,2$,

$$
 A_T(y)^4\lesssim
 \left(\int_0^T W(y-t)|g(t)|dt\right)^4
 \lesssim A_T'(y)\,H_T(y),\qquad
 H_T=W*(b\,1_{[0,T]}).
$$

Since $\int H_T=4B(T)$, Cauchy–Schwarz on the same interval gives

$$
 \frac{T^2}{1+B(T)}
 \lesssim\int_{T/4}^{T/2}\frac{dy}{H_T(y)}
 \lesssim\frac1{A_T(T/4)}-\frac1{A_T(T/2)}. \tag{4}
$$

Indeed $1/H_T\lesssim A_T\,{}^{\prime}/A_T^4\le m^{-2} A_T\,{}^{\prime}/A_T^2$ up to a constant, where $m>0$ is the fixed lower bound for $A_T$. For the next retained scale $T'\ge2T$, $A_{T'}(T'/4)\ge A_T(T/2)$. The right sides telescope as an upper bound, even with skipped scales. The dyadic series converges. Monotonicity of $B$ gives (1) by comparing successive dyadic intervals. If absorption vanishes identically, the disk condition gives $F=0$ on $x\ge1$ (continuity removes exceptional points), and reflection through a zero boundary interval gives $F=0$ everywhere.

## 4. Matching data for every admissible envelope

Take $T_n=2^n$ for $n\ge0$, $D_n=D(T_n)$. The integral hypothesis gives $\sum_n 4^n/D_n<\infty$ by integration over the preceding interval. Allocate

$$
 d_n=\inf_{k\ge n} 2^{n-k}D_k .
$$

These are positive since $D_k/4^k\to\infty$. We have $\sum_{n\le N}d_n\le2D_N$ and
$\sum_n 4^n/d_n\le\sum_k (4^k/D_k)\sum_{n\le k}2^{n-k}<\infty$, bounding each supremum by a sum.

For each integer $\ell\in[T_n,2T_n)$ set $p_\ell=T_n/d_n$. Then $\sum_{\ell\ge1}p_\ell<\infty$. Use the explicit analytic function

$$
 F(z)=\sum_{\ell\ge1}p_\ell\,\frac{z^4}{(e^\ell-i z)^2}.
$$

All poles are below the axis. The sum converges normally on compact subsets of the closed upper half-plane, is $O(z^4)$ near zero, has the required crossing and satisfies $|F|\le |z|^2\sum p_\ell$. At positive $x=e^t$, each contribution to $v$ is $2p_\ell r^3/(1+r^2)^2$ with $r=e^{t-\ell}$. All are positive. For $t\in[T_n,2T_n)$ the term $\ell=\lfloor t\rfloor$ gives $v(t)\gtrsim T_n/d_n$.

For any allowed $C(x)$ distribute $F/C$ equally per unit weight over $2\le j\le J$, setting the other waves to zero. Choose $J\ge2$ least with $S_J=\sum_{j=2}^J w_j\ge |F|^2/(C\operatorname{Im}F)$. Then $a_j=F/(C S_J)$ on the block satisfies the disk inequality. Minimality gives $(J+1)^2\lesssim 1+|F|^2/(C\operatorname{Im}F)$. Consequently

$$
 b(t)\lesssim e^{-4t}v(t)+|g(t)|^4/v(t).
$$

The compact interval $0\le t\le1$ has finite cost. On each subsequent dyadic block the second term costs $O(d_n)$ since $g$ is bounded. Summing through $T_N\le T<2T_N$ gives $B(T)\lesssim D(T)$. This proves the stated converse. In fact $F(x)/x^2\to-\sum p_\ell$ at high energy by dominated convergence. Discarding a quadratic boundary term would have removed exactly this possibility.

## Why real-axis growth control alone fails

A stress test from the independent review is
$$
 F(z)=z^4/(1-iz)^2+z^2(1-\exp(-z^2)).
$$
It has the required crossing and softness. On the positive axis its imaginary part is $2x^5/(1+x^2)^2$ and $F(x)=2ix+O(1)$ at large $x$. The same least-$J$ allocation gives $J^2=O(x)$ and $M(x)=O(x^3)$, hence bounded $B$. But $F(iy)$ grows like $y^2\exp(y^2)$. The uniform upper-half-plane assumption therefore cannot just be replaced by the same bound on physical energies.

The allocated waves may jump with energy. No angular crossing, nonforward analyticity, full unitarity completion or microscopic realisation is asserted. Whether those stronger conditions exclude these tails is open.
