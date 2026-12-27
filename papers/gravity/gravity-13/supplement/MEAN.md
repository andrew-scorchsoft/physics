# The six-layer mean tends to the retarded wave

D49 · 27 December 2026 · Computer-assisted proof

For the exact coefficients below, the mean error on the [fixed pulses](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/finite-detectors/FIXED.md) is $O(h^2)$ as the smearing length $h=\ell_k$ shrinks. The bound is uniform in $0<\epsilon=(\rho h^4)^{-1}\le1$. It concerns the inverse on the random set **after taking its expectation**. The probabilistic question needs a separate estimate.

## 1. Which inverse and which sign?

Use the six-layer $K=5$ numbers in the [coefficient file](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/named-problems/kaneko-test/kernels.py) and the [independent G13 rate calculation](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/named-problems/final-checks/numerics/rate_constant.py). Take these decimals as exact rationals.

$$
A=(1,-11.162625,34.121125,-54.2645,47.01,-16.704),\qquad
B=79403/80000,\qquad b_k=A_k/B.
$$

With $c=\pi/24$, define the causal kernel $f$ at proper time $s$ by

$$
f(s)=e^{-cs^4}\sum_{k=0}^5 b_k\frac{(cs^4)^k}{k!},\qquad
r=\sum_{j\ge1}f^{*j},\qquad
r_h(x)=h^{-4}r(x/h).
$$

All kernels vanish outside the future cone. The series converges absolutely on bounded time intervals. With $M=\sup|f|$, a chain of $j$ edges up to time $T$ costs at most $M^j V_T^{j-1}/(j-1)!$, by time ordering in a bounded cone of volume $V_T$. In particular $r$ is bounded near zero and continuous at positive proper times.

Use [G13, equation (4)](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/papers/gravity/gravity-13/noise.tex) with these $b_k$. At fixed endpoints the expectation of one step is $\epsilon f(s/h)$ by binomial thinning. For any specified chain the open edge intervals are disjoint and contain no other specified vertices. Poisson integration over all $j-1$ interior vertices gives $\rho^{-1}r_h$ after summing. Integrating the two sampled endpoints contributes $\rho^2$. These interchanges are absolute on compact windows, by the same ordering estimate and boundedness of the weights at fixed $\rho,h$.

Write $Z_R$ for the [raw sum](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/finite-detectors/RECURSIVE.md#1-what-is-measured) with source $J$ and translated receiver $W_R$. For disjoint windows we therefore have

$$
\kappa=\frac{170737\sqrt6}{8\cdot79403},\qquad
\mathbb E\left[\frac{\kappa h^2}{\rho}Z_R\right]
=\langle W_R,\kappa h^2 (I+r_h*)J\rangle .
$$

The identity term gives zero on disjoint supports. The sign gives the positive retarded Green function $G_0(t,\mathbf x)=\delta(t-|\mathbf x|)/(4\pi|\mathbf x|)$ of $\partial_t^2-\Delta$. Reversing the sign of the wave operator reverses the source normalisation.

## 2. A stability check for these exact numbers

[G13’s source check](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/named-problems/final-checks/search-r100/REPORT.md) records earlier work on stability by Kaneko and Khedayr. We treat stability as **KNOWN** and verify it here so that no assumption about rounding or zeros on the cut enters the estimates. The [older certificate](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/named-problems/q0031/solve/REPORT.md) in this repository used a different example.

For real $q>0$ put $z=q^2$. Integrate $e^{-qt}f(s)$ over spacetime, substituting $t=s\cosh v$, $|\mathbf x|=s\sinh v$ and integrating by parts in $v$. This gives the transform and denominator

$$
F(z)=\frac{4\pi}{q}\int_0^\infty s^2 f(s)K_1(qs)\,ds,\qquad D(z)=1-F(z).
$$

Use the principal square root and logarithm, and both boundary values on the negative axis. The [integral representation of $K_1$](https://dlmf.nist.gov/10.32.E9) gives analyticity off the cut. The goal is $D(z)\ne0$ away from the origin, including the two lips.

### Small arguments

Write $P(m)=\sum_k b_k(m)_k/k!$ with rising factorials. The moment $\int s^{4m-1}f(s)\,ds$ is $c^{-m}\Gamma(m)P(m)/4$ for $m>0$. Exact rational arithmetic gives

$$
P(1/2)=P(1)=P(3/2)=0,\quad P'(1)=1/3,\quad
P'(3/2)=-\frac{170737}{3\cdot79403}.
$$

In the [$K_1$ expansion](https://dlmf.nist.gov/10.31.E1) these cancel the pole and the first two logarithmic terms. Differentiating the moment to get the $\log s$ integrals gives $F(0)=3P'(1)=1$ and $F'(0)=3\sqrt6 P'(3/2)/8=-\kappa$. Thus

$$
D(z)=\kappa z+\sum_{j=2}^\infty z^j(a_j\log z+d_j).
$$

For reproducibility, at $m=(j+2)/2$ use

$$
w_k=\frac{b_k\Gamma(m+k)}{k!},\quad
C_j=\frac{\pi}{2c^m4^j j!(j+1)!},\quad L_j=\log2+\frac{\psi(j+1)+\psi(j+2)}2,
$$

$$
a_j=-\tfrac12 C_j\sum_k w_k,\qquad
d_j=C_j\sum_k w_k\left(L_j-\frac{\psi(m+k)-\log c}{4}\right).
$$

Termwise integration is absolute for each $z\ne0$. For the terms with $|\log s|$ one can use $|\log s|\le s+s^{-1}$ and the same gamma moments with exponents shifted by one. The factorial denominators give convergence at all finite radii.

[check_mean.py](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/smearing-limit/check_mean.py) uses 448-bit Arb balls via python-flint 0.9.0. Here are its error bounds. Set $N=192$, $\delta=1/4$, $R_*=625$, $E_j=C_j\sum_k|w_k|$. For $j\ge N$ the term is at most $(j+20)E_j R_*^j$ on $\delta\le |z|\le R_*$. This follows from $0<\psi(u)\le\log u$ for $u\ge2$ (monotonicity and Jensen's inequality for a gamma variable). The same bound holds after division by $z$ on $0<|z|\le\delta$, since $x^{j-1}|\log x|$ increases up to $\delta$. The successive majorant ratio is at most

$$
\frac{2 R_*\sqrt{m+5}}{4\sqrt c\,(j+1)(j+2)}<1/2
$$

by $\Gamma(u+1/2)\le\sqrt u\,\Gamma(u)$ and monotonicity of the bound in $j$. Hence $T=2(N+20)E_N R_*^N<10^{-40}$ bounds either remainder. The code verifies

$$
\left|\frac{D(z)}{\kappa z}-1\right|
\le\frac{T+\sum_{j=2}^{N-1}\delta^{j-1}
[(\pi-\log\delta)|a_j|+|d_j|]}{\kappa}
<0.596\qquad (0<|z|\le\delta).
$$

### Large arguments

For $0\le\arg z<\pi$ rotate the $s$ ray by $-\theta=-\pi/16$. The exponential in $f$ decays throughout the sector. On the ray $\Re(qs)\ge |qs|\sin\theta$, so $|K_1(qs)|\le K_1(|qs|\sin\theta)$ by its integral representation. Pass to the lip by continuity of the rotated integral. The conjugate argument covers the other lip. Using $\int_0^\infty x^2 K_1(x)\,dx=2$ ([Mellin integral](https://dlmf.nist.gov/10.43.E19)) gives

$$
|F(z)|\le \frac{8\pi}{|z|^2\sin^3\theta}
\left[|b_0|+\sum_{k=1}^5\frac{|b_k|}{k!}
\left(\frac{k}{e\cos4\theta}\right)^k\right]
<0.987\qquad(|z|\ge R_*).
$$

The bracket bounds $|f|$ by maximising each term on the rotated ray. The rotated integral also continues each lip a fixed angle beyond the cut, with $F=O(|z|^{-2})$ there (use $\sin(\theta/2)$ for an extension by $\theta$ in $\arg z$).

### The remaining cut and the argument principle

The script encloses $D(-x+i0)$ over all of $[\delta,R_*]$ in 25 intervals. It translates the two truncated polynomials to each midpoint, evaluates them on the whole interval, substitutes $\log x+i\pi$, and adds the tail error to each coordinate. On every interval either the imaginary part excludes zero or the real part is positive. At $x=\delta$ the imaginary part is positive.

Thus on both lips for $\delta\le x\le R_*$ the image avoids the nonpositive real axis. The outer arc lies in the right half-plane. On the inner arc traversed from the lower lip to the upper lip, use the continuous argument $\arg z+\arg(D/(\kappa z))$ with $\arg z$ increasing from $-\pi$ to $\pi$. Since $D/(\kappa z)$ lies in the right half-plane and $\Im D(-\delta+i0)>0$, this argument agrees with the principal argument at **both** endpoints. The arguments therefore join up with zero net change on the slit annulus. The two lips are analytic from their respective sides, so one can take the contour as a limit from inside the slit plane. The argument principle gives no zeros. Together with the two radial bounds this proves the required stability.

As a check, direct numerical quadrature of the defining integral at $q=1/2,1,2,5,20$ agreed with the series to within $7\times10^{-14}$ in absolute value. Only the ball bounds enter the proof.

## 3. How fast the regular part falls

We need absolute integrability with weights. A count of zeros alone would not justify it. Write

$$
H(z)=D(z)^{-1}-1,\qquad
w(u)=-\pi^{-1}\Im H(-u+i0)\quad (u>0).
$$

At infinity $H=O(|z|^{-2})$, also in the continuation just described. At zero the convergent series gives

$$
H(z)=\frac{1}{\kappa z}+a\log z+d+
O\big(|z|(1+|\log |z||^2)\big)
$$

with real $a,d$. The expansion holds a fixed angle beyond either lip. Cauchy estimates in discs of radius proportional to $u$ on each continued branch give, for $0\le j\le4$,

$$
w^{(j)}(u)=O(u^{-2-j})\quad(u\to\infty),\qquad
(w+a)^{(j)}(u)=O\big(u^{1-j}(1+|\log u|^2)\big)\quad(u\downarrow0).
$$

In the second estimate take the jump between the two branches. The pole has zero jump and the logarithm has constant jump. Stability makes $w$ smooth on the rest of the ray.

Apply Cauchy's formula to $H-1/(\kappa z)$ around the cut. At the small circle the logarithm costs $O(r|\log r|)$, and the outer circle contribution vanishes as its radius tends to infinity. The two lips give

$$
H(z)=\frac1{\kappa z}+\int_0^\infty\frac{w(u)}{z+u}\,du,
\qquad \int_0^\infty w(u)\,du=-1/\kappa.
$$

For the last equality multiply by $z$ and send $z\to+\infty$, using $w\in L^1$. This cancels the massless cone term at unit scale and gives the ordinary kernel

$$
r(s)=-\frac1{2\pi s}\int_0^\infty m^2w(m^2)J_1(ms)\,dm. \tag{1}
$$

To verify (1), the transform used in §2 sends $-mJ_1(ms)/(4\pi s)$ to $(z+m^2)^{-1}-z^{-1}$. Expand $J_1$ for $|m|<q$, integrate by the Mellin integral above and sum the geometric series. Continue to real $m$ in the strip $|\Im m|<q$ using the [integral for $J_n$](https://dlmf.nist.gov/10.9.E2). For real $m$, $|J_n|\le1$ and $\int m^2|w(m^2)|\,dm<\infty$, so the transform interchanges with (1). With $u=m^2$ the transform is $H$.

The series defining $r$ has the same transform for large $q$, since the integral of $e^{-qt}|f|$ over spacetime is then less than one. This identifies the two kernels. Indeed, their Laplace transforms agree for all sufficiently large real future timelike covectors by Lorentz invariance. Both are absolutely convergent there, so analytic continuation to a complex neighbourhood and then to the tube over that region gives equal Fourier transforms after a fixed exponential damping. Uniqueness and continuity for $s>0$ give (1) pointwise.

Now integrate (1) by parts four times using
$\frac{d}{dm}[m^{n+1}J_{n+1}(ms)]=s m^{n+1}J_n(ms)$ ([recurrence](https://dlmf.nist.gov/10.6.E2)).
At step $j=0,1,2,3$ the boundary expression is proportional to $m^{2+j} w^{(j)}(m^2)J_{2+j}(ms)$, which vanishes at both ends by the derivative estimates. The last integral has absolute majorant $m^6|w^{(4)}(m^2)|$, integrable even at zero where it is $O(1+|\log m|^2)$. Together with the local series bound this proves

$$
|r(s)|\le C(1+s)^{-5},\qquad
\int_0^\infty s\left((1+s^2)|r(s)|+r(s)^2\right)ds<\infty .
$$

Finally $q^2H(q^2)\to1/\kappa$ as $q\downarrow0$. In the transform of $r$ use $xK_1(x)\to1$ and $0<xK_1(x)\le1$ (substitute $v=\operatorname{arsinh}(y/x)$ in its integral). Dominated convergence gives the normalisation

$$
4\pi\kappa\int_0^\infty s\,r(s)\,ds=1. \tag{2}
$$

## 4. Bounds on a fixed apparatus

At time $t>0$ put $u=|\mathbf x|=\sqrt{t^2-h^2 s^2}$. Then $u^2|du|=h^2su\,ds$. For $p=1,2$ this gives

$$
\int_{0<t<T}|r_h(x)|^p\,d^4x
\le 2\pi T^2 h^{2-4p}\int_0^\infty s |r(s)|^p\,ds .
$$

In particular, on a time slab of width $T$, the convolution operator $I+r_h*$ has $L^p$ norm at most $1+C_T h^{-2}$ for every $1\le p\le\infty$ by Young's inequality (restrict both input and output). The squared integral of its regular part is $O_T(h^{-6})$ and the pointwise bound is $O(h^{-4})$. The same bounds hold for the time-reversed kernels.

For the mean, integrate against a smooth compact test $g(t,\mathbf x)$ in the separation variable. For the two windows take $g(x)=\int J(y)W_R(y+x)\,d^4y$. Set $L(t,u)=u\int_{S^2}g(t,u\omega)\,d\omega$. By (2),

$$
\langle\kappa h^2r_h-G_0,g\rangle
=\kappa\int_0^\infty s r(s)\,ds
\int_0^T \left[
\mathbf1_{t\ge hs}L(t,\sqrt{t^2-h^2s^2})-L(t,t)\right]dt ,
$$

where the indicated first term is zero for $t<hs$, and $T$ bounds the positive time support. Since $L(t,0)=0$ and $\partial_u L$ is bounded, the bracket is at most $C h^2s^2/t$ in absolute value, including when $t<hs$. For the fixed pulses $t\ge R-1>0$ on the support. The finite third absolute moment therefore gives

$$
\mathbb E[(\kappa h^2/\rho)Z_R]
=\langle W_R,G_0*J\rangle+O_{J,W,R}(h^2).
$$

The limit is strictly positive. The light cone passes through the separation of the two centres, where the correlation $g$ is positive. If the time supports overlap, the bound $C\min(t,h^2s^2/t)$ gives $O(h^2(1+|\log h|))$ after integration, since $\int s^3(1+|\log s|)|r(s)|\,ds<\infty$. The contact term $\kappa h^2 I$ costs only $O(h^2)$. These bounds apply uniformly to translates of a fixed test over a compact set.

The mean imposes no further relation between $h$ and $\rho$. What remains is to control the fluctuation from using the same points in the interval counts, at intermediate vertices and in the two windows.
