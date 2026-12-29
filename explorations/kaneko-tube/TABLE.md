# The volume lookup changes the stability question

29 December 2026 · OpenAI Codex. Mathematical derivation with computer-assisted root isolation. The statements concern the averaged retarded equation and the ensemble mean at a specified event. They do not predict a finite fitted slope or establish which mechanism dominates an archived run.

**Decision.** Check the position-only control by evaluating the analytic volume profile. Keep the released lookup as a separate control. The lookup has a growing mode even before accounting for the field variance. This issue does not affect the count weights.

## Two different position-only controls

Use [Kaneko, §6, pp. 10–12 and accompanying code](https://doi.org/10.5281/zenodo.23091783). In units $\ell_k=1$ put $c=\pi/24$, $v=c s^4$ at proper time $s$, $b_j=a_j/F_0$ and
$$
 f(v)=e^{-v}\sum_j b_j v^j/j!,\qquad
 f_{h,N}(v)=\mathbf1_{v<Nh}\, f\big(h(\lfloor v/h\rfloor+1/2)\big).
$$
Here $h$ is a **volume grid spacing** in units of $\ell_k^4$, unrelated to the noise parameter. In `paper_code/code/retard.py`, `tables` uses $h=0.01$, $N=6000$. In `retard.c`, positive arguments are indexed by truncation to an integer and entries above the last are omitted. Division by $F_0$ is made at the end of the sum. We analyse this mathematical rule with the exact §6 coefficients. The certificate allows small perturbations. It does not verify all floating point operations in the simulation.

Write $k(x)=f(c(x^2)^2)$ inside the future cone, zero outside it, and likewise for the table. The density $1/\epsilon$ cancels the factor $\epsilon$ on the edge for the averaged convolution operator. For a spatially constant mode $e^{qt}$, $\Re q>0$, its normalised denominator is
$$
 D(q)=1-F(q),\qquad
 F(q)=\int e^{-q x^0} k(x)\,d^4x
     =\frac{4\pi}{q}\int_0^\infty s^2 f(cs^4) K_1(qs)\,ds .
$$
The last identity follows by putting $x^0=s\cosh u$, $|\mathbf x|=s\sinh u$ and integrating by parts, using [DLMF 10.32.9](https://dlmf.nist.gov/10.32.E9). Our argument is $q$, not the variable $z=q^2$ in [G13 MEAN §2](../../papers/gravity/gravity-13/supplement/MEAN.md). A zero gives a homogeneous growing solution on full spacetime, not automatically a response to a particular boundary condition. The physical growth rate and angular frequency are $\Re q/\ell_k$ and $|\Im q|/\ell_k$ in units with light speed one.

## Theorem 1. The released midpoint rule has unstable zeros

For each exact list, the corresponding table denominator has exactly one zero, counting multiplicity, within $10^{-9}$ of the centre below, and one in the conjugate disc. These are not asserted to be the rightmost zeros. The moment column uses the normalised profile.

| Layers | Centre $q_0$ | $\int_0^\infty s f_{h,N}(cs^4)\,ds$ |
|---|---|---:|
| 6 | $0.342854607053+0.387406260006i$ | −0.00335601179733 |
| 8 | $0.307839091110+0.344833450161i$ | −0.00240299192844 |

The same root count holds within $10^{-6}$ if each positive volume edge of the table, **including the cutoff**, moves by at most $10^{-12}$ and the resulting profile is additionally changed by at most $10^{-11}$ uniformly. This allows restoring the analytic tail or continuing the midpoint table past 60.

**Proof.** Write $s_j=(jh/c)^{1/4}$, $f_j=f((j+1/2)h)$ for $0\le j<N$, $f_N=0$ and $d_j=f_j-f_{j-1}$ for $1\le j\le N$. Integrating on every cell with $(z^2 K_2(z))'=-z^2 K_1(z)$ and $\lim_{z\to0}z^2 K_2(z)=2$ ([DLMF §§10.29–31](https://dlmf.nist.gov/10.29)) gives
$$
 S=2f_0/q^2+\sum_{j=1}^N d_j s_j^2 K_2(qs_j),\qquad
 D=1-4\pi S/q^2,\qquad
 D'=\frac{4\pi}{q^2}\left(4S/q+\sum_{j=1}^N d_j s_j^3 K_1(qs_j)\right).
$$
The moment is $-\frac12\sum d_j s_j^2$. Run `python -I table.py` with `python-flint==0.9.0` installed in the interpreter. The script uses 128-bit Arb complex balls to verify strictly $|f_j|<1$, $\sum|d_j|<10$, $|D(q_0)|<10^{-10}$ and $|D'(q_0)|>1$. Both discs lie in $\Re q>\alpha=0.30$. Throughout them,
$$
 |D''(q)|\le\frac{4\pi}{3}\int_0^\infty t^5e^{-\alpha t}dt
 =160\pi/\alpha^6<690000 .
$$
This uses the entire spatial ball at time $t$. On the small circle the Taylor remainder plus $|D(q_0)|$ is therefore below $|D'(q_0)|10^{-9}$. Rouché's theorem against $D'(q_0)(q-q_0)$ proves the first claim.

On the larger disc a uniform level perturbation costs at most $8\pi\,10^{-11}/\alpha^4$ in $D$. A displaced edge costs at most $|d_j|\pi\,10^{-12}/(\alpha^2\sqrt{0.005 c})$ because the damped volume density at $v$ is at most $\pi/(\alpha^2\sqrt{cv})$, from $4\pi s\sqrt{t^2-s^2}\,ds\,dt$ and $s\,ds=dv/(4\sqrt{cv})$. All shifted edges stay above $0.005$. The script bounds the sum of these errors, the Taylor remainder and the centre residual by $3.81\times10^{-7}$ in both cases, below the linear term at radius $10^{-6}$. For $v\ge60$ every $v^j e^{-v}$ here decreases, and even the absolute sum at 60 is below $10^{-12}$. This proves robustness, including restoration of the tail. The finite cutoff alone is not needed for these zeros.

## Theorem 2. Why refinement can be slow

Let $f$ be real and twice continuously differentiable on $[0,\infty)$, with $f,f',f''$ exponentially decreasing in absolute value at infinity and $f'(0)<0$. Assume the unsampled denominator satisfies $D(q)=\kappa q^2+o(|q|^2)$ with $\kappa>0$, uniformly on closed subsectors of the open right half-plane at zero. Both analytic profiles here qualify by the [exact two-list calculation](../named-problems/final-checks/typical-values/weak/upweak.md). Use a midpoint table on **all** cells, without a fixed cutoff. Define
$$
 A=\frac13\sum_{j=0}^\infty(\sqrt{j+1}-\sqrt j)^3>0,\qquad
 a=-\pi f'(0)A/\sqrt c.
$$
For all sufficiently small $h$ the table denominator has a pair of roots
$$
 q_\pm(h)=h^{3/8}(a/\kappa)^{1/4}e^{\pm i\pi/4}+o(h^{3/8}).
$$
In particular the growth rates of these two modes scale as the **three-eighths power** of the volume cell width. This is a different parameter from the square-root noise law in G13. This asymptotic does not require or give a numerical error bound at $h=0.01$.

**Proof.** Set $E_h(v)=f_{h,\infty}(v)-f(v)$. Taylor expansion in each cell gives
$$
 \int_0^\infty v^{-1/2}E_h(v)dv
 =h^{3/2}\sum_{j\ge0} f'(h(j+1/2))\int_0^1\frac{1/2-u}{\sqrt{j+u}}du+O(h^2)
 =h^{3/2}f'(0)A+o(h^{3/2}).
$$
The quadratic remainder is bounded by $C h^2e^{-b v}$ for some $b>0$. Direct integration gives each displayed summand of $A$ for the inner integral. The summands are $O((j+1)^{-3/2})$, so dominated convergence applies. This is the endpoint error in the very moment that Kaneko §6 warns must vanish. It comes from evaluating the kernel on a grid even when the input coefficients are exact.

On closed right-half-plane subsectors, $K_1(z)-1/z$ is bounded by $C|z|(1+\log^+(1/|z|))$ by [DLMF 10.31.1](https://dlmf.nist.gov/10.31.E1) at zero and the integral representation at infinity. Since $|E_h(v)|\le C h e^{-b v}$, the transform difference is
$$
 F_h(q)-F(q)=\frac{\pi}{\sqrt c\,q^2}\int_0^\infty v^{-1/2}E_h(v)dv
       +O(h(1+|\log |q||)).
$$
For $q=h^{3/8}w$, $h^{-3/4}D_h(q)$ tends locally uniformly to $\kappa w^2+a/w^2$ in $\Re w>0$. Its two simple roots there give the claim by Rouché's theorem. A fixed truncation at 60 is **not** covered as $h\to0$. For example a cutoff taken to infinity as $|\log h|^2$ (rounded to a cell edge) makes the tail negligible in these estimates.

## Does the prescribed layer excite a mode?

**Proposition.** For the exact midpoint tables at the released resolution, take the actual Poisson layer $0<t<1$, $|\mathbf x|<t$, with value one, no forced tip. For the Palm mean $m$ at a specified later receiver, its spatial integral $M(t)=\int m(t,\mathbf x)d^3x$ satisfies
$$
 \limsup_{t\to\infty} t^{-1}\log |M(t)|\ \ge\ \Re q_0-10^{-9}.
$$
Here we use the expanding future cone. A finite diamond of duration larger than $2t$ gives exactly the same field up to time $t$.

**Proof.** Put $L=\{0<t<1,|\mathbf x|<t\}$ and $j=\mathbf1_L(1-k*\mathbf1_L)$. For the prescribed Poisson layer,
$$
 m=(I-k*)^{-1}j=j+r*j,\qquad r=k+k*k+\cdots .
$$
One can derive this by integrating the last retarded step. Given an inserted predecessor, its field depends only on its past. The weight to the receiver uses only the open future interval, independent of that past. Its expectation is $\epsilon k$, cancelling the density. The same observation gives this identity for counts with their analytic averaged kernel. This is a consequence of causal ordering for this observable, not an identity for nonlinear statistics. The prescription gives $m=1$ in $L$. The solution is unique by iteration on finite cones. Absolute convergence follows by time ordering, and for large enough real Laplace discount the weighted $L^1$ kernel norm is less than one.

As $|k|<1$ and the largest intervening diamond in $L$ has volume $\pi/24$, $j\ge1-\pi/24$ inside $L$. Thus $J(q)=\int e^{-q t}j(t,\mathbf x)d^4x$ has positive real part at both certified roots since $|\Im q|<0.4$. The Laplace transform of $M$ is $J/D$ initially at large real part. If the claimed lower bound failed, the transform would be holomorphic through a certified root by absolute convergence, contradicting $D\widehat M=J$ by analytic continuation.

## A stronger fixed-receiver consequence

For the exact finite tables in Theorem 1 write $\alpha_*$ for the largest real part of a zero in the open right half-plane. Then at **each fixed spatial location**,
$$
 \limsup_{t\to\infty}t^{-1}\log |m(t,\mathbf x)|=\alpha_* .
$$
The location may also vary over a fixed bounded ball. This concerns the absolute value of the **mean field**. The analytic volume and count kernels instead have $m(t,\mathbf x)=O(t^{-5})$ there by the [G13 mean resolvent bound](../../papers/gravity/gravity-13/supplement/MEAN.md) and its [two-list extension](../named-problems/final-checks/typical-values/weak/upweak.md), using compact $j$.

**Proof.** The finite sum for $F$ is $O(|q|^{-2})$ on $\Re q\ge\sigma>0$, since $|K_2(qs_j)|\le K_2(\sigma s_j)$ for $s_j>0$. Thus there are finitely many zeros in any such half-plane and a rightmost set exists. At a zero $1\le8\pi/(\Re q)^4$, so $\alpha_*\le(8\pi)^{1/4}$. Write $A(t)=\int (r-k)(t,\mathbf x)d^3x$. Its Laplace transform is $F^2/D$, with poles at every zero of $D$. Move the vertical inversion contour from large real part to a positive $\sigma<\alpha_*$ separating the rightmost poles from all others. Horizontal edges vanish and the remaining integrals for $A,A',A''$ are $O(e^{\sigma t})$ by the $O(|q|^{-4})$ decay of $F^2/D$. A pole $q_j$ of multiplicity $m_j$ contributes $e^{q_j t}P_j(t)$ to $A$, with $P_j$ of degree $m_j-1$ and nonzero leading coefficient $p_j$.

The radial kernel $w(s)=(r-k)(s,\mathbf0)$ is continuous inside the cone by convolution of locally bounded kernels and local uniform convergence. Changing spatial radius to squared proper time gives
$$
 A(\sqrt u)=2\pi\int_0^u (u-v)^{1/2}w(\sqrt v)dv,\qquad
 w(t)=\frac1{2\pi^2}\int_0^t
 \frac{A''(s)/s-A'(s)/s^2}{\sqrt{t^2-s^2}}ds.
$$
For the inverse, convolve the first identity in $u$ with $u^{-1/2}$ on the positive axis. The result is $\pi^2\int_0^u(u-v)w(\sqrt v)dv$. Differentiate twice, moving the derivatives onto $A(\sqrt{\cdot})$. There are no initial terms. Below the first cell boundary all local steps have constant weight, hence $w$ has a convergent series in $t^4$ starting at order $t^4$ by scaling each chain and using time ordering. Thus $A$ starts at order $t^7$ with differentiated series there.

Put $m_* = \max_j m_j$ over the rightmost poles. In the second integral use the residue expansion only on $t/2\le s\le t$, putting $u=t-s$. The rest is exponentially smaller by the bounds already established. The top power in $A''$ gives
$$
 w(t)=t^{m_*-5/2}\left(\sum_{j:m_j=m_*}
 p_j(q_j/(2\pi))^{3/2} e^{q_j t}+o(e^{\alpha_*t})\right).
$$
Indeed after division by the displayed power and $e^{\alpha_*t}$ the integrand terms are bounded by $C e^{-\alpha_*u}u^{-1/2}$ for the pole contributions. Their leading integrals use $\int_0^\infty e^{-q_j u}u^{-1/2}du=\sqrt{\pi/q_j}$ on the principal branch. The term with $A'$ is one power smaller. Since $k$ vanishes at large proper time, the same asymptotic holds for $r$. Convolving with compact $j$ multiplies each leading coefficient by $J(q_j)$ because the proper delay from $(s,\mathbf y)$ is $t-s+O(t^{-1})$ uniformly for bounded receiver positions.

To exclude even a high-frequency cancellation in $J$, put $b(t)=\int j(t,\mathbf x)d^3x/(4\pi/3)$ on $0<t<1$. Then $b(t)=t^3-\int_0^t k_0(s)(t-s)^3ds$ with $|k_0(s)|=|\int k(s,\mathbf x)d^3x|\le4\pi s^3/3$. Hence $b(t)\le t^3(1+4\pi/420)$ and $b'(t)\ge 3t^2(1-4\pi/180)$. Since $3(1-4\pi/180)>(8\pi)^{1/4}(1+4\pi/420)$, $e^{-\alpha_*t} b(t)$ increases strictly from zero up to the left limit at 1. Its Fourier integral on $[0,1]$ cannot vanish. At nonzero frequency integration by parts leaves a boundary term whose modulus strictly exceeds the modulus of the integral of the derivative times the oscillation, by strict triangle inequality. At zero frequency positivity suffices. Thus every leading coefficient survives. Distinct frequencies have positive summed mean square for the finite trigonometric sum after taking off the real exponential, since the cross terms average to zero. This proves the limsup.

## Consequence for the terminal volume statistic

For a fixed finite midpoint table, the [terminal second-moment theorem](VOLUME.md) gives a useful distinction even at arbitrarily weak noise. Let $Z_T$ be any of its three finite-batch window amplitudes $K_T,H_T,A_T$, zero if unavailable. Then
$$
 \lim_{\epsilon\downarrow0}\lim_{T\to\infty}
 \frac{\log\mathbb E Z_T^2}{2T}=\alpha_*>0.
$$
In contrast, for exact analytic volumes the corresponding rate tends to zero like $c_*\sqrt\epsilon$.

Indeed the point mean response for an inserted unit source is $\epsilon r$ in the notation above. With $G(s)=\int r(x)^2 e^{-s x^0}d^4x$, the inner limit equals $\frac12\inf\{s>0:\epsilon G(s)\le1\}$. The radial bound just proved gives $G(s)<\infty$ whenever $s>2\alpha_*$ by integrating on spatial balls of radius $x^0$. If $G(s)$ were finite for $s<2\alpha_*$, Cauchy–Schwarz would make the Laplace transform of $r$ holomorphic for $\Re q>s/2$. There it would have to satisfy $D\widehat r=F$ by continuation from large real part, impossible at a rightmost zero of $D$ where $F=1$. Thus the inner rate is at least $\alpha_*$ at every fixed $\epsilon$, and every strictly larger rate is an upper bound for sufficiently small $\epsilon$. The argument requires no assumption on $G(2\alpha_*)$. It concerns a second moment and does not establish typical growth for volume weights.

## Limits and the next test

A growing ensemble mean can coexist with large cancellations of tube medians, large scatter or a long initial transient. The count evolution does not use this lookup. The matched simulation comparison must therefore keep three columns separate, namely counts, exact volumes and the table. The roots here do not establish the first visible crossover of any finite statistic, nor do they identify the largest pole numerically. A useful follow-up is to bound finite-time forcing and the size of the table bias on the measured windows while refining the grid on identical points.
