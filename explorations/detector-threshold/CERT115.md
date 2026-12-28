# Certifying duration at a finite density

D115 · 27 December 2026 · [Failure tests](PLAN114.md) · [Search](PRIOR115.md) · [Characteristic functions](COSPRIOR115.md)

**Result conditional on the [uniform scan estimate](UNIFORM115.md).** A terminating search gives one finite density, one frequency and a finite number of independent readings sufficient to estimate squared rms duration to any prescribed absolute accuracy with any prescribed confidence over the class below. It uses five ordinary settings. Common additive noise need not be Gaussian or have a known variance. Configuration integration in this proof can be prohibitively expensive. We have no practical value for the density of onset.

## Inputs and settings

Use [SCAN105](SCAN105.md) at $R=4$, with $F=bH$ odd on the real line, supported on $[-A,A]$ with $0<A<3/2$, $a_j=\int s^j F^2$, $a_0\ge E>0$, and known bounds $M$ on the essential suprema of all weak derivatives of orders zero through 37. Take rational bounds, error $h>0$ and failure probability $0<p<1$. The target is $r=a_2/a_0\in[0,A^2]$. Small-scale oscillations at fixed energy as in [LIMIT105](LIMIT105.md) violate this derivative budget.

Take integer $X$ tending to infinity, $T=2^X$, $\ell^2=X/T^3$, $\rho=\ell^{-4}$. Thus $L=T/X$ and the logarithmic band applies. Use the exact nominal G21 chain reading at intensity $\rho(1+F(t-2)P/X)$ with $P=4(z^2-y^2)$ on a fixed rational box enclosing all five hulls. Start above $2(M+1)\sup |P|$ on the box, using a rational upper bound. Each independent realisation gives one observed value $Y_i=S_i+Z_i$. Noise is independent of the process and fresh between readings. Assume a common noise law up to additive offsets fixed within each setting, with variance at most a supplied computable finite upper bound $D_X$. Use rational upper bounds for it.

For a vector $v$ in the order $x(0),x(\sqrt l),x(1),y(0),y(\sqrt t)$ put
$$
 U_s=(v_{x(\sqrt s)}-v_{x(0)})/s,\quad W=(v_{y(\sqrt t)}-v_{y(0)})/t,\qquad
 L_0 v=\frac{U_l-U_1}{B(1-l)},\quad L_2 v=\frac{W-eU_1}{2Bu}.
$$
Here $l=1/2$, $u=9/25$, $B=3-u$, $e=1-u/2$, $t=e(1+4\mu)-6\mu$. The aperture moment $\mu$ is computable by integrating the specified compact smooth pulse. Positivity of $t$ follows from $\mu\le1/4$. Both rows sum to zero. Fix rational upper bounds $K_j\ge\|L_j\|_1$. With $V_i=\mathrm{Var}(S_i)$, $L_j V=(\alpha\sigma_0^2/X)a_{j,X}$. Neither $\sigma_0$ nor $\alpha$ enters the experiment.

## A bounded measurement

Given a positive dyadic frequency $w$, form
$$
 c_i(F)=1-\mathbb E\cos(w(S_i-S_i')),\qquad
 d_i(F)=1-\mathbb E\cos(w(Y_i-Y_i')),
$$
where the prime denotes an independent copy. Then $d=(1-g)\mathbf1+gc$ with $g=|\mathbb E e^{iwZ}|^2\ge 1-w^2D_X$ by the bound on $1-\cos$ applied to the noise difference. Require $w^2D_X<1/2$. Thus $L_jd=gL_jc$. This identity removes the common noise from the population ratio exactly. Different characteristic function magnitudes across settings are outside this argument.

Search for $X,w$ and a strictly positive rational $m$ such that **every** admissible $F$ satisfies
$$
 L_0c>m,\qquad |L_2c-rL_0c|<(h/2)L_0c .                 \tag{1}
$$
For a fixed sufficiently large $X$, the uniform estimate gives $\inf L_0V>0$ and ratio error below $h/4$. At that fixed $X$, $c_i/w^2\to V_i$ uniformly as $w\downarrow0$. The Taylor error is at most $w^2\mathbb E(S_i-S_i')^4/24$ after division. At fixed parameters there are at most $2^k$ chains on $k$ points with bounded nominal weights per edge and bounded windows. The count is dominated by a Poisson variable of bounded mean for this box, so fourth moments are finite uniformly over $F$. No uniform fourth moment across densities is used. Thus (1) holds with strict slack for some triple.

Estimate $d$ by averages over $n$ independent pairs per setting. Choose positive rational $\eta$ with
$$
 K_0\eta<m/4,\qquad (K_2+A^2 K_0+hK_0)\eta<hm/4 .
$$
Take $n\ge 2\log(10/p)/\eta^2$ rounded up. Each observation lies in $[0,2]$, so by Hoeffding's inequality the probability of any coordinate error greater than $\eta$ is at most $10e^{-n\eta^2/2}$. On the good event $L_0d>m/2$ and $L_0\widehat d>m/4$. Moreover
$$
 |L_2\widehat d-rL_0\widehat d|
 \le (h/2)L_0d+(K_2+A^2K_0)\eta < h L_0\widehat d .
$$
Return $L_2\widehat d/\max(m/4,L_0\widehat d)$ clipped to $[0,A^2]$. The [review](REFCERT115.md) gives this continuous convention and the tolerance for rounding. This proves the promised error bound using $10n$ independent realisations. One may reserve half the coordinate error for numerical evaluation by replacing $\eta$ by $\eta/2$ in the sample count. The rows and their application can likewise be enclosed to arbitrary precision using strict slack.

## A finite test of a proposed triple

A net of arbitrary Lipschitz functions would test too many profiles. Instead use finite outer approximations with two properties. They enclose the true class, and every sequence surviving refinement has a subsequence converging to a true member.

1. At mesh $q=2^{-k}$ enumerate odd nodal arrays on the real line, zero at $|s|\ge A$, with values in multiples of $b=q^{40}$ bounded by $M+b$. Only finitely many nodes are free. For each $1\le j\le37$ require every order-$j$ forward difference at mesh $q$ to be at most $Mq^j+2^jb$ in absolute value, including across the support boundary. Use the piecewise linear interpolant $f$. Keep a sup-norm radius $z=Mq+b$. Every admissible profile has such a rounded array by repeated integration of its weak derivatives. The radius follows from Lipschitz interpolation and rounding.
2. Compute $a_j(f)$ for $j=0,2$ exactly by polynomial integration on $[-2,2]$, using $k\ge1$. For a profile in this cell its two moments are within $4\cdot2^j(2M+b)z$ of these values. Intersect the energy interval with $[E,\infty)$ and drop empty cells. Divide intervals to enclose $r$.
3. The slopes are bounded by $M+2b/q$. Thus any sequence with $k\to\infty$ has a uniformly convergent subsequence by the common compact support. The limit is odd, supported as required and has energy at least $E$. Mesh differences of the interpolants are linear interpolations of the same differences of the arrays. Divide them by $q^j$, test against a smooth function of compact support and move differences to the test by translation. Since $2^jb/q^j\to0$, the limiting distributional derivatives have $L^\infty$ bound $M$. This proves the second property without deciding which cells actually contain admissible profiles.
4. Enclose $c_i(f)$ to absolute error $q$ as described below. Enlarge by $4\rho z\int_{\rm box}|P|/X$ using any rational upper bound for the integral. Indeed a common Poisson part couples two intensity laws with probability of a mismatch at most the integral of the absolute intensity difference. Pay twice for the two independent draws and a further factor two for the range of the cosine. This works directly for the exact inverse, whose kernels and count weights do not change when the points agree.
5. Use interval arithmetic for (1) including the rows to precision tending to zero. Require strict success for every retained cell. At a fixed triple with strict uniform slack this eventually succeeds. Otherwise a sequence of failing cells would have an admissible limit by step 3, all intervals would shrink to the corresponding values by step 4 and continuity, and that limit would violate the slack.

To implement step 4, condition on both point counts. Their means are integrals of piecewise polynomials. Truncate each count with total omitted probability below $q/4$ across the two draws, using Poisson tails or Markov's inequality. This contributes at most $q/2$. For each retained count pair integrate over labelled coordinates in both boxes, using the Poisson weight $e^{-\Lambda}\prod_i\lambda(x_i)/k!$ for each box with mean $\Lambda$ and density $\lambda$. Subdivide rational rectangles. Where an order comparison is undecided bound the measured function by $[0,2]$. Else compute the finite chain sum and cosine by interval arithmetic. The compact window bump is computable also at the support edges by its vanishing bound. The only order boundaries are null sets of finitely many nonzero polynomials. Under mesh refinement and increasing precision the total width tends to zero by bounded convergence for each fixed count pair. Stop when the remaining error is below $q/2$. This procedure needs no integration over the unknown read noise.

Enumerate $X,w,m,k$ together, for instance by increasing total code length, so one failing triple cannot block later ones. The strict success argument proves termination. The finite test itself, whenever it passes, requires no asymptotic hypothesis. Only guaranteed termination for this class uses the earlier wave estimates.

## Limit and open problem

This establishes a computable sufficient design, without an explicit affordable onset or optimality claim. The test uses all configurations in principle. Can one bound the two linear contrasts directly by a small number of signed integrals, with certified remainder, and obtain a useful numerical density? A common additive noise factor is essential for this particular cancellation. Quantisation or pose-dependent drift would need separate bounds.
