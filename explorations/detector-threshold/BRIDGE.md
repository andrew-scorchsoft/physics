# How much the radial cutoff costs at finite density

D58 · 27 December 2026 · Central projected renewal only

The [finite-size question](FINITE.md) isolates one replacement we can bound without simulating the detector. Keep the same damping on both sides. At longitudinal proper separation $32L$ in smearing units, replacing the radial integrals of the central steps by their infinite limits overestimates the projected density. The missing fraction of this infinite-limit prediction is **over 72% at $L=10$**, **under 22.7% at $L=100$** and **under 1.3% at $L=500$**. The calculation concerns the kernel between the two ends, integrated in two transverse dimensions. It does not bound the error for the whole detector.

## 1. An exact conditional representation

Use [CENTRE §2](CENTRE.md#2-the-projected-propagation-density). Put $u=t/L$, $b=\xi/L$, $d=\sqrt{u^2-b^2}$ for $u>|b|$, $q=\lambda_*d$, $z=L^2d^2$. Write $I_j$ for modified Bessel functions and introduce independent random variables $S_i$ with density

$$
 \frac{\pi}{2\lambda_*^2}r(\sqrt s)^2\,ds,\qquad s>0.
$$

Draw $k\ge0$ with probabilities $q^{2k}/(k!^2 I_0(2q))$. Given $n=k+1$, draw two independent uniform probability vectors $U,V$ on the simplex of $n$ nonnegative coordinates summing to one, independently of the $S_i$. Then

$$
 v_\parallel(t,\xi)=
 2\lambda_*^2 e^{-2\lambda_L u} I_0(2q)(1-\Delta),
 \qquad 1-\Delta=\Pr\{S_i\le zU_iV_i\text{ for every }i\le n\}. \tag{1}
$$

To see this, use null variables $u+b,u-b$ in each step. The factor $1-\delta$ in the renewal cancels the step normalisation. Including the Jacobian $1/2$, the density in the two positive null coordinates $x,y$ is $\lambda_*^2e^{-\lambda_L(x+y)}\Pr(S\le L^2xy)$. In its $n$-fold convolution the tilt is constant at fixed sums. Each coordinate has simplex volume equal to its total to the power $k$ divided by $k!$. Scaling the two simplices to sum one gives (1), restoring the Jacobian of two at the output. Dropping the feasibility condition is precisely the infinite radial replacement. This also gives a bounded-variable quadrature target at fixed displacement, even if evaluating the separate pulses is infeasible.

## 2. A uniform upper bound on the fractional loss

Let $m_s=\mathbb ES_i$, $N=\mathbb En=1+qI_1(2q)/I_0(2q)$, and set $g(x)=x(1-\log x)$ for $0<x<1$, continued by zero at zero and one on $[1,\infty)$. Then

$$
 0\le\Delta\le
 \frac{m_s}{z I_0(2q)}
 + N g\!\left(\frac{m_s\lambda_*^2}{L^2}(1+1/N)\right). \tag{2}
$$

For $k=0$ use Markov's inequality. For $k\ge1$ each coordinate has law $1-(1-W)^{1/k}$ with $W$ uniform on $[0,1]$, hence dominates $W/k$ under this coupling. The product of two independent uniforms has distribution function $g$. By a union bound at fixed $k$, then concavity, the failure probability is at most $n g(k^2 m_s/z)$. Average this term including $k=0$, where it is zero. Jensen's inequality with weights proportional to $n$ gives (2) since the series in (1) has $\mathbb E[nk^2]=q^2(N+1)$. In particular for $d\asymp X\asymp\log L$ the cost is $O((\log L)^2/L^2)$, with no normal approximation to the renewal.

## 3. A lower bound that detects a large error

Fix $k\ge1$ and put $c=1/z$. A sufficient condition for failure at one coordinate is $S_i>1$, $U_iV_i<c$. Define $p=\Pr(S>1)$ and $b_k=\Pr(U_1V_1<c\mid k)$. The chance of success at every coordinate is at most $(1-pb_k)^n$. Here is the dependence argument. After integrating out the independent $S_i$, the probability of avoiding the sufficient conditions is the expectation of a product of nonnegative functions $1-p\mathbf1_{U_iV_i<c}$ increasing in both inputs. Conditional on the first coordinate pair, the remaining vectors have independent uniform simplex laws scaled by $1-U_1$ and $1-V_1$. The expected product over any subset of those coordinates thus decreases in both first coordinates. Its covariance with the first factor is nonpositive because the first pair has independent components (apply the scalar opposite-monotonicity inequality twice by conditioning). Peel off one factor at a time by exchangeability, using the same unconditional law with fewer factors. This proves the bound.

For $c<1$ let $e_j=c^{j/96}$ for $0\le j\le96$ and $h_j=(1-e_j)^k$. For $U_1\le c$ the product fails the threshold almost surely. On $e_{j+1}<U_1\le e_j$ it suffices that $V_1<c/e_j$. Therefore

$$
 b_k\ge1-h_{96}+\sum_{j=0}^{95}(h_{j+1}-h_j)(1-h_{96-j}).
$$

Sum $1-(1-pb_k)^n$ against the probabilities in (1) for $1\le k\le89$, discarding only nonnegative contributions.

To enclose $p$, put $V=\pi s^2/24$ for $0\le s\le1$. On this interval $|f(\sqrt s)|<M=1.02$ for the one-step kernel of [MEAN](../smearing-limit/MEAN.md). Every step inside the associated diamond has proper time at most $\sqrt s$. Time ordering the intervening points in volume $V$ therefore gives $|r(\sqrt s)-f(\sqrt s)|\le M(e^{MV}-1)$. On 512 equal panels the script checks the bound on $f$ and integrates the squared majorant $(|f|+M(e^{MV}-1))^2$ from above by interval ranges. This gives $p>0.52$ and hence $\Delta>0.72$ at $d=32,L=10$.

## 4. A checked radial moment

Write $F$ for the transform of $f$ and $H=F/(1-F)$. By the [Bessel representation of the mean](../smearing-limit/MEAN.md#3-how-fast-the-regular-part-falls), $s r(s)$ in proper time is $-1/(2\pi)$ times the order-one Hankel transform of $m w(m^2)$, where $w(x)=-\Im H(-x+i0)/\pi$. The transform with kernel $J_1(ms)m\,dm$ preserves the squared norm in radial measure by planar Fourier Plancherel on angular mode one. Both norms are finite by the decay and small-argument bounds there. Thus

$$
 m_s=\frac\pi{\lambda_*^2}\int_0^\infty s^3r(s)^2\,ds
 =\frac1{8\pi^3\lambda_*^2}\int_0^\infty x[\Im H(-x+i0)]^2\,dx,
 \qquad 4.062<m_s<4.082.
$$

Run `python explorations/detector-threshold/certify_bridge.py` with python-flint 0.9.0 after the [spectral checks](SPECTRAL.md). The script uses the following bounds.

* Below $a=2^{-12}$ write $A_j$ for the log coefficients of $F$. Then $|\Im H|=|\Im F|/|1-F|^2$ is bounded by $\pi(\sum_{j=2}^{199}|A_j|a^{j-2}+10^{-40})/(0.404\kappa)^2$ by [MEAN §2](../smearing-limit/MEAN.md). Its coefficient majorant at 625 covers the discarded series even after dividing by $x^2$ on this interval. For $x>512$ use $|H|\le 2000 x^{-2}/(1-2000/512^2)$ from [SPECTRAL §2](SPECTRAL.md). The two tails together contribute less than 0.020 to the upper bound.
* In between, use the same analytic disc expansions as [SPECTRAL §3](SPECTRAL.md), centred on the upper lip, at radius $1.5$ times the panel half-width. Bound $|F|$ by the coefficient sum plus residual, and $|1-F|$ below by its centre modulus minus the nonconstant sum and residual. The analytic continuation of the imaginary part on a real interval is the difference between the continued function and its conjugate reflection divided by $2i$. The same bound on $|H|$ therefore controls it on the disc. The Bernstein ellipse of parameter $2.5$ fits. For an integrand bounded there by $B$, the error of the 32-node Gauss rule on $[-1,1]$ is below $16B(2.5)^{-64}$ by exactness through degree 63, positive weights and the geometric Chebyshev tail. Multiply by the panel half-width.
* As a separate numerical check the Bessel quadrature in [direct_mass.py](direct_mass.py) for the transform, with 1,250 panels of 22 nodes on $[10^{-5},625]$ for the outer spectral integral, gave $4.06207229$. The enclosure uses only the interval calculation.

## 5. Retaining the transverse displacement

Fix the longitudinal displacement above and a transverse shift $a$ in smearing units. For any bounded twice continuously differentiable $P$ with bounded derivatives, consider the weighted integral of $v(t,\xi,y)$ over $y\in\mathbb R^2$ with weight $P((a+y)/T)$. This includes the transverse overlap in [LOCATION](LOCATION.md). Divide by the prefactor $2\lambda_*^2 e^{-2\lambda_L u}I_0(2q)$ in (1). The result is exactly

$$
 \mathbb E\left[\mathbf1_{\mathrm{success}}\,
 P\left(\frac{a+\sum_i\sqrt{zU_iV_i-S_i}\,\omega_i}{T}\right)\right],
$$

where the integrand is zero on failure and the $\omega_i$ are independent uniform directions on the unit circle, independent of all preceding variables. Indeed, in each step the omitted transverse integral used polar coordinates. Its squared radius is the longitudinal proper time squared minus $S_i$, so retaining the angle gives this formula before convolution.

Replacing all $S_i$ by zero and dropping the indicator changes the normalised answer by at most

$$
 \|P\|_\infty\Delta+\frac{m_s N}{4T^2}\|\Delta_\perp P\|_\infty,
$$

where $\Delta_\perp$ denotes the two-dimensional Laplacian. Failure costs at most the first term. On success change one squared radius at a time, averaging its direction at fixed values of all other variables. The derivative of a circle average with respect to squared radius is one quarter the disk average of the Laplacian by the divergence theorem, including the limiting value at zero. Scaling gives $\|\Delta_\perp P\|_\infty/(4T^2)$. Sum the changes and use $\mathbb E\sum_i S_i=m_s N$.

The unresolved issue is the integrated relative error when the longitudinal displacement also varies and the ends come from the actual finite signed kernels. Even an exact propagation integral would leave the error in reducing the detector to the central path sum.

## 6. The logarithmic loss is real

For $d\asymp\log L$ the upper bound in (2) has the correct leading term,
$$
 \Delta=\frac{2m_s\lambda_*^2 (N+1)\log L}{L^2}
            +O(N/L^2). \tag{3}
$$
Here the comparison keeps the tilt fixed. This estimates only the loss from replacing the radial upper limits by infinity.

To prove the lower bound let $p_k$ be the probability of failure at a specified coordinate given $k\ge1$. Apply the decreasing conditional expectation argument of §3 to the actual success factors $\Pr(S_i\le zU_iV_i\mid U_i,V_i)$, which are increasing. The failure probability at fixed $k$ is at least $1-(1-p_k)^n\ge n p_k-(n p_k)^2/2$.

The density of $kU_i$ on $(0,1)$ is $(1-x/k)^{k-1}\ge1-x$. For two such independent variables, the region in the unit square of product below $r\le1$ has area $r(1-\log r)$, and the integral of either coordinate over it is at most $r$. Using $(1-x)(1-y)\ge 1-x-y$ gives probability at least $r(\log(1/r)-1)$, a valid bound also for $r>1$. Set $r=k^2S_i/z$ and average. By [the decay of the mean kernel](../smearing-limit/MEAN.md), $\mathbb E|S_i\log S_i|<\infty$. Hence
$$
 p_k\ge\frac{k^2}{z}
 \left[m_s\log(z/k^2)-m_s-\mathbb E(S_i\log S_i)\right].
$$

In the series of (1), $\mathbb E[k^2 f(k)]=q^2\mathbb E[f(k+1)]$ by shifting the index. In particular $\mathbb E k^j=O(q^j)$ for every fixed positive integer $j$ as $q\to\infty$, by induction starting with $\mathbb E k\le q$. Also $N\asymp q$ by $(\mathbb E k^2)^2\le\mathbb E k\,\mathbb E k^3$. In the lower bound write $\log(z/k^2)=2\log L-2\log\lambda_*-2\log(k/q)$, using $\log(k/q)\le k/q$ to bound the subtracted contribution. Averaging $np_k$ over $k\ge1$ gives at least the leading term of (3) minus $O(N/L^2)$.

Finally $p_k\le g(k^2m_s/z)\le Ck^2\log L/z$ by §2 since $\log z=O(\log L)$. Thus the squared term costs at most $O(q^6\log^2 L/z^2)=o(N/L^2)$. Expanding (2) proves the matching upper bound. The integrated error with varying displacement and the original signed ends remains open.
