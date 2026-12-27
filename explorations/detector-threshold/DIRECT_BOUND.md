# The direct count change has an exact squared norm

D58 · 27 December 2026 · Exact reduction and computer-assisted bound

For the direct term $Q(Y)$ of [the endpoint profile](PROFILE.md#1-fixed-step-variables-and-the-limiting-squared-mass), include the exterior tilt in the measure. Then

$$
 3.891443349 < \|Q\|^2
 = 2\pi\int_0^\infty u e^{-2\lambda_* u}\int_0^\infty Q(Y)^2\,ds\,du
 < 3.891443362.
$$

This bounds one diagonal entry in [the real-space calculation](DIRECT.md). The full signed mass also contains the visit, the propagated change and three cross terms.

## 1. Order the two scale factors

Take $s=Y^2$, $c=\pi/24$ and $k(V)=e^{-V}\sum_{j=0}^5 b_j V^j/j!$ with the [exact six-layer coefficients](../smearing-limit/MEAN.md#1-which-inverse-and-which-sign). Set

$$
 H(y)=\int_y^\infty(z-y)k'(cz^2)\,dz,\qquad
 Q(Y)=\frac\pi2\int_1^\infty (1-1/A)e^{-\lambda_*u(A-1)} H(As)\,dA .
$$

The second formula follows from [the null coordinates](DIRECT.md#integrating-out-the-boost) with $b=Y$ and $A=1+j$. Squaring gives a second scale $B$. The time integral gives $1/[\lambda_*^2(A+B)^2]$. Double the contribution of $A\ge B$, set $r=B/A$ and put $y=As$. Then $dB\,ds=dr\,dy$ at fixed $A$. The scale integral reduces to

$$
 \int_{1/r}^\infty (1-1/A)(1-1/(rA))\frac{dA}{A^2}
 =\int_0^r(1-t)(1-t/r)\,dt=\frac{r(3-r)}6.
$$

These steps also apply with absolute values by Tonelli. The resulting integral is finite since $H$ is bounded and integrable by Gaussian decay. Thus

$$
 \lambda_*^2\|Q\|^2
 = \pi^3\int_0^1 \frac{r(3-r)}{6(1+r)^2}
      \int_0^\infty H(y)H(ry)\,dy\,dr . \tag{1}
$$

## 2. Three terms suffice for the inner integral

Write $H(y)=h(\sqrt c\,y)/c$ and $E(r)=\pi^{-1/2}\int_0^\infty h(t)h(rt)\,dt$. The inner integral in (1) is $\sqrt\pi\, c^{-5/2}E(r)$. Let $(z)_j$ be the rising factorial and $P(z)=\sum_j b_j(z)_j/j!$. The Mellin transform of $h$ for $\Re p>0$ is

$$
 M(p)=\int_0^\infty t^{p-1}h(t)\,dt
 =\frac{1}{p(p+1)}\int_0^\infty w^{p+1}k'(w^2)\,dw
 =-\frac{\Gamma(p/2)P(p/2)}{4(p+1)} .
$$

For the last equality substitute $V=w^2$ and integrate by parts. On $0<\Re p<1$ the transform of $E$ is $M(p)M(1-p)/\sqrt\pi$. All interchanges are absolute by boundedness at zero and Gaussian decay of $h$.

With

$$
 (a_2,a_3,a_4)=\left(
 \frac{504735340025}{605264295264},
 -\frac{2742920489925}{807019060352},
 \frac{30685104450}{6304836409}\right)
$$

the following is a polynomial identity, checked over the rationals in [certify_direct.py](certify_direct.py).

$$
 P(p/2)P((1-p)/2)
 =8(p+1)(2-p)\sum_{n=2}^4 a_n
 \frac{(p/2)_n((1-p)/2)_n}{(1/2)_{2n}} .
$$

The beta integral gives the Mellin transform of $r^{2n}(1+r^2)^{-2n-1/2}$ as
$\Gamma(p/2+n)\Gamma((1-p)/2+n)/(2\Gamma(2n+1/2))$. The identity therefore gives

$$
 E(r)=\sum_{n=2}^4 a_n\frac{r^{2n}}{(1+r^2)^{2n+1/2}}. \tag{2}
$$

Indeed, equality on $\Re p=1/2$ is Fourier uniqueness in $\log r$ after multiplication by $r^{1/2}$. Both sides are continuous for $r>0$.

## 3. Elementary integration and the enclosure

For term $n$ put $r=\tan\theta$, $x=\sin\theta\cos\theta$, $v=\cos\theta+\sin\theta$ and $w=\cos\theta-\sin\theta$. Write $j=2n-1$. Including the weight in (1), the integrand in (2) without $a_n$ becomes

$$
 \frac{x^j}{12v^2}\big[(4x-1)v+(1-2x)w\big]d\theta .
$$

Now $dw=-v\,d\theta$, $dv=w\,d\theta$ and $2x=1-w^2=v^2-1$. Integrating the two pieces separately gives

$$
 J_n=\frac1{12\cdot 2^j}\left[
 \int_0^1\frac{(1-w^2)^j(1-2w^2)}{2-w^2}\,dw+
 \int_1^{\sqrt2}\frac{(v^2-1)^j(2-v^2)}{v^2}\,dv\right].
$$

Polynomial division leaves constant multiples of $(2-w^2)^{-1}$ and $v^{-2}$, with integrals $\log(1+\sqrt2)/\sqrt2$ and $1-1/\sqrt2$. Hence

$$
 \begin{aligned}
 \lambda_*^2\|Q\|^2 &= 1152\sqrt6\,\pi\sum_{n=2}^4 a_n J_n,\\
 \sum_{n=2}^4 a_n J_n
 &= -\frac{19161059389145}{929685957525504}
 +\frac{5157172207735\sqrt2}{464842978762752}
 +\frac{2792773997825\sqrt2\log(1+\sqrt2)}{619790638350336}.
 \end{aligned}
$$

The script uses exact rational arithmetic up to this point and 160-bit Arb balls for the final evaluation. It gives $\lambda_*^2\|Q\|^2=6.171427823130323323408282\ldots$. The interval at the top uses [the G21 rate enclosure](../../papers/gravity/gravity-21/README.md) $1.259323971\le\lambda_*\le1.259323973$.

## Independent numerical check

Run from the repository root with python-flint 0.9.0. The second command also needs NumPy and SciPy.

~~~sh
python explorations/detector-threshold/certify_direct.py
python explorations/detector-threshold/certify_direct.py --check
~~~

The extra calculation integrates the response **before** squaring it. In the defining norm set $\sigma=\sqrt c\,s$, $p=\lambda_*u/\sigma$, $q=1/(1+p)$, $\sigma=qz$ and $A\sigma=qa$. This gives

$$
 \lambda_*^2\|Q\|^2
 =\frac{\pi^3}{2c^{5/2}}\int_0^1(1-q)\,dq
 \int_0^\infty\left[\int_z^\infty (1-z/a)e^{-(1-q)a} h(qa)\,da\right]^2 dz .
$$

Expand $k'$ directly and evaluate $h$ using upper incomplete gamma functions. Use Gauss–Legendre quadrature in $q,\sqrt z,\sqrt{a-z}$ with the last two variables cut off at 8. Orders 48 and 80 in each variable give $6.171427889767$ and $6.171427823089$. Only the exact formula and ball evaluation enter the bound.
