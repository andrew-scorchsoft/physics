# A changed count inside the inverse

D49 · 27 December 2026 · Auxiliary estimate

One inserted point changes an interval count on an edge. The field arriving at the edge may already contain fine scale fluctuations. The field leaving it propagates again. Taking absolute values before doing the angular integral loses a power of the duration at every such insertion.

Use $x^2=(x^0)^2-|\mathbf x|^2$, and write $a,b\succ0$ for future timelike vectors. Let $L\ge1$, $r(d)=r(\sqrt{d^2})$ on the future cone and zero elsewhere, and assume

$$
\int_0^\infty(1+c)|r(\sqrt c)|\,dc<\infty,\qquad
|r|\le C,\qquad
|g(p)|\le C e^{-\gamma p^2},\qquad
\int_0^\infty p^2g(p)\,dp=0 .
$$

These hold by [the mean calculation](MEAN.md) and the moment in [the receiver estimate](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/smearing-limit/TERMINAL.md). In particular $g(p)$ is the derivative of the step with respect to **volume**, evaluated at volume $\pi p^2/24$. Canli already uses this scalar moment in a single action calculation, as discussed in [the search](https://github.com/andrew-scorchsoft/physics/blob/6a5ceeac30240219982afbe9419f3014f6948c41/explorations/smearing-limit/PRIOR.md).

## Claim

Put $z$ at the inserted point and $z+X$ at the output. For any $H\in L^2(\mathbb R^4)$,

$$
\left\|\int_{a,b\succ0}
 H(z-a)g((a+b)^2)\,r(X-b)\,
 e^{-(a^0+X^0)/L}\,d^4a\,d^4b\right\|_{L^2_{z,X}}
 \le C L\|H\|_2 . \tag{1}
$$

The direct term with $r$ replaced by a Dirac mass is treated separately in [the variance proof](PROOF.md). The constants are independent of the frequency of the incoming field.

## 1. Take the Fourier transform in the mark position

At real frequency $\xi$ replace $H(z-a)$ by $e^{-i\xi\cdot a}$ in the integral, using Euclidean Fourier pairing. Call the resulting kernel $K_\xi(X)$. By Plancherel it suffices to bound its $L^2_X$ norm uniformly. One can start with Schwartz input. At fixed future timelike $X$, $0\prec b\prec X$ is bounded, and the damping in $a$ gives absolute convergence. Elsewhere the kernel vanishes almost everywhere.

Write $\mu=\sqrt{X^2}$. Retain the factor $e^{-X^0/L}$ in the lab frame and do the integrals in the rest frame of $X$. Write $t,s$ for the rest-frame time of $a$ and its invariant square. Its spatial radius is $d=\sqrt{t^2-s}$. The remaining exponential, including the Fourier phase, has spherical average

$$
 Q(t,s)=e^{-\alpha t}\frac{\sinh(\beta d)}{\beta d},\qquad
 \beta^2=\mathbf u\cdot\mathbf u
$$

where $-\alpha t+\mathbf u\cdot\mathbf a$ is the exponent in this frame and the square is bilinear. The formula follows by analytic continuation of the spherical integral, with the removable value at zero. The real damping covector is timelike, so $|\Re\mathbf u|\le\Re\alpha$. Also $|\Re\beta|\le|\Re\mathbf u|$ by squaring and using $|\mathbf u\cdot\mathbf u|\le\sum |u_i|^2$. Hence $|Q|\le1$ and $|d\,\partial_d Q|\le2$ by the expression with $\cosh(\beta d)$. Integrating for $d\ge t/2$ and using the trivial bound otherwise gives

$$
 |Q(t,s)-Q(t,0)|\le C s/t^2 . \tag{2}
$$

This uniformity in the boost and in $\xi$ is essential.

## 2. Count the allowed area at fixed squared duration

Set $c=(X-b)^2$, $\sigma=b^2$, and let $u=(\mu^2+\sigma-c)/(2\mu)$ and $B=\sqrt{u^2-\sigma}$ be the time and radius of $b$ in this frame. The measure in $b$ is $B\,dc\,d\sigma\,d\Omega_b/(4\mu)$ and in $a$ it is $d\,dt\,ds\,d\Omega_a/2$. Integrating the angle of $b$ relative to $a$ with the variable $p=(a+b)^2$ contributes $dp/(2Bd)$ times the azimuth. Thus up to an absolute constant,

$$
 K_\xi(X)=\frac{e^{-X^0/L}}{\mu}
 \int_0^{\mu^2}r(\sqrt c)\,dc
 \int_0^\infty dt\int_0^\infty g(p)\,\mathcal A(t,c,p)\,dp ,
$$

where $\mathcal A$ integrates $Q(t,s)\,ds\,d\sigma$ over the allowed pairs. All changes of order here can be made at fixed $X$ with the original exponential damping.

Put $D=(\mu^2-c)/\mu>0$ and parametrise the two null components of $b$ by

$$
 v=u-B,\qquad w=u+B=\mu-\frac{c}{\mu-v},\qquad
 0\le v\le\mu-\sqrt c,\qquad \sigma=vw .
$$

We have $v\le w\le D$, $-1\le w'\le0$ and $0\le d\sigma/dv\le D$. With $l=t+d$, the range of $p$ is exactly

$$
 (l+w)(v+s/l)\le p\le(l+v)(w+s/l),\qquad 0\le s\le t^2 .
$$

Except on null sets the parametrisation is regular. For $A=tD/(2t+D)^2$ we claim

$$
 \left|\mathcal A(t,c,p)-Q(t,0) A p^2\right|
 \le C A p^2\,\frac{p}{tD}. \tag{3}
$$

Indeed, let $\delta=p/(tD)$. For $\delta$ smaller than a fixed sufficiently small constant, the lower endpoint forces $v\le p/t$ and then $w=D+O(v)$, $d\sigma/dv=D+O(v)$. It also forces $s\le Cpt/(t+D)$. Thus $l=2t(1+O(\delta))$, the upper endpoint exceeds $p$ and the lower one is
$(2t+D)(v+s/(2t))(1+O(\delta))$. These approximations also hold throughout the comparison triangle
$(2t+D)(v+s/(2t))\le p$ enlarged by a factor $1+C_0\delta$ for fixed large $C_0$ and sufficiently small $\delta$. The enlarged triangle stays inside $s<t^2$, $v<\mu-\sqrt c$ since $\mu-\sqrt c\ge D/2$. The exact domain therefore lies between the shrunk and enlarged triangles. Their areas differ by a relative $O(\delta)$. The unperturbed triangle with measure $D\,ds\,dv$ has area $Ap^2$. Equation (2) bounds the change of the integrand by $O(\delta)$, proving (3) in this case.

For larger $\delta$ it suffices to bound the actual area by $C A p^2$. If $t\ge D$, use $s\le p$, $v\le p/t$ and $d\sigma/dv\le D$. If $t<D$, use $s\le t^2$, $\sigma\le p$ and $p\ge \mathrm{const}\cdot tD$. These bounds give the claim in both cases.

## 3. Use the signed moment before summing over times

The triangle contribution at each $t,c$ integrates to zero in $p$. Use this at each fixed $t$ before integrating over $t$. The residual in (3) integrates against $|g|$ to at most $C/(2t+D)^2$. For $D\ge1$ this costs $C/D$ after time integration. For $D<1$ use that estimate for $t\ge1$, and for $t<1$ simply bound the actual area by $t^2p$. Consequently

$$
 |K_\xi(X)|\le
 \frac{C e^{-X^0/L}}{\mu}
 \int_0^{\mu^2}\frac{|r(\sqrt c)|}{1+(\mu^2-c)/\mu}\,dc
 \le C e^{-X^0/L}\min(\mu,\mu^{-2}).
$$

For small $\mu$ use boundedness of $r$. For large $\mu$ split at $c=\mu^2/2$, using the first absolute moment in $c$ on the upper part. Finally, at fixed lab time $X^0$ the radial spatial measure is bounded by $2\pi X^0\,d(\mu^2)$. The square of the last minimum is integrable in $\mu^2$. This gives $\|K_\xi\|_2^2\le C L^2$, proving (1).
