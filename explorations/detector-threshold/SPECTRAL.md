# Certifying the endpoint effect in two spectral coordinates

D58 · 27 December 2026 · Computer-assisted proof

For the six-layer coefficients let $\lambda=\lambda_*$ and write $m$ for the squared norm in [PROFILE (3)](PROFILE.md), $c_1$ for the real inner product with the visit alone in the same measure. We obtain

$$
 5.23<m<5.46,\qquad 1.12<c_1<1.23 .
$$

The [real-space quadrature](DIRECT.md) gives about 5.325 and 1.171. Its truncation is independent of the proof below. We use [the interval for $\lambda$](https://github.com/andrew-scorchsoft/physics/blob/d8e8f809894b9726aeef03cba74a2609ae9c9f3b/explorations/named-problems/final-checks/typical-values/weak/upweak_enclose.md) and [the exact direct square](DIRECT_BOUND.md). Reproduce with python-flint 0.9.0, without disabling assertions.

~~~sh
python explorations/smearing-limit/check_mean.py
python explorations/detector-threshold/certify_direct.py
python explorations/detector-threshold/certify_mass.py
~~~

## 1. Turning a cone convolution into multiplication

For a future vector $b$ use a fixed null coordinate $u=b^0+b^1>0$ and $s=b^2>0$. Lorentz transformations preserving this null coordinate can set the transverse components to zero. In [the rest-frame expression](PROFILE.md#1-fixed-step-variables-and-the-limiting-squared-mass) the damping on an earlier vector $a$ uses the same null functional, which takes value $u$ on the whole step. Thus the limiting bracket there, before the exterior exponential, is the function

$$
 C=r+Q+r*Q,\qquad
 Q(u,s)=\frac{\pi}{2}\int_0^\infty \frac{j}{1+j}
           e^{-\lambda uj} H((1+j)s)\,dj ,
 \qquad H(l)=\int_l^\infty (v-l) k'(\pi v^2/24)\,dv .
$$

Here $r$ in a function of $s$ means $r(\sqrt s)$, and the star denotes ordinary four-dimensional causal convolution. The formula for $Q$ is derived in [DIRECT](DIRECT.md). The squared norm of an untilted profile $g$ is $2\pi\int u e^{-2\lambda u}|g(u,s)|^2\,du\,ds$. In particular $\|r\|^2=1$ by the definition of $\lambda$.

For $\Re\alpha,\Re p>0$ take
$$
 \widehat g(\alpha,p)=\int_0^\infty\int_0^\infty
    e^{-\alpha u-ps/u}g(u,s)\,ds\,du .
$$

Let $F$ be the scalar spacetime Laplace transform in [MEAN](../smearing-limit/MEAN.md) and $f(s)=k(\pi s^2/24)$ in squared proper time. Integration of the transverse coordinates of an invariant kernel against the covector with exponent $-\alpha b^+-p b^-$ gives
$\widehat f=(2p/\pi)F(4p\alpha)$.
For a non-invariant kernel depending on $u,s$ the same change of variables gives the same conversion factor between its full Laplace transform and its hat transform. Indeed $b^-=(s+|\mathbf b_\perp|^2)/u$ and the volume measure is $du\,ds\,d^2 b_\perp/(2u)$. Hence $\widehat{g_1*g_2}=(\pi/(2p))\widehat g_1\widehat g_2$. These statements hold first for positive real parameters, then by analyticity. The transforms of $r$ are justified by its absolute moment bound, and those of $Q$ by its Gaussian integral and the exponential damping. The same argument applied to absolute values legitimises the convolution.

Integration by parts gives $H(l)=-(12/\pi)l\int_l^\infty f(v)v^{-2}\,dv$. Insert this into $\widehat Q$, set $w=s/u$, $v'=uj$ and then $Z=u+v'$, $\eta=v'/Z$, $x=wZ/v$. The factor $w v'\,du\,dv'\,dw/v^2$ becomes $\eta x\,dZ\,d\eta\,dx$. Therefore with $q=4p\alpha$, $q_0=4p\lambda$,
$$
 \begin{aligned}
 \widehat Q&= -6\int_0^1\int_0^1 \eta x\,
   \widehat f((1-\eta)\alpha+\eta\lambda,xp)\,dx\,d\eta
      =-\frac{2p}{\pi}\,\mathcal H(q,q_0),\\
 \mathcal H(q,q_0)&=6\int_{\xi+\zeta\le1,\ \xi,\zeta\ge0}
       \zeta F(\xi q+\zeta q_0)\,d\xi\,d\zeta .
 \end{aligned}
$$
Use $\xi=x(1-\eta)$, $\zeta=x\eta$. In particular this is an average of $F$. Write
$$
 G(z)=\frac{z^2}2\int_0^1(1-v)^2 F(vz)\,dv,\qquad
 G''(z)=\int_0^1 v^2 F(vz)\,dv .
$$
By integrating the second derivative along the segment and changing back to $x,\eta$,
$$
 \mathcal H(q,q_0)=6\,\frac{G(q)-G(q_0)-(q-q_0)G'(q_0)}{(q-q_0)^2}.
$$

## 2. The norm and its tails

Take $\alpha=\lambda+i\omega$, $p=ik$ in the boundary limit from $\Re p>0$. With $w=s/u$, Plancherel in $(u,w)$ acts on $u e^{-\lambda u}g(u,uw)$. The squared norm above equals $(2\pi)^{-1}\int|\widehat g|^2\,d\omega\,dk$. This boundary passage holds in $L^2$ by dominated convergence on the original side, using PROFILE for $C$, DIRECT_BOUND for $Q$, and the radial integral for $r$. The transform expressions have pointwise limits off $k=0$, identifying the $L^2$ limits.

After extracting the common factor $2p/\pi$, using conjugation symmetry and putting $t=-4k\omega$, $y=4\lambda k$ on $k>0$, the three profiles and measure become
$$
 R=\frac{F(q)}{1-F(q)},\qquad
 -\mathcal H,\qquad
 A=\frac{F(q)-\mathcal H}{1-F(q)},\qquad
 d\mu=\frac{y\,dt\,dy}{16\pi^3\lambda^2},\quad
 q=t+iy,\quad q_0=iy .
$$
Here $t$ is spectral, not lab time. Thus $m=\int |A|^2d\mu$, $c_1=\int\Re(A\overline R)d\mu$. In these units $\int|R|^2=1$ and $\int|\mathcal H|^2$ is the [known direct square](DIRECT_BOUND.md).

We use uniform bounds on the closed upper half-plane with boundary values from above,
$$
 |F|\le4,\qquad |z^2F|\le2000,\qquad |G'|\le8,\qquad
 |1-F|\ge0.02\quad(|z|\ge1/4).
$$

For $1/4\le|z|\le625$ on the real axis, the script checks all four bounds on both signs by subdividing and enclosing the convergent series. Near zero [MEAN §2](../smearing-limit/MEAN.md) gives $|1-F-\kappa z|\le0.596\kappa|z|$. This also suffices at the inner circular boundary for the last bound. For $|z|\ge625$ use the rotated Bessel integral in MEAN with $\theta=\pi/10$, separating the constant $b_0$ which gives $8\pi b_0/z^2$. The remaining polynomial times exponential differs from $b_0$ by at most $M|V|$, where $M$ bounds $|(k(V)-b_0)/V|$ along the rotated sector. The code uses $|b_0|+\sum_{j\ge1}|b_j|\sup_{v\ge0}v^{j-1}e^{-v\cos4\theta}/j!$ by separating $b_0(e^{-V}-1)$. Integrating $x^6 K_1(x)$ gives 384, so
$$
 |z^2 F(z)|\le 8\pi|b_0|+
 \frac{4\pi(\pi/24)M\cdot384}{625^2\sin^7\theta}<2000.
$$
The maximum principle and the zero exclusion in MEAN now give the bounds for $F,z^2F$ and the inverse denominator. For $G'$ use $|G''(z)|\le2000/|z|^2$. Thus $G'$ has a common limit at infinity by integration along rays and arcs. The code checks $|G'(\pm625)|<3$. Integrating on each outer real ray from these points gives $3+2000/625<8$, including at infinity. The maximum principle applies to $G'$ since its defining integral gives $|G'(z)|\le4|z|/3$ near zero.

Outside $|t|\le416,\ 0<y\le416$ we have $|\mathcal H|\le0.24$. For $|t|>416$ integrate $G'$ along the horizontal segment to get $6\cdot16/416$. For $y>416$ use the twice-integrated $G''$ bound, giving $3\cdot2000/416^2$. Inside the box we also omit the strip $y<l=416/2^{24}$. There $|\mathcal H|\le4$ by the simplex average. For $|q|\le1/4$ we have $|R|\le4.1/|q|$ by the small-disc estimate and $R=(1-F)^{-1}-1$. Elsewhere $|R|\le51$. Integrate $(t^2+y^2)^{-1}$ over the entire horizontal line for the first bound. The strip's squared $R$ norm is at most
$$
 B=\frac{17\pi l+416\cdot51^2 l^2}{16\pi^3\lambda^2}.
$$

## 3. Validated compact integration

The [script](certify_mass.py) uses a dyadic partition, working at 448 bits to handle the cancellation on the cut. All binary floating-point coordinates used as panel centres and half-widths are exact dyadics of small numerator. Interval operations and assertions determine acceptance.

* For $F$ take the negative of the coefficients of $D$ in MEAN, adding one to the constant. For $G$ divide the $j$th term by $(j+1)(j+2)(j+3)$ and multiply by $z^2$. For a log term also subtract the sum of the reciprocals of the same three factors inside the logarithmic bracket. This follows by differentiating the power integral in $j$. Differentiate for $G'$.
* On each disc with centre $z$ and radius $r$, $2^{-18}<|z|-r$ and $|z|+r\le625$. Use the analytic logarithm from the centre even across a lip. Its imaginary part is bounded by $2\pi$. The same majorant $(j+20)E_j625^j$ as in MEAN covers the tails starting at $j=200$. Indeed $|\log z|<20$ there and the digamma contribution is at most $\log 2+\log(j+2)+(\log(j+6)+|\log(\pi/24)|)/4$. The denominators in $G,G'$ absorb the derivative factors, costing at most $625^2$ beyond the original bound. Thus the tails are below $10^{-30}$ even for the primitive and its derivative. In the unit disc coordinate translate the two finite polynomials, expand $\log(1+rX/z)$ until its absolute geometric remainder times the translated coefficient norm is below $10^{-23}$, then multiply. Remainders $10^{-22}$ for $F$ and $10^{-16}$ for $G,G'$ suffice. On a smaller concentric disc of radius ratio $\tau$, dropping terms of order 58 and above costs at most $\tau^{58}$ times their absolute coefficient sum. The axis values for quadrature use the full untranslated polynomials.
* Each rectangle has centre $(x,y)$ and half-widths $h,k$. Set $r=h+k+\max(h,k)/2$. This disc contains each one-variable Bernstein ellipse of parameter $5/2$ with the other variable fixed real. The semimajor axis is $1.45$ times the respective half-width. Bound $F$ and $G$ by absolute coefficient sums on this disc. Bound $|1-F|$ below by its centre modulus less all remaining terms including the error. For $|x|>1.5h$ the divided difference bound uses $|t|\ge |x|-1.5h$, $|G(iY)|\le(|y|+1.5k)^2$ and $|G'(iY)|\le2(|y|+1.5k)$, since $\Re Y>0$. Otherwise require $1.5h<y-k$ so both arguments stay in the upper half-plane and use the simplex bound directly.
* The squared moduli and real cross term extend in each variable by pairing the analytic function with the conjugate of its value at the conjugated argument. If $M$ bounds the extended integrand including the factor $y$ on either ellipse, the one-variable Chebyshev tail from degree $2n$ is at most $2M(5/2)^{-2n}/(1-2/5)$. Exactness through degree $2n-1$ and positivity of the Gauss weights bound the error by four times this tail on $[-1,1]$. Applying the rule successively costs at most $64M(5/2)^{-2n}$ on the square. The script includes $hk/(16\pi^3\lambda^2)$, increases $n$ until this error is below $10^{-10}$ per panel, and encloses all nodes, weights and function values with balls. Neither the choice of quadrature order nor termination relies on comparing two floating-point answers.

## 4. Restoring the missing mass

Denote the four compact integrals of $|A|^2,\Re(A\overline R),|R|^2,|\mathcal H|^2$ by $M,S,W,U$. They are about $4.853179,1.176258,0.996501,3.405848$. On the complement, the respective norms of $R$ and $\mathcal H$ are $r_0=\sqrt{1-W}$ and $h_0=\sqrt{\|Q\|^2-U}$. As $A+\mathcal H=R(1-\mathcal H)$, its squared norm there is at most $d^2=1.24^2 r_0^2+25B$ using the two disjoint regions. Since $h_0>d$, the reverse triangle inequality and Cauchy–Schwarz give
$$
 M+(h_0-d)^2\le m\le M+(h_0+d)^2,\qquad
 |c_1-S|\le r_0(h_0+d).
$$
The script checks the stated outward bounds. This calculation treats the limiting profile only. No error estimate at finite density is implicit in the enclosure.
