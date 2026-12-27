# When scalar stability can replace the assumed radial bound

**Conditional argument for review.** In the stable class below, the known thermodynamic data $C_0,g$ alone suffice to set a common low-frequency scale. This is an alternative to the sharper design with a supplied cap in [PROOF.md](PROOF.md). We do **not** deduce a universal upper bound on $q_h$. A long interval in $-\log f$ can cost little physical light travel time if the area density has already become small.

## Assumptions and statement

Use the four-dimensional geometry, regularity and massless shear equation of [G12](../../papers/gravity/gravity-12/), $b'=q f$, $q\ge1$, $C=-q f_b/b^2$, $C_0\ge C\ge g>0$, with $q_b\ge0$ and $C_b\le0$. Require the nonnegative homogeneous scalar form and admissible tangent trials of [G05, the domain hypothesis and the section on a positive bound at every finite charge ratio](../../papers/gravity/gravity-05/manuscript.tex). In particular this applies on a G12 scalar axis with the source-free alternative boundary condition and its strict homogeneous test. Fixed-source theories where the dilation trial is inadmissible are excluded. Define

$$
A=b^{-2},\quad H=h^{-2},\quad M=(C_0/3)^{2/3},\quad M_1=2^{2/3}M,\quad
P=2C_0/g+1,\quad L_0=M_1/g,\quad L=(4+P/2)L_0 .
$$

Here $A$ is the running area density, distinct from the gravitational normalisation in G12. As before $H\le M$. Put $\rho=1/(8L)$. For $|\kappa|\le\rho$,

$$
-3B(i\kappa)/\kappa=H+\ell\kappa+E(\kappa),\qquad
E(0)=0,\qquad |E|\le M .
$$

The value at zero is by continuation. The right side is analytic inside and continuous on the closed disc. The real number $\ell$ may vary without a common bound. In the two sampling rules of PROOF.md use this $\rho$ and replace the bias allowance $b H$ by $b M/8$ (here $b$ is the bias fraction in those rules). This gives an absolute interval. Section 3 improves the real-tone allowance to a relative one. The Laplace allowance must stay absolute in this argument. Both asymptotic error orders survive. The constants are conservative.

## 1. How far away can the late part of the geometry be?

Use $t=-\log f$, $x=1-f$, $c=C/g$, $u=bq_b/q$, $w=-b C_b/C$, $G=u+w$. Set

$$
R=C b^3/q,\quad J=R/f,\quad \Delta=R(1)=g h^3/q_h,
$$

where the argument of $R$ is $x$. Direct differentiation gives $R_x=3-G$, $J_t=J+3-G$, $d\log b/dt=1/J$ and $dz/dt=A/C$. Thus $0<\Delta\le3$. In particular $J(t)\ge\Delta e^t-3$.

For clarity, here is the required part of G05. For a trial multiplier $\eta$ and $s=\eta^2$, the scalar form gives

$$
C_0/g\ \ge\int_0^\infty c[-s_t+G(-s_t-2\eta_t^2)+2w\eta_t^2]\,dt .
$$

For a single active field this follows directly from [G12's form](../../papers/gravity/gravity-12/construction.tex) with $y=\eta$, $P_{\rm G12}=2C(1+G)$, integrating its potential term once. The derivative term divided by $2g$ is $\int 2cu\eta_t^2\,dt$. At the boundary $G=0$, and at the horizon the multiplier tends to zero. At any chosen depth $a\ge0$, take the trial

$$
\eta_a(t)=
\begin{cases}
1,&0\le t\le a,\\
e^{(a-t)/2},& t>a .
\end{cases}
$$

It is $1+O(b^3)$ at the boundary and proportional to $\sqrt f$ at the horizon. The corner is allowed in the quadratic form, or can be smoothed in an arbitrarily short interval about $a>0$ with bounded first derivative. In particular, in G12 the source-free expansion $\phi=\alpha b+O(b^3)$ gives $(\eta_a b\phi_b)/b=\alpha+O(b^2)$ and preserves the Neumann condition.

The integrand vanishes before $a$. Afterwards $-s_t=e^{a-t}$ and $\eta_t^2=e^{a-t}/4$. As $c\ge1$ and $w\ge0$, the trial inequality now gives

$$
\frac{C_0}{g}\ge\int_a^\infty c e^{a-t}(1+G/2+w/2)\,dt
\ge 1+\frac12\int_a^\infty e^{a-t}G\,dt .
$$

Integrate $(e^{-t}J)_t=e^{-t}(3-G)$ from $a$ to infinity. It follows that

$$
\Delta e^a-3\le J(a)=\Delta e^a-3+\int_a^\infty e^{a-t}G\,dt
\le \Delta e^a-3+2(C_0/g-1).
$$

Set $T=\log(6/\Delta)\ge\log2$. Then $J(t)\le P$ all the way to $T$. The bound $1-e^{-t}\le C_0 b^3/3$ gives $A\le M_1 t^{-2/3}$ for $0<t\le1$ and $A\le M_1$ for $t\ge\log2$. For $1\le t\le T$, integrate $(\log A)_t=-2/J$ to obtain $A(t)\le M_1 e^{-2(t-1)/P}$. These estimates on $dz/dt=A/C$ cover $T<1$ as well, yielding

$$
z_T=z(T)\le L_0(3+P/2)=L-L_0.
$$

For $t\ge T$ we have $J\ge3e^{t-T}$. Hence $\log(h/b)\le e^{-(t-T)}/3$. Since $T\ge\log2$, $A\le M_1$ here, so $t-T\ge(z-z_T)/L_0$. Throughout the exterior,

$$
0\le1-H^2/A^2\le\tfrac43 W(z),\qquad
W(z)=\exp[-(z-z_T)_+/L_0].
$$

This controls the tail even when $\Delta$ is tiny. The pointwise estimate from stability controlled the part before $z_T$.

## 2. A weighted radial estimate

Write $K(z)=\int_z^\infty A W\,dx$. Monotonicity gives $K\le L A W$, since $\int_z^\infty W\,dx\le L W(z)$. Put $a_\kappa=H+\kappa p$ in the radial flow of [G12, Section 7](../../papers/gravity/gravity-12/limits.tex). Then

$$
p=I-\int_z^\infty (2\kappa H p+\kappa^2p^2)/A\,dx,
\qquad I=\int_z^\infty (A-H^2/A)\,dx.
$$

Use continuous functions on $z>0$ with norm $\sup |p|/K$. On its closed ball of radius two the right side has norm at most $4/3+4|\kappa|L+4|\kappa|^2 L^2<2$, with Lipschitz constant at most $2|\kappa| L+4|\kappa|^2L^2<1$. Indeed $0\le I\le4K/3$, $H\le A$, $K\le LAW$ and $W^2\le W$. Iteration therefore gives a holomorphic solution in the disc with continuous boundary values. The physical solution for positive real $\kappa$ lies in this ball by $0\le p\le I$ from G12.

The singular boundary term $\ell=\lim_{z\to0}(I-1/z)$ is finite for each geometry by $b=z+O(z^3)$. To control the remainder uniformly, monotonicity and changing integration order give

$$
\int_0^\infty K^2/A\,dz
=2\int_0^\infty K(t) A(t)W(t)\left(\int_0^t A(z)^{-1}\,dz\right)dt
\le 2\int_0^\infty t K(t)\,dt
=\int_0^\infty z^2 A W\,dz .
$$

Here $t$ is a dummy optical coordinate. Before $b=(3/(2C_0))^{1/3}$ one has $f\ge1/2$ and $b'\ge1/2$. Thus $A\le4/z^2+M_1$ everywhere. The moments $\int W\le L$, $\int z^2 W\le2L^3$ follow by integrating the constant part and the exponential tail. Hence $\int K^2/A\le4L+2M_1 L^3$. Taking the finite part of the flow yields

$$
|E|=\left|-\kappa^2\int_0^\infty(2H p+\kappa p^2)/A\,dz\right|
\le4|\kappa|^2 M L^2+4|\kappa|^3(4L+2 M_1 L^3)\le M,
$$

where $ML^2=2^{4/3}(C_0/g)^2(4+P/2)^2/9\ge1$ and $M_1<2M$. The majorants also justify the analytic boundary limit. Equality on the positive real axis identifies this continuation with the retarded one. This excludes poles near zero only in the massless homogeneous shear response. No universal relaxation time, fixed microscopic dual or near-extremal uniformity as $g\to0$ follows.

## 3. A relative bound for real tones

There is a useful cancellation for the real-tone design alone. Continue the two radial admittances with opposite signs of the parameter by the fixed points above. For $S=(a_\kappa+a_{-\kappa})/2$ the two Riccati equations give

$$
S'=\kappa(a_\kappa-a_{-\kappa})S/A=\kappa^2(p_\kappa+p_{-\kappa})S/A,\qquad S(\infty)=H .
$$

The boundary divergences cancel. Writing $Y(\kappa)=-3B(i\kappa)/\kappa$, we obtain

$$
\frac{Y(\kappa)+Y(-\kappa)}2
=S(0)=H\exp\left[-\kappa^2\int_0^\infty(p_\kappa+p_{-\kappa})/A\,dz\right].
$$

The integral is absolutely bounded by $4\int K/A\,dz\le4L^2$. Thus the even part differs from $H$ by at most $H(e^{4|\kappa|^2L^2}-1)\le H/15$ on the disc, using $e^x\le 1/(1-x)$ for $0\le x<1$. In the real-tone error guarantee we can therefore use $bH/120$ in place of $bH$ with this stability-based radius. The calculation uses the smaller disc determined here by stability. The Laplace design also samples the odd part, so it still needs the absolute allowance above.

## 4. A single tone and a single finite ramp

The same optical estimate can replace the cap in two bounds in [G12's pulse argument](../../papers/gravity/gravity-12/pulse.tex). The integral bounds above imply

$$
\int I/A\,dz\le4L^2/3,\qquad \int I^2/A\,dz\le(16/9)(4L+2M_1 L^3).
$$

For a real frequency $\omega>0$ the normalised dissipation $R(\omega)=3\,\mathrm{Im}\,B(\omega)/\omega$ therefore obeys

$$
R(\omega)(1-4\omega^2L^2/3)_+^2\le H\le R(\omega).
$$

Here $x_+=\max(x,0)$. This follows by integrating G12's amplitude derivative bound $|(|F|)'|\le\omega^2 I/A$ with unit ingoing amplitude at the horizon. For the two Laplace values of [G12](../../papers/gravity/gravity-12/limits.tex), write $P_\kappa=2Y(\kappa)-Y(2\kappa)$. The sum and difference bounds on the positive real admittances give

$$
0\le P_\kappa-H
\le 2\kappa^2\int I(2H+3\kappa I)/A\,dz
\le \tfrac{16}3 H\kappa^2L^2+\tfrac{32}3\kappa^3(4L+2M_1 L^3).
$$

For the cosine rate of half-duration $d$, the spectral weight comparison against the two-exponential rate gives $0\le\mathcal E-H\le4(P_{1/d}-H)$. Thus the error tends uniformly to zero without specifying $q_h$ when the scalar form hypothesis holds. Substitute $M$ for $H$ on the right to obtain a computable absolute bound. The cubic term is additive, so this does not establish uniform *relative* accuracy of a pulse when the area may be tiny. A fixed absolute error in the raw work still grows upon normalisation as $d$ increases.
