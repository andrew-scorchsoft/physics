# A fixed angular field theory for long interior clock experiments

**D63 · Research lead.** This construction gives a family of asymptotically flat black holes in one Einstein–matter theory at fixed $H>0$. The long experiment of [radial.md](radial.md) fits in a trapped region with a different quadratic lapse. There is one simple event horizon. The coupled equations admit a locally symmetric hyperbolic reduction near every regular background point. The characteristic speeds on the background are causal. **Full dynamical stability remains open.**

The tests are a failure of the field equations, a change of signature of a characteristic cone, a violation of dominant energy or an extra zero of the lapse. We bound the energy of map perturbations on the expanding side with the metric fixed. On the contracting side, two scalar pulses show that even the linearised Einstein–matter system has no uniform bound on the gradient at $r=b$ from bounded interior data as $j$ increases.

## Fields

Use $G=c=1$. Let $n$ map spacetime to the round unit two-sphere. In an orthonormal target frame set
$$
C^{IJ}=g^{ab}\partial_a n^I\partial_b n^J,\quad
X=\tfrac12\operatorname{tr} C,\quad S=\tfrac12\operatorname{tr}(C^2)-X^2.
$$
Here the derivatives denote components of the differential of the map. Add a real scalar $\chi$. On $X>0$ the action density divided by $\sqrt{-g}$ is
$$
\frac{1}{16\pi}\left[R-(\nabla\chi)^2-2F(X,\chi)-2Q(X,\chi)S\right],
\qquad Q=-\frac{F_X+XF_{XX}}{4X}.
$$
Use the identity map on each sphere of symmetry (the hedgehog), and
$$
F=F_0(X)+W(\chi)G(X),\qquad
W=e^{-\chi}(3-\cos 2\chi+\sin 2\chi).
$$
Choose the constant solution $\chi=j\pi$ for any sufficiently large positive integer $j$. Then $W'=0$ and $W=W''=2e^{-j\pi}=:\lambda^2$. Varying $j$ keeps the deliberately chosen action fixed but changes the asymptotic value of $\chi$.

Now $C=X I$ with $X=r^{-2}$. Both $S$ and its first variation vanish. The map equation holds because the identity on a round sphere is harmonic and $F_X$ has no angular derivative. The scalar equation holds at the stationary point of $W$. Thus
$$
8\pi\rho=F,\quad p_r=-\rho,\quad 8\pi p_\perp=XF_X-F.
$$
With $ds^2=-fdt^2+dr^2/f+r^2d\Omega^2$, Einstein's equations give $(rf)'=1-q$, $q=r^2 F$. The angular equation follows by differentiation. Dominant energy holds for $F>0$ and $0<XF_X/F\le2$.

## Trapped region and clocks

Fix $d=1/2$, $b=d/H$. For $0<r\le b$ take
$$
F_0=(1+d^2)X-4dH\sqrt X+3H^2,\qquad G=X.
$$
Choose the integration constant in $rf$ so that
$$
f=-\lambda^2-H^2(b-r)^2,\qquad q=1+d^2+\lambda^2-4dHr+3H^2r^2.
$$
The energy check in [radial.md](radial.md) applies with $-\alpha^2$ replaced by $+\lambda^2$ in $q$. Also $F_X=1+d^2+\lambda^2-2dHr>0$ and $k:=XF_{XX}/F_X=dHr/F_X\in(0,1/3)$.

Write $r=b-(\lambda/H)\sinh(Hs)$, $\theta=\lambda Ht$. The radial metric becomes $-ds^2+H^{-2}\cosh^2(Hs)d\theta^2$, with $\theta$ unwrapped. Use the unit de Sitter hyperboloid
$$
(Y_0,Y_1,Y_2)=(\sinh(Hs),\cosh(Hs)\sin\theta,\cosh(Hs)\cos\theta).
$$
Take $Y_0+Y_2=e^{HT}$, $Y_1=H x e^{HT}$ and $Y_0=\sinh(HT)+H^2 x^2 e^{HT}/2$. The induced radial metric is $-dT^2+e^{2HT}dx^2$. Shift $T\mapsto T+c$, $x\mapsto e^{-Hc}x$ to put the finite experiment at $T>0$. Then $Y_0$ is positive and bounded on the rectangle. Increasing $j$ puts all of it at $b/2<r<b$. Each comoving geodesic has decreasing $r$. Radial light travel, frequency and infinitesimal beam size agree as before since radial null Ricci curvature vanishes. No static receiver at $b$ is used.

## Smooth continuation in the same theory

First extend $F_0$ alone. Write $w=\log(r/b)$ and $y=F_0/(X F_{0X})$. Starting at $w=0$, $y=4/3$ and $q_0=F_0/X=1$. Prescribe $y$ and integrate
$$
(\log q_0)_w=2-2/y,\qquad F_0=Xq_0,\qquad
k_0=(1+y_w/2)/y-1.
$$
We want $y>1/2$ and $-2<y_w<4y-2$, giving dominant energy and $|k_0|<1$.

* Continue the inner formula to a small $\delta>0$. On $[\delta,2\delta]$ blend its derivative $y_w$ smoothly to $-1$, with a flat-ended increasing step. The strict inequalities persist by continuity for small $\delta$.
* Continue at slope $-1$ to $y=0.90$. There $q_0$ tends to $\exp[2(4/3-0.90)]\,(0.90/(4/3))^2>1.08$ as $\delta\to0$.
* Blend the slope to $-0.10$ over width $0.01$, hold to $y=0.60$, then blend it to zero over width $0.01$. The inequalities follow directly. At the end of the first of these blends $q_0>1$ and thereafter $k_0>0$. The final constant $y\in[0.599,0.60]$ gives $F_0\propto X^{1/y}$ and finite mass.

Let $G$ fall smoothly from $X$ to zero by multiplying it by a flat-ended cutoff on $0<w<\delta$. For large $j$ the strict inequalities persist on this compact transition. Here $q$ increases from $1+\lambda^2$. It continues increasing to $y=1$, then decreases to zero. Thus $rf$ starts negative at $b$, decreases until $q=1$, then increases to infinity. Its unique zero is simple and lies in the region with $k>0$. The ingoing chart and outgoing-ray comparison of [radial.md](radial.md) give a future event horizon relative to the asymptotically flat end.

## Propagation

In a local orthonormal frame adapted to the radial plane, divide the map Hessian by $F_X$. The time and radial blocks are $-I,I$. For an angular derivative matrix $Z$ of the two tangent fluctuations the spatial quadratic form is
$$
|Z|^2+k(\operatorname{tr}Z)^2-(1+k)|\operatorname{sym}_0 Z|^2,
$$
where $\operatorname{sym}_0$ is the trace-free symmetric part. This follows by expanding $C=(\sqrt X I+Z)(\sqrt X I+Z)^T$. On rank-one $Z$ the squared angular speeds transverse and longitudinal to the angular wavevector are $(1-k)/2$ and $(1+k)/2$. Radial speeds are unity. The $Q S$ term changes these speeds without changing the background.

For a positive spatial block add $2\tau\det Z$, $\tau=-k-(1-k^2)/2$. Its coefficient is antisymmetric in derivative indices so it adds zero to the second-order principal operator. The coefficients on the squared norms of the trace-free symmetric and skew parts and on $(\operatorname{tr}Z)^2$ become $(1-k^2)/2,(1-k)^2/2,(1+k)^2/4$. All are positive. The usual first derivative reduction uses this spatial block to multiply the equations $\partial_0 u_i=\partial_i u_0$ for derivatives of each field. The time matrix is positive and the space matrices symmetric. Strict positivity persists locally for nearby data, with mixed time-space coefficients symmetrised in derivative indices. Harmonic-gauge Einstein equations and the real scalar supply ordinary wave blocks. Couplings between blocks have at most one derivative. This gives local Cauchy control on regular compact patches.

## Map perturbations on the expanding side

Hold the metric fixed. For a unit tangent vector harmonic with $L=\ell(\ell+1)$, $\ell\ge1$, the map amplitude $u$ has radial kinetic weight $K=r^2 F_X$ and potential
$$
V=F_X[(1-k)(L-2)/2+\mathbf{1}_{\rm polar} k L].
$$
Indeed the unit-sphere map Hessian integrates to $\int(|\nabla u|^2-|u|^2)=2\int|\operatorname{sym}_0\nabla u|^2$ for a tangent field, by integration by parts. The divergence term contributes $L$ for a normalised gradient harmonic and zero for its axial partner. The real scalar decouples with mass squared $W''G\ge0$.

On $b/2\le r\le b$ put $a=\lambda\cosh(Hs)$. For compactly supported data in $t$, the equation $\partial_s(aK u_s)-(K/a)u_{tt}+aVu=0$ gives
$$
E=\int[K u_s^2+Ka^{-2}u_t^2+Vu^2]\,dt,\qquad
E_s\le (|\partial_s\log K|+|\partial_s\log V|)E.
$$
Here $a_s\ge0$. Omit the potential term for the axial dipole where $V=0$. Integrated logarithmic variations are bounded uniformly in $j,\ell$ because $r$ is monotone on a fixed compact range and $k$ stays strictly between zero and one there. This controls derivative energy for the dipole. The static exterior also has nonnegative test-field energy. The intervening trapped layer can have $k<0$ and lacks this potential sign.

## Two pulses on the contracting side

The preceding estimate starts at $r=b$. How large can a perturbation already be there? Take the spherical scalar perturbation $u=\delta\chi$. The background scalar is constant and $W'=0$, so $u$ is gauge invariant and its linear stress variation vanishes. With the map and metric perturbations zero this solves the full linearised system provided $(\Box-m^2)u=0$, where $m^2=\lambda^2G$.

Fix a spacelike initial slice at $b<r_+<be^\delta$, close enough that $2\log(r_+/b)<1/8$. Both slices lie strictly inside the horizon. Write $C(r)=r^2G(r^{-2})\in[0,1]$ for the cutoff. On $[b,r_+]$ the inner formula for $F_0$ still applies, so integrating $(rf)'=1-q$ gives
$$
a^2=-f=H^2(r-b)^2+\lambda^2\frac{b+\int_b^r C(z)\,dz}{r}.
$$
Use future conformal time $\eta=\int_r^{r_+} dz/a(z)^2$. The radial metric is $a^2(-d\eta^2+dt^2)$ and $t$ is spatial. The coefficient of $\lambda^2$ lies in $[b/r_+,1]$, so comparison with the integral of $1/[H^2(r-b)^2+c\lambda^2]$ gives $\eta_b=\eta(b)$ of order $1/(H\lambda)$. In particular $a(r_+)$ stays bounded away from zero while $a(b)=\lambda$.

Choose a fixed smooth compactly supported bump $0\le B\le1$ which equals one on $[-L,L]$, $L>0$. Set
$$
u(0,t)=0,\qquad u_\eta(0,t)=H[B(t-\eta_b)+B(t+\eta_b)].
$$
The centres depend on $j$ and the bumps are disjoint for large $j$. The induced initial metric is $a(r_+)^2dt^2+r_+^2d\Omega^2$ and the future unit normal is $a^{-1}\partial_\eta$. Thus the data have bounded unweighted Sobolev norms of every fixed order, including the normal derivative. Their initial energy stays bounded above and away from zero.

Put $R_\pm=u_\eta\pm u_t$. The spherical equation $(r^2u_\eta)_\eta-r^2u_{tt}+a^2r^2m^2u=0$ gives
$$
(\partial_\eta\mp\partial_t)R_\pm
=-(\partial_\eta\log r^2)u_\eta-a^2m^2u .
$$
Let $M$ be the supremum of both $|R_\pm|$ on the slab, finite for each $j$ by smooth evolution and finite propagation. Since $|u|\le\eta_b M$, each $R_\pm$ differs from its transported initial value $u_\eta(0,t\pm\eta)$ by at most $\epsilon M$ with
$$
\epsilon=2\log(r_+/b)+\eta_b\lambda^2\int_b^{r_+}G(r^{-2})\,dr<1/4
$$
for large $j$. Here $a^2d\eta=-dr$. Hence $M\le H+\epsilon M\le H+M/4$. Both incoming characteristics carry initial value $H$ to each point of $|t|\le L$ at $r=b$, so both $R_\pm\ge2H/3$ there. In particular
$$
-g^{ab}\partial_a u\,\partial_b u=\frac{R_+R_-}{\lambda^2}
\ge\frac{4H^2}{9\lambda^2}.
$$

This lower bound is independent of the observing frame. The energy on an areal-radius slice, up to constant normalisation, is
$$
\mathcal E(r)=4\pi r^2\int [a^{-2}(u_\eta^2+u_t^2)+m^2u^2]\,a\,dt .
$$
It grows to at least a constant times $1/\lambda$ at $b$, even with the shrinking proper volume. A single fixed initial bump at $t=0$ already gives this energy growth, since one $R_\pm$ stays large over a translated interval. The second pulse makes the scalar contraction large too.

This proof starts on a trapped slice. A [separate construction](incoming.md) drives amplification from one exterior with no past-horizon input. Neither proves a growing mode at any fixed $j$. The result concerns amplification across the family in the linearised equations. At finite perturbation amplitude the scalar stress enters at second order, and this calculation does not control backreaction.

**Limits.** The tail has $F_X\to0$ at infinity. We make no claim of a regular vacuum theory at $X=0$, global well-posedness for asymptotic perturbations, formation by collapse, or uniform stability to changes of the mass constant. A change $\Delta m$ shifts $f(b)$ by $-2\Delta m/b$ against a background $-\lambda^2$. Do coupled polar or axial perturbations grow? Can the asymptotic degeneracy be removed while retaining the clock interval?

**Prior work.** [Prasetyo and Ramadhan, §II](https://arxiv.org/pdf/1707.06415) use a noncanonical sphere map. [Bahamonde, §III, equations (10)–(30)](https://arxiv.org/pdf/2604.15758) already gives the arbitrary kinetic function, fixed-norm triplet stress and mass equation. [Nashed, §§5.2–5.5](https://link.springer.com/article/10.1140/epjc/s10052-026-16584-1) reduces the coupled axial action for that theory and distinguishes kinetic positivity from mode stability. See [Wong](https://arxiv.org/pdf/1011.3029) for hyperbolicity of map theories. Here the separate shear invariant, scalar minima and chosen continuation serve the interior clock experiment. [Symbolic checks](hedgehog_check.py) cover the local identities. No priority or full stability claim.
