# Two pulses through one future horizon

**D63 · Linear amplification.** In the [angular field model](hedgehog.md), smooth compact radiation from one past null infinity can drive two scalar pulses through the same future horizon. The decreasing sphere radius scatters part of the early pulse into the other null direction. It meets the late pulse at $r=b$, where the scalar gradient is timelike with magnitude at least $cH/\lambda$. The incoming energy stays bounded. Positive constants are independent of large $j$, with $H$ fixed and $\lambda^2=2e^{-j\pi}$.

## Where the data live

Keep $a^2=-f$ and extend $\eta=\int_r^{r_+}a(z)^{-2}dz$ from the fixed interior radius $r_+$ back to the simple event horizon $r_h$. Thus $\eta$ runs from $-\infty$ to $\eta_b=\Theta(1/(H\lambda))$ at $b$. Set $v=t+\eta$ and $w=t-\eta$. The radial metric is $a^2\,dv\,dw$. In the two-sided stationary extension, $V=e^{\kappa v}$ and $Z=e^{-\kappa w}$ are regular null coordinates at the bifurcation sphere, with $\kappa=f'(r_h)/2>0$. Indeed $VZ=e^{2\kappa\eta}$ vanishes linearly in $r_h-r$.

Prescribe $u=\delta\chi=U(v)$ on $Z=0$ and zero on $V=0$. Both branches have zero data near their intersection. On the right branch $v$ is the Killing parameter fixed up to translation by unit time at infinity. We measure flux in this parameter, without assuming uniform control in the affine coordinate $V$.

## Transport from the horizon

For the decoupled spherical perturbation in [hedgehog.md](hedgehog.md), set $R_\pm=u_\eta\pm u_t$. Write
$$
P=2a^2/r,\qquad D=\lambda^2a^2G(r^{-2}),\qquad
S=P(R_++R_-)/2-Du .
$$
Since $r_\eta=-a^2$, both coefficients are nonnegative and
$$
\int_{-\infty}^{\eta_b}P\,d\eta=2\log(r_h/b)\le A,\qquad
\int_{-\infty}^{\eta_b}D\,d\eta\le\lambda^2/b .
$$
The horizon radii stay bounded since the exterior $rf$ differs from its $\lambda=0$ continuation by a constant of order $\lambda^2$ beyond the cutoff, and that continuation grows to infinity.

In $(\eta,t)$ variables the characteristic equations integrate to
$$
R_+(\eta,t)=2U'(v)+\int_{-\infty}^{\eta}S(s,v-s)\,ds,\qquad
R_-(\eta,t)=\int_{-\infty}^{\eta}S(s,w+s)\,ds .
$$
In $(v,w)$ variables $R_+=2u_v$, $R_-=-2u_w$. Take $U=0$ for $v\le v_0$ and work up to $v_*=2\eta_b+L$, where $v_0,L$ are fixed. The solution vanishes for $v\le v_0$. For $v\ge v_0$ we therefore have $u(v,w)=\frac12\int_{v_0}^v R_+(z,w)\,dz$. The integral uses only earlier times.

Let $M(\eta)$ be the supremum of both $|R_\pm|$ up to time $\eta$ on this strip, and $K=(v_*-v_0)/2$. Then $|u|\le KM(\eta)$, with $K\int D=O(\lambda)$. Iteration of the two equations converges since the $n$th iterated integral is bounded in supremum norm by $(\int(P+KD))^n/n!$ times the input norm. This gives the smooth characteristic solution, equivalently obtained on finite rectangles in $(V,Z)$ with smooth coefficients. In particular
$$
M(\eta_b)\le 2\|U'\|_\infty e^{A+K\int D}.
$$
Removing $D$ while keeping the same geometry changes each $R_\pm$ by at most $e^A K M(\eta_b)\int D$, by applying the same estimate to the difference.

## Choosing the two pulses

Fix $L>0$ small enough that $P\ge p>0$ on $0\le\eta\le L$ uniformly. This follows from $a^2\ge H^2(r-b)^2$ there and the uniform upper bound on $|r_\eta|$ between $r_+$ and $b$. Take a smooth even compact bump $0\le B\le1$ equal to one on $[-3L,3L]$. First set $D=0$ and use the auxiliary horizon derivative
$$
U'_{\rm aux}(v)=H[B(v)+B(v-2\eta_b)] .
$$
All iterates starting from zero are nonnegative, so $R_+\ge2U'_{\rm aux}(v)$. At $r=b$ and $|w|=|t-\eta_b|\le L$ the second bump gives $R_+\ge2H$. Along the past characteristic of $R_-$ the first bump equals one for $0\le s\le L$ because $v=w+2s$. Thus $R_-\ge HpL$.

To make the field itself compactly supported, choose a small **fixed** $\epsilon>0$ and put
$$
U_0(v)=H\int_{-\infty}^v[B(z)-\epsilon B(\epsilon z)]\,dz,\qquad
U(v)=U_0(v)+U_0(v-2\eta_b).
$$
Each derivative has zero integral. The derivative correction is at most $2H\epsilon$, changing each massless $R_\pm$ by at most $4He^A\epsilon$. Choose this below $H\min(1,pL)/4$, then fix $v_0$ below both supports. Restoring $D$ costs only $O(H\lambda)$, so for large $j$ both derivatives exceed $cH$ on the target interval. Consequently
$$
-g^{ab}\partial_a u\,\partial_b u=\frac{R_+R_-}{\lambda^2}
\ge c^2 H^2/\lambda^2 .
$$
Even on this interval of proper length $2L\lambda$, the slice energy defined in [hedgehog.md](hedgehog.md) is bounded below by a positive constant times $1/\lambda$. The two horizon profiles are disjoint translates for large $j$. All fixed-order unweighted Sobolev norms in $v$ stay bounded, and the incoming Killing flux, proportional to $4\pi r_h^2\int |U'|^2\,dv$, stays bounded above and away from zero.

## Preparing the pulses from one exterior

Extend the advanced time $v$ across the right horizon. For $\psi=ru$ the spherical wave equation is
$$
\partial_r(2\psi_v+f\psi_r)=J(r)\psi,\qquad
J=f'/r+\lambda^2G(r^{-2}).
$$
We first solve for a time primitive $\Phi$ of $\psi$. Since $B$ is even, $U_0$ is odd and has zero integral. Thus $I(v)=\int_{-\infty}^v U(s)\,ds$ is itself a sum of two compact translates. Let $\mathcal R_\tau(r)$ be the flow of $dR/d\tau=f(R)$ starting at $r$. Integrating the radial equation from $r_h$, then following the outgoing ray backwards, gives
$$
\Phi(v,r)=r_h I(v)+\frac12\int_{v_0}^v
\int_{r_h}^{\mathcal R_{(s-v)/2}(r)} J(\rho)\Phi(s,\rho)\,d\rho\,ds .
$$
Set $\Phi=0$ for $v\le v_0$. The backwards flow stays between $r$ and $r_h$. Since $J$ is integrable on $[b,\infty)$, iteration converges uniformly there on every finite $v$ interval by the exponential series with argument $(v-v_0)\|J\|_1/2$. The smooth flow and integration limits give smoothness by differentiation, including at $r_h$. By time translation, $\psi=\Phi_v$ solves the same integral equation with $I$ replaced by $U$. This realises the prescribed horizon trace and vanishes on the past horizon and the other interior branch, both at $v=-\infty$.

The incident radiation field at past null infinity follows by taking $r\to\infty$ at fixed $v$ in the equation for $\psi$. The upper radial limit tends to infinity, so dominated convergence gives
$$
\mathcal F(v)=\lim_{r\to\infty}\psi(v,r)
=r_h U(v)+\tfrac12\int_{r_h}^\infty J(\rho)\Phi(v,\rho)\,d\rho .
$$
We need a bound uniform over the long delay. Outside, $G=0$. Use $dx/dr=1/f$, $x(2r_h)=0$, and put $\mathcal V(x)=f(r)J(r)$. Then $\int_{\mathbb R}(b+|x|)|\mathcal V(x)|\,dx$ is uniformly bounded. Indeed the outer zero of the limiting lapse is simple, so $x$ has at most a uniform logarithmic singularity there. At infinity $x=O(r)$ and $f'=O(r^{-2})$ uniformly by the common finite-mass tail.

Write $\Phi(v,x)$ in this coordinate. Exchanging the two integrations gives
$$
\Phi(v,x)=r_h I(v)+\tfrac12\int_{-\infty}^x \mathcal V(y)
\int_{v-2(x-y)}^v\Phi(z,y)\,dz\,dy .
$$
For $y\le x$, $(x-y)(b+y_+)/(b+x_+)\le b+|y|$, where $x_+=\max(x,0)$. Each translation preserves the $H^k(dv)$ norm. Hence iteration in this norm divided by $b+x_+$ costs at most $(\int(b+|y|)|\mathcal V(y)|\,dy)^n/n!$ at order $n$. The same iterates converge on finite time intervals as above, so $\|\Phi(\cdot,x)\|_{H^k}\le C_k(b+x_+)$. Substitution in the radiation formula gives $\|\mathcal F\|_{H^k}\le C'_k$ for every fixed integer $k\ge0$, including a uniform bound on the incident energy proportional to $\int|\mathcal F'|^2\,dv$.

Finally, eliminate $r_h U$ from the equation for $\psi$ using the radiation formula. This replaces the first term by $\mathcal F(v)$ and the inner lower limit $r_h$ by $\infty$. The same finite-time uniqueness estimate applies. We can therefore multiply $\mathcal F$ by a smooth cutoff equal to one through $2\eta_b+C$ with fixed $C\ge L$ larger than the support radius of $U_0$, and zero after a fixed further interval. The incident data become compact with the same uniform bounds. Both prescribed pulses and the sample are unchanged. The horizon trace can change later. [Symbolic checks](incoming_check.py) cover the reduced equation, null product and integral kernel.

**Scope.** [Kehle and Shlapentokh-Rothman, §3.4, Theorem 4](https://arxiv.org/pdf/1804.05438#page=21) prove injectivity of reflection for one-sided data in Reissner–Nordström. [Dafermos and Shlapentokh-Rothman, Theorem 2 and §7.2](https://arxiv.org/pdf/1512.08260#page=23) use translated radiation from past null infinity with zero past horizon input to produce infinite local energy at the Kerr Cauchy horizon. Here $r=b$ is a regular spacelike slice in each member, with no inner horizon. The pulse separation grows like $1/(H\lambda)$. The estimate across this family implies neither a growing mode at fixed $j$ nor nonlinear mass inflation. Can the effect persist with a fixed duration of illumination? Formation by collapse and backreaction also remain open.
