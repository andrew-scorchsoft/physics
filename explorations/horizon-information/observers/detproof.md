# D96 · A bounded transverse impulse through a regular sphere

Written argument for independent checking. Use [G30](../follow-up/collision-paper/manuscript.tex) notation. Write $y=r-b$, $s$ for proper time, $t$ for advanced time when an integration variable is useful, and $\tau=r\phi_r$ as in G30. Constants can depend on fixed profiles, on the entry frame and on a fixed upper bound for $\epsilon V$.

**First failure.** G30's lower edge is itself the outgoing ray containing the encounter. A radial timelike path immediately leaves that domain to the future. The parameter-dependent extension at the end of G30 gives no uniform window. We make one explicit choice. Continue the same quiet data on $v_i$ to $r=b-a$ for a small **fixed** $a>0$. The metric, action and static solution there are already specified by G30 §2. This assigns no extra pulse and cannot change the G30 solution above its characteristic edge. The assertion here concerns this extension. No claim about all possible data below $b$ follows.

**Claim.** For G30 choose the plateau margins strictly as in §6. On the extension a radial geodesic can enter $r=b+e$ with $dv/ds=1$ and pass through the chosen crossing. Here $e>0$ and the entry frame prescription are fixed, while the entry time may be chosen from the solution. A common proper-time interval from entry contains the crossing in its interior. Put $s=0$ at entry and $s_0=2\operatorname{arctanh} e$. With stretching positive, the two principal accelerations per unit infinitesimal length satisfy
$$
 \int |K_r-1|\,ds=O(\epsilon),\qquad
 \int W(s)\,[K_\perp-y/r] \,ds
 =-C_\epsilon W(s_0)+O(\sqrt{\epsilon}\,\|W\|_{C^1}),
 \qquad 0<c\le C_\epsilon\le C.
$$
The second estimate also holds for Lipschitz tests with the corresponding norm. The transverse acceleration at the encounter has order $\epsilon^{-2}$ at the encounter. Both absolute time integrals stay bounded. No limit of $C_\epsilon$ is needed. One can take a fixed smooth nonnegative response with value one at $s_0$ and support short enough that even the **unsubtracted** angular integral stays strictly negative.

There is a retimed version with both profiles multiplied by $\epsilon$, even with equal incident energies. In this version the invariant $-(\nabla\chi)^2$ at the encounter has order one. It is bounded throughout the collar for any such fixed profiles over advanced times $O(1/\epsilon)$. The transverse peak and impulse retain their orders above. These conclusions use spherical solutions, a single geodesic and a linear time response. No claim of a finite spatial detector, generic perturbative stability or a divergent kick is made.

## 1. A collar that lasts long enough

First suppose the radiation has $E\le C_E\epsilon^2$ and $\|\mathcal I'\|_\infty\lesssim\epsilon$ through $v_i+H/\epsilon$, for arbitrary fixed $H$. This includes the time up to the G30 late pulse and the entire equal-scale experiment. The following bounds apply on every truncation of that interval. G30 §§3–4 give, at $r_s$,
$$
 \mu_s=O(\epsilon^2),\quad \mu_s\ge0,\quad
 |\phi_s|+|\tau_s|+|\theta_s|\lesssim\epsilon,
 \qquad
 \int(\theta_s^2+\tau_s^2)\,dv\lesssim\epsilon^2.
$$
The integral follows from the signed mass balance and exterior reflection estimate, with $B_s$ bounded away from zero. The subscript $s$ on these fields means evaluation at $r_s$. Use the following identities, where $S=-\theta/r+DrF_\chi/2$,
$$
 (D\mu)_r=-D(-f)\tau^2/4+D\delta q/2,
 \qquad
 \partial_v\tau^2=\partial_r(B\tau^2)+B_r\tau^2+2S\tau,\qquad
 \partial_v|\tau|=\partial_r(B|\tau|)+S\,\operatorname{sgn}\tau.
$$
The last holds weakly by the Lipschitz chain rule. The mass sign follows from $\mu_r$ in G30 and $D_r/D=\tau^2/(2r)$.

### Outer part of the collar

Let $r_K=b+K\epsilon$ for fixed large $K$. On $J_o=[r_K,r_s]$ bootstrap $D\ge1/2$, $|\phi|\le1$. Then $|\delta q|+|F_\chi|\lesssim\epsilon^2$. The first identity implies $\mu\ge-C\epsilon^2$. Set $Z=\|\sup_{J_o}|\theta|\|_{L^2_v}$. The fixed-radius mass balance on every truncation gives
$$
 \sup_{r\in J_o}\|B\tau(\cdot,r)\|_{L^2_v}\le \sqrt 2 Z+C\epsilon .
$$
Indeed $\int(B\tau)^2/D=\int\theta^2/D-2\mu$ at a fixed terminal radius. Integrate $\theta_r=B\tau/r+DrF_\chi/2$ and apply Minkowski. Since $\sqrt 2\log(r_s/b)<1$, the term involving $Z$ absorbs and $Z\lesssim\epsilon$. Here $\epsilon^2\sqrt{H/\epsilon}=o(\epsilon)$. Therefore
$$
 |\mu|\lesssim\epsilon^2,\qquad \int_{J_o}y^2\tau^2\,dr\lesssim\epsilon^2,\qquad
 \int_{J_o}\tau^2\,dr\lesssim K^{-2}.
$$
The first upper bound follows by integrating $\mu_v\le\theta^2/(2D)$, the second by integrating $(D\mu)_r$. Constants are independent of $K$. Thus $-\log D$ and $|\phi|$ improve strictly for large $K$ by radial integration. In this region $B\asymp y^2$, $B_r=D(y+O(\epsilon^2))$, and $\theta=O(\epsilon)$ pointwise by Cauchy–Schwarz applied to $\theta_r$. In particular
$$
 \int B_u\tau_u^2\,dv\lesssim1,
$$
where $u$ on $B_u,\tau_u$ in this formula means evaluation at $r_K$, not differentiation. This uses $B(r_K)\gtrsim\epsilon^2$.

### The narrow middle

Work on $J_m=[b,r_K]$, assuming $|\phi|\le1$. The constraint $(rB)_r=D(q-1)/2$ gives $|B|\lesssim_K\epsilon^2$ and $|B_r|\lesssim_K\epsilon$ there, even before a lower bound for $D$. Also $B(b)>0$ by the inward comparison of [the delay note](../manuscripts/delay/body.tex), section “Travel time without a bound on the inner scalar”, with $r_+=r_s$. That comparison uses the exterior estimates, $D\le D_s$, the radial constraint for $D$ and $\log h(z)\le2z^2$. In particular it does not assume a lower interior lapse.

For $N(v)=\int_{J_m}\tau^2\,dr$, radial integration gives
$$
 \sup_{J_m}|\theta|\lesssim_K \epsilon+\epsilon^{5/2}\sqrt{N}.
$$
Integrating the squared transport identity and using the interval length $K\epsilon$ now gives
$$
 N'+B(b)\tau(b)^2\le B(r_K)\tau(r_K)^2+C_K\epsilon N+C_K\epsilon^2 .
$$
For instance the linear source is $O_K(\epsilon^{3/2}\sqrt N)$ and Young's inequality gives the displayed bound. Gronwall on $H/\epsilon$ implies
$$
 \sup_v N+\int B(b)\tau(b)^2\,dv\le C_H.
$$
This yields $|\phi|\le |\phi(r_K)|+O_K(\sqrt\epsilon)$, improving the bootstrap since the outer bound can be made less than $1/4$. The lapse now has a fixed positive lower bound $d_0$. The formula $2B/D=-f+2\mu/r$ gives $|\mu|\lesssim_H\epsilon^2$ in $J_m$. Moreover $\|\theta(\cdot,b)\|_{L^2_v}\lesssim_H\epsilon$ by the outer $Z$ bound and the $O_K(\epsilon^{5/2})$ error through $J_m$ (the potential contributes $O_K(\epsilon^3)$).

### A fixed inner interval

On $J_i=[b-a,b]$, bootstrap $\int_{J_i}\tau^2\,dr\le C_H+2$ and $|\phi|\le1$. Take $a<b/2$. Then $D\ge d_1=d_0\exp[-(C_H+2)/b]>0$ and, by further decreasing $a$, the bound on $|\phi|$ improves. The same fixed-radius mass and $\theta_r$ argument as on $J_o$, starting at $b$, gives $\|\sup_{J_i}|\theta|\|_{L^2_v}\lesssim_H\epsilon$ and $|\mu|\lesssim_H\epsilon^2$. Choose $a$ so that $d_1^{-1/2}\log[b/(b-a)]<1/2$. Here the lower mass bound follows from $(D\mu)_r$ and $\mu(b)=O_H(\epsilon^2)$. The inner edge $B(b-a)$ is strictly positive for small $\epsilon$, and $B_r=D(y+O_H(\epsilon^2))\le C_H'\epsilon^2$ on $J_i$. The squared transport bound gives
$$
 \int_{J_i}\tau^2\,dr\le\int B(b)\tau(b)^2\,dv
 +O_H(\epsilon^2 H/\epsilon+\sqrt{H/\epsilon}\,\epsilon)\le C_H+o(1)
$$
by the flux estimate above. This closes the bootstrap. The local construction in G30 §3 applies on the fixed inner edge. For fixed parameters all characteristic coefficients and the source are bounded on finite intervals, so transport bounds $\tau$ and gives continuation. All bootstraps above can be imposed simultaneously, using the outward-to-inward order of the estimates. The initial profile is quiet on the entire collar.

Consequently on $J=J_i\cup J_m\cup J_o$,
$$
 D\gtrsim_H1,\quad \int_J\tau^2\,dr\lesssim_H1,
 \quad |\mu|+\int_J y^2\tau^2\,dr\lesssim_H\epsilon^2,\quad
 \|\sup_J|\theta|\|_{L^2_v}+\sup_{v,J}|\theta|\lesssim_H\epsilon .
$$
The last pointwise estimate follows from $|B|\lesssim_H y^2+\epsilon^2$ in $\theta_r$. Integrating the absolute transport identity gives $\int_J|\tau|\,dr\lesssim_H\sqrt\epsilon$ by the entry flux, the $L^2_v$ bound for $\sup_J|\theta|$ and the time length. In particular $\phi=O_H(\sqrt\epsilon)$.

For a pointwise bound first follow $L$ in the outer interval. There
$$
 L(y^2\tau)=(B_r-2B/y)y^2\tau+y^2S,\quad
 B_r-2B/y\le C_H\epsilon^2/y\lesssim_H\epsilon,
 \quad\int y^2dv\lesssim1.
$$
The integral uses $B\gtrsim y^2$. Thus $|y^2\tau|\lesssim_H\epsilon$ by Gronwall from the initial cone or entry. In the remaining region $B_r\le C_H'\epsilon$ and $|S|\lesssim_H\epsilon$. A second application gives $|\tau|\lesssim_H\epsilon^{-1}$ everywhere. This proves $|-(\nabla\chi)^2|=|2\tau\theta/(Dr^2)|\lesssim_H1$ for the equal-scale regime.

## 2. The crossing and equal energies

For the original G30 late pulse the previous estimates hold up to $V=\delta/\epsilon$. They extend through $V+w$ in the following form:
$$
 D\gtrsim1,\quad |\mu|+\int_J y^2\tau^2\,dr\lesssim\epsilon,
 \quad \|\tau\|_{L^2(J)}\lesssim1,\quad
 \|\tau\|_{L^1(J)}+\sup_J|\theta|\lesssim\sqrt\epsilon,
 \quad |\tau|\lesssim\epsilon^{-1}.
$$
Indeed at $V$ the inner bound on $D$ is fixed. Bootstrap $D$ above half this lower bound and $|\phi|\le1$. Apply the fixed-radius squared mass and $\theta_r$ estimate successively on finitely many radial subintervals short enough in $\log r$ to absorb with this lapse bound. Start from the entry estimates through $V+w$ with $E=O(\epsilon)$ and use $\mu(V,r)=O(\epsilon^2)$ for the initial mass. This proves $|\mu|+\int_J y^2\tau^2\lesssim\epsilon$. The pointwise bound for $\theta$ follows from $|B|\lesssim y^2+\epsilon$ and $\int\tau^2\lesssim1$ under the bootstrap. To close the lapse estimate at every radius, control the **full** integral $I(v)=\int_J\tau^2/(2r)\,dr$. Its upper derivative is bounded by
$$
 I'(v)\le (B\tau^2)(v,r_s)/(2r_s)
 +\int_J (B_r+B/r)\tau^2/(2r)+S\tau/r\,dr
 \lesssim\sqrt\epsilon .
$$
Use $B(b-a)>0$, the entry estimates, $|B_r+B/r|\lesssim |y|+\epsilon^2$, and Cauchy–Schwarz. Since $D_s=1+O(\epsilon)$, this improves the lower bound uniformly by taking the initial bound to be $D(V,b-a)$, or a fixed lower bound there. The absolute transport identity propagates the $L^1$ estimate and hence gives $\phi=o(1)$. Bounded $B_r$ propagates the pointwise bound on $\tau$. The same continuation argument applies. The original strict inequalities for displacement in G30 §6 leave margins independent of $\epsilon$ between the crossing and the two ends of $[V,V+w]$, since $B=O(\epsilon)$ there on the selected ray.

For either version one needs a whole interval of outgoing labels. In G30 §5 the seed at $u=0$ persists on $[-h,0]$ for a fixed $h>0$. To see this, choose the fixed time $T$ large enough that the $L^2$ tail bound of §5 from $T$ to $V_0=\delta/\epsilon$ is less than $c_0\epsilon/4$ uniformly for $-1\le u\le0$ (replace $T$ by $T-1$ in the bound for $k$). The profile cutoff is made after $T$. The fixed-time convergence and continuity of the limiting solution then give the same lower bound up to a smaller constant on $[-h,0]$. At $V_0$,
$$
 r-b\asymp\epsilon,\qquad \rho=-r_u\asymp\epsilon^2,\qquad \zeta=-\rho\tau\asymp\epsilon>0 .
$$
In G30 these persist for $\rho,\zeta$ through $V_0+w$ by the null equations and the estimates just given.

For the equal-energy experiment take the same nonzero $P$ and choose a smooth fixed compact $Q$, supported at nonnegative times, whose derivative is constant $q_*>0$ on $[w/4,3w/4]$ and satisfies $\int (Q')^2=\int(P')^2$. A fixed smooth derivative template with zero mean, rescaled in time by $w$, gives $q_*\asymp w^{-1/2}$. Here $w$ can be arbitrarily small but is fixed before taking limits. Use $\mathcal I=\epsilon P+\epsilon Q(\cdot-V)$.

Without a late pulse let $v_c$ denote the first crossing of $b$ by the selected ray. It is later than $V_0$ and at most $H_0/\epsilon$ by the G30 early mass lower bound and the delay-note speed comparison. Choose $H>H_0+2$ before applying §1. For every onset $V\in[V_0,v_c]$, the §1 estimates apply up to $V+w$. At onset the selected ray lies between $b$ and $b+O(\epsilon)$ and moves by $O(\epsilon^2)$ over the fixed-width strip, since $|B|\lesssim y^2+\epsilon^2$. At $V=V_0$ it is above $b$ at $V+w/2$. At $V=v_c$ it is below $b$ at $V+w/2$, since $B(v,b)>0$ throughout. By continuous dependence on the translated smooth profile on this finite interval, some onset places the crossing at $v_*=V+w/2$. This chooses the delay from the solutions, not from an interior measurement by an exterior observer.

The constants for $\mu$, $D$, weighted energy and the $L^2$ bounds in §1 can be taken independent of $w$ since those estimates require only the incident energy. The pointwise bound on $\theta$ used in the middle interval can be replaced in the Gronwall step by
$$
 \sup_{J_m}|\theta|\le |\theta(v,r_u)|+O_K(\epsilon^{5/2}\sqrt N+\epsilon^3).
$$
In $2\int S\tau$ use Young's inequality with $C_K\epsilon N+C_K|\theta(v,r_u)|^2$ and the already established $L^2_v$ bound. Thus $\theta=\mathcal I'+O(\epsilon)$ at $b$ by the exterior estimate and integration of $\theta_r$ with $|B|\lesssim y^2+\epsilon^2$. Choose $w$ small for $q_*$ to dominate this error.

All labels in $[-h,0]$ stay within $|y|\lesssim\epsilon$ from $V_0$ to $V+w$. Before onset, the same comparison gives $B>0$ above $b$ and the selected ray stays above $b$. The neighbouring radii are ordered and start $O(\epsilon)$ above $b$. The fixed-width displacement estimate applies also to these labels. Thus $|B_r|\lesssim\epsilon$ and $\rho_v=-B_r\rho$ implies $\rho\asymp\epsilon^2$. The equation $\zeta_v=\rho(\theta/r-DrF_\chi/2)$ changes $\zeta$ by $O(\epsilon^2)$ at most over $H/\epsilon$. Therefore $-\tau\asymp\epsilon^{-1}$ on this strip of labels and $2\zeta\theta/(D\rho r^2)\asymp1$ at the encounter. With equal scales but the *unchanged* delay $V_0$ the ray never reaches $b$ during that pulse. Retiming is essential.

## 3. Fixing the entry frame and time window

Work inside a fixed advanced-time strip around $v_*$ contained in $[V,V+w]$. For a radial timelike geodesic set
$$
 h_v=dv/ds>0,\qquad p_g=D h_v,\qquad \alpha=1/(2D h_v^2).
$$
Here $h_v$ denotes a speed, not a partial derivative. A prime below denotes $d/dv$ along the geodesic. Normalisation and the $v$ geodesic equation give
$$
 r_g'=-B-\alpha,\qquad (\log p_g)'=B_r-\alpha\tau^2/(2r).
$$
Indeed $\Gamma^v_{vv}=D_v/D-B_r-BD_r/D$ with the other two radial symbols in that equation zero. The last term in $(\log p_g)'$ must be retained.

On any part of this path lying in $J$ integrate the transport identities on $[r_g(v),r_s]$. Differentiation of the moving lower limit adds $+\alpha\tau^2(v,r_g)$ to the derivative of the squared integral after the boundary term of the transport is included. All estimates work on arbitrary subintervals of this fixed strip. They give
$$
 \int\alpha\tau^2\,dv\lesssim1,\qquad
 \int\alpha|\tau|\,dv\lesssim\sqrt\epsilon,\qquad
 \int\alpha y^2\tau^2\,dv\lesssim\epsilon .
$$
For the first two, the terminal spatial integrals and the integrals of the absolute values of the volume sources suffice, since the initial and outer flux contributions subtract. For the third use the squared transport weighted by $y^2$. The volume terms are $(y^2B_r-2yB)\tau^2+2y^2S\tau$, whose absolute spatial integral is $O(\epsilon)$ by $|B|\lesssim y^2+\epsilon$, $\|y\tau\|_2\lesssim\sqrt\epsilon$, $\|\tau\|_2\lesssim1$ and $|S|\lesssim\sqrt\epsilon$. No bound on the geodesic speed has yet been used.

It follows that the ratio of speeds at any two points of this path is bounded above and below by fixed constants, say $[1/L,L]$, using the lapse bounds. Shoot through $(v_*,b)$ with speed ranging between $1/(2L)$ and $2L$. Along all these paths the speed and $\alpha$ are uniformly bounded away from zero and infinity. Since $B\ge-O(\epsilon)$ on the collar, both $-dr_g/dv$ and $-dr_g/ds$ are bounded between positive constants. The geodesic ODE thus continues uniformly a fixed time both ways inside the strip and collar. Choose $e>0$ small enough so that all paths meet $r=b+e$ on the past segment, and the largest time required is less than half the guaranteed future segment in proper time. The entry speed varies continuously and brackets one. Thus some path enters with $dv/ds=1$. Choose a common window $[0,S]$ with $S$ strictly between the maximal entry delay and the guaranteed future length, measuring proper time from entry. No uniqueness of the shooting parameter is required.

## 4. The recorded tide

In a parallel radial frame the angular axes are equal. Put $X_1=-\alpha h_v\tau$ and $X_2=h_v\theta$. Then $U\chi=(X_1+X_2)/r$ and $X_1 X_2=-\tau\theta/(2D)$. The spherical curvature identity from [the interior sign calculation](../tides.md), or the sphere sectional curvature $2m/r^3$ and $\mathrm{Ric}(U,U)=(U\chi)^2-F+XF_X$, gives
$$
 K_r=2m/r^3-F_X/r^2+\tau\theta/(Dr^2),\qquad
 K_\perp=\frac{q-1-\mathcal F}{2r^2}-G,\qquad
 G=\frac{X_1^2+X_2^2}{2r^2}.
$$
The two angular basis vectors divided by $r$ are parallel along a radial path. The radial axis is then parallel by orthonormality. The sign can also be checked from $K_\perp=(d^2r/ds^2)/r$ using a rotation Jacobi field. Indeed $F_X=q-rq_r/2$ with partial derivative at fixed scalar, so $q_0-rq_0'/2=1-2br+b^2$. With $\mathcal F=y^2+O(\epsilon)$ this gives
$$
 K_r=1+O(\epsilon)+\tau\theta/(Dr^2),\qquad K_\perp=y/r+O(\epsilon)-G.
$$
Section 3 immediately gives $\int|K_r-1|ds\lesssim\epsilon$, $\int G\,ds\lesssim1$ and $\int y^2G\,ds\lesssim\epsilon$. In the equal-scale regime the background errors and weighted squared integral improve to $O(\epsilon^2)$.

For a lower bound, during the passage through $-h\le u\le0$,
$$
 \frac{du}{dv}=\frac{\alpha}{\rho}\asymp\epsilon^{-2}.
$$
Indeed $r_g'=-B-\rho u'$, and the estimates of §2 hold on the surrounding advanced-time strip. Going backwards from the crossing this traverses the entire interval of labels in proper time comparable to $\epsilon^2$, well before reaching entry. There $G\asymp\epsilon^{-2}$ because $|\tau|\asymp\epsilon^{-1}$ and the speed and lapse stay comparable to one. Hence $C_\epsilon:=\int G\,ds$ is bounded above and bounded away from zero. No cancellation of opposite scalar signs can remove the sum of squares.

Finally $|s-s_*|\lesssim|y|$ by the speed bounds, where $s_*$ is the actual crossing time. Thus $\int |s-s_*|G\,ds\lesssim\sqrt\epsilon$. The entry data give $D=1+O_e(\epsilon)$ at $r=b+e$ by the weighted radial integral, so $\dot r(0)=-(1+e^2)/2+O_e(\epsilon)$. The angular identity yields $\ddot y=y-rG+O(\epsilon)$. Variation of constants to $s_*$ gives
$$
 0=e\cosh s_* -(1+e^2)\sinh(s_*)/2+O_e(\sqrt\epsilon).
$$
The source error is bounded by the first moment because the kernel is $\sinh(s_*-s)$. The homogeneous expression has simple zero $2\operatorname{arctanh}e$, giving the claimed time estimate. Testing $G$ against $W$ now proves the formula. A sufficiently short fixed gate with $0\le W\le1$ and $W(s_0)=1$ makes the integral of $|y/r|$ over its support smaller than half the lower bound for $C_\epsilon$. This requires no tuning as $\epsilon$ varies.

## Appendix · Identical pulses and a geometric frame

### Identical translated profiles also suffice

One can remove even the difference of shape. Fix a smooth bump $F_*$ supported in $(0,1)$ whose derivative is one on $[1/4,3/4]$. Enlarge the original G30 bound on $\|P'\|_2$ by $\|F_*'\|_2$ **before** selecting $\delta$ and $T$. Use
$$
 \widetilde P(v)=P(v)+\sqrt w F_*((v-T)/w),\quad 0<w<1,
 \qquad \mathcal I(v)=\epsilon[\widetilde P(v)+\widetilde P(v-V+v_i)] .
$$
Here $P$ is the original early waveform cut off on $[T,T+1]$. The modification is within that last unit interval, has derivative norm $\|F_*'\|_2$ independent of $w$ and vanishes through $T$. The seed proof applies unchanged up to $T$, and the enlarged energy bound covers the rest of its tail estimate. The mass floor can already be taken at $T$ since the nonzero seed requires nonzero incident energy by then. Thus $H_0$ can be chosen independently of $w$.

The second copy starts after $V$. Replace the target time $V+w/2$ in the shooting argument by $V+T-v_i+w/2$. Apply §1 through $V+T+1-v_i$. The entire duration $T-v_i+1$ is fixed, so the displacement during the copy is still $O(\epsilon^2)$ and the same endpoint signs hold. The §1 energy bounds are uniform in $w$ as explained above, hence $\theta=\mathcal I'+O(\epsilon)$ at $b$ with a uniform constant. The derivative at the chosen time is $\epsilon(w^{-1/2}+P'(T+w/2))$. Choose $w$ small enough once and for all. Then $\theta$ is positive of order $\epsilon$ there. This gives the same lower and upper orders with equal energies, equal amplitudes and the same fixed waveform translated in time.

### A geometric entry prescription

One may instead prescribe the frame by a fixed rapidity relative to the future unit normal $\nabla r/\sqrt{\mathcal F}$ at the entry sphere. Take $p_g=e/\sqrt{\mathcal F}$ there, so $-\dot r/\sqrt{\mathcal F}=(e+1/e)/2$. At entry $D=1+O_e(\epsilon)$ by the weighted radial bound and $\mathcal F=e^2+O(\epsilon)$. Thus the new target $h_v=e/(D\sqrt{\mathcal F})$ is $1+O_e(\epsilon)$ and varies continuously. The same endpoint bracket and the estimates above still apply.

### Scope and questions left open

The invariant at a point, the measured tidal matrix, its time integral and a finite object's deformation are different observables. These estimates fix the order of the time integral and identify a concentrated contribution. They do not yield a universal limiting coefficient. The entry time is selected to intersect the retimed ray and the free-fall clock uses the fixed advanced-time normalisation at infinity. The energy-matched construction uses designed shapes and a delay computed from the solution. The effect of nonspherical perturbations is open. The argument gives no astrophysical prediction.

A further test is whether the concentrated coefficient can be computed from the incident profiles and $\lambda/\epsilon$ alone in the limit. That would need a more precise estimate for the lapse through the reflected packet than the two-sided bounds here.
