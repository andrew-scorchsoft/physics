# D82. One exterior and a sharp local response scale

Set the Schwarzschild radius to one. Take real spherical massless test fields on the fixed stationary extension, with radiation $F(v)=\lim_{r\to\infty}r\phi(v,r)$ smooth and compactly supported on one past null infinity. The past horizon and other incoming interior branch carry zero waves. Normalise energy as $\int |F'|^2dv\le1$, suppressing the common solid-angle factor. Use ingoing coordinates $g_2=-f dv^2+2dv\,dr$, $f=1-1/r$. Inside let $d\eta/dr=1/f$, $\eta=(u+v)/2$. Then $g_2=f du\,dv$ and $r_u=r_v=f/2<0$. The right future horizon is $u=-\infty$. Place the target at $v=0$ and any marked $r$ in a fixed compact interval $[r_0,r_1]\subset(0,1)$. Coordinates for the local experiment are translated to put the target at the origin. All constants below can depend on that interval and chart.

The response matrix is the linear part in the two target logarithmic slopes of the Gravity 28 affine prediction, with the *actual calibrated induced physical traces held fixed*. Its optimal smallest singular value over two such incoming waves is of order $h^2$, uniformly for small squares of side $h$. Two fixed compact illuminations suffice for the lower bound. The gradient matrix itself has smallest singular value bounded below by a positive constant. These statements concern accessibility and conditioning. Inference with unknown incident-to-edge transfer would require additional information.

## Finite-time preparation

Write $\psi=r\phi$, $J=f'/r=1/r^3$. The spherical wave equation gives $\partial_r(2\psi_v+f\psi_r)=J\psi$. Let $P_t$ be the flow of $dr/dt=f(r)$ and suppose the prescribed horizon trace $U(v)=\psi(v,1)$ vanishes before $v_0$. Integrate in radius, then on outgoing rays, to obtain
$$
 \psi(v,r)=U(v)+\tfrac12\int_{v_0}^v
 \int_1^{P_{(s-v)/2}(r)} J(\rho)\psi(s,\rho)\,d\rho\,ds .
$$
For $r\ge r_0$, negative flow times keep the radius between its starting value and one. On any finite slab the $n$th iterate costs at most $[(v-v_0)\|J\|_1/2]^n/n!$ in sup norm. Smoothness follows from the smooth flow and integration endpoints, including at the horizon. Time derivatives obey the same equation with differentiated inputs by time translation and zero prehistory. Taking the limit at infinity gives
$$
 F(v)=U(v)+\tfrac12\int_{v_0}^v\int_1^\infty J(\rho)\psi(s,\rho)\,d\rho\,ds.
$$
Eliminating $U$ replaces it by $F$ and the inner lower limit by infinity in the first formula. The same uniqueness estimate applies. Thus a smooth cutoff of $F$ made after the target, within a fixed finite further interval, gives compact incoming data leaving the whole sample unchanged. The prehistory ensures no past-horizon or other interior inputs. For fixed choices of $U$ on a fixed slab, all incident Sobolev norms are finite. A common fixed positive scaling meets the energy and local amplitude budgets. No interior data are set independently.

## Uniform bound on the reflected derivative

The bound holds even for arbitrarily early starts. Outside put $x'=dx/dr=1/f$, $w=v-2x$, and $W=fJ\ge0$. Then $4\psi_{wv}+W\psi=0$ and
$$
 \partial_w(\psi_v^2+W\psi^2/4)+\partial_v(\psi_w^2+W\psi^2/4)=0
$$
because $W$ depends on $v-w$. Integrate over a rectangle starting at $v_0$ before the signal and ending at zero. Drop the nonnegative flux through $v=0$ and let the two $w$ endpoints tend to $-\infty,+\infty$. This gives $\|U'\|_{L^2(v\le0)}\le\|F'\|_2$. The limits on this finite time slab follow directly from the radiation version of the preceding integral formula. In particular $2\partial_v|_w\psi=2F'+\int_\infty^r J\psi\,d\rho$ tends uniformly to $2F'$ or $2U'$ and $W\to0$ at both ends.

Inside define
$$
 X=r\phi_v,\qquad Y=r\phi_u,\qquad k(\eta)=-f/(2r)>0.
$$
The physical equation gives $X_u=kY$, $Y_v=kX$, with $X(-\infty,v)=U'(v)$ and $Y(u,v_0)=0$. Both $k$ and $k^2$ are integrable from $-\infty$ to $\eta(r_0)$ since $\int k\,d\eta=\tfrac12\log(1/r_0)$ there and $k$ is bounded. For the pair $(X-U',Y)$, the only inhomogeneous term is
$$
 \int_{v_0}^v k((u+s)/2)U'(s)\,ds,
$$
bounded by $\sqrt2\|k\|_2\|U'\|_2$. Each remaining transport integrates a component against $2k\,d\eta$ over an earlier interval. Iteration is bounded by the exponential series, with total cost at most $\exp(2\|k\|_1)$. Hence
$$
 |X-U'|+|Y|\le C
$$
independently of illumination duration. The regular solutions above are bounded on each finite slab, so the iterated remainder tends to zero. In particular the $u$ derivative is bounded throughout the local square. The $v$ derivative may contain the unbounded pointwise direct signal, but its integral over an edge of length $h$ is $O(\sqrt h)$.

## Two independent pulses

Temporarily before rescaling, use an early horizon derivative smooth, nonnegative, supported in $[-1,-1/2]$ and of integral one. Take the late derivative nonnegative, at most one, zero before $-\epsilon$ and one near zero. Their primitives start at zero and may be smoothly continued after the sample. Positive iteration gives $X\ge U'$ and $Y\ge0$ through the sample. On the early pulse
$$
 Y_E(p)\ge \min_{r(p)\in[r_0,r_1],\,s\in[-1,-1/2]} k(\eta(p)+s/2)>0.
$$
The upper estimate with the unscaled $\|U'\|_2$ bounds $X_E(p)$ and $X_L$ through the sample uniformly in $\epsilon$. On the late pulse, $X_L(p)\ge1$ and $Y_L(p)\le\epsilon\|k\|_\infty\sup|X_L|$ by the zero prehistory. Choose a fixed sufficiently small $\epsilon$. The determinant $X_L Y_E-X_E Y_L$ is bounded below by a positive constant, and all entries at the target are bounded. Division by radius and fixed scaling as above give a uniform positive lower bound on the smallest singular value of the two rows $(\phi_v,\phi_u)(p)$. An instrument measuring also $\phi_{uv}$ could solve directly for the slopes via $\phi_v z_u+\phi_u z_v=-\phi_{uv}$. This derivative experiment is different from the scalar experiment.

## What survives for two scalar readings?

Assume the induced physical traces on the two past edges are calibrated and known. Subtract each known common corner value $d$ from both traces and the target reading. A constant solves the physical wave equation for every radius, so this centring is exact. Use $A(u)=\phi(u,-h)-d$, $B(v)=\phi(-h,v)-d$ in translated coordinates. For the two fixed smooth waves, $\|A\|+\|B\|=O(h)$ in sup norm uniformly by compactness. For arbitrary energy-bounded waves, the preceding transport bounds give $\|A\|=O(h)$, $\|B\|=O(\sqrt h)$.

Let $q_u,q_v$ be the coefficients of the trial slopes in the normalised radius transport of Gravity 28. They satisfy $q_u=u+O(h^2)$, $q_v=v+O(h^2)$ throughout the square, including for bounded noisy coefficients. The reduced solution's slope coefficients have free terms
$$
 q_i(u,-h)A(u)+q_i(-h,v)B(v)
$$
and a double integral against the supplied potential of norm $O(h^2)$. The free terms are $O(h)(\|A\|+\|B\|)$, so summing the integral iteration and evaluating at the target gives the row
$$
 -h\,(B(0), A(0))+O(h^2)(\|A\|+\|B\|).
$$
Every energy-bounded pair therefore has second column $O(h^2)$ and smallest singular value at most $C h^2$. For the two fixed smooth waves, Taylor expansion gives the row $-h^2(\phi_v,\phi_u)(p)+O(h^3)$. The lower bound on the gradient matrix gives the matching $c h^2$. Even without centring, the upper order holds under the unit trace cap of Gravity 28 by expanding all three corner terms. For the lower bound and error estimate use the centred procedure explicitly.

With absolute target errors $\delta$ and supplied Hessian error $\eta_{\rm err}$ the two fixed waves have a slope error bound $C(\delta/h^2+\eta_{\rm err} h)$. Indeed the true-slope radius error $O(\eta_{\rm err}h^2)$ multiplies centred traces of size $O(h)$ and the kernel discrepancy likewise acts on an $O(h)$ solution over area $h^2$. The inverse matrix costs $O(h^{-2})$. This is an upper estimate for known traces, not a minimax claim for unknown scattering. The measurements cannot be returned through the horizon. The result uses a stationary test-field background and gives no guarantee under backreaction.
