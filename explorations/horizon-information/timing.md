# Can a small change of mass stop the pulses meeting?

**D70 · A sensitivity test in the same theory**

[The collision](collision.md) starts with an exactly undisturbed region between the pulses. Here we change that assumption by one physical parameter. The region between the leading edges still has constant scalar, but carries an extra positive spherical mass $M$. It is an exact solution with the same action. This gives a controlled test of a possible effect of earlier infall. We do not assume the scalar scattering in [the one-exterior experiment](incoming.md) automatically prepares such a region.

There are three scales. With $H=1$ and small $\lambda$, an extra mass of order $\lambda^3$ can move the crossing by a pulse width relative to the target sphere. A mass of order $\lambda^2$ can stop the original pair meeting at all. If we compensate for the change by retiming the two pulses, a gap mass comparable to the squared amplitude suffices to keep the scalar contraction bounded.

## An invariant timing experiment

Use the initial trapped slice at fixed $r_+>b$ and write
$$
 A_M(r)=a^2(r)+2M/r,\qquad \ell_M=\sqrt{\lambda^2+2M/b},\qquad
 B_M=\int_b^{r_+}\frac{dr}{A_M(r)},\qquad
 S_M=\int_0^{r_+}\frac{dr}{A_M(r)}.
$$
The unshifted $a^2=(r-b)^2+\lambda^2 C(r)$ has $C=1$ below $b$ and $C=(b+\int_b^r z^2G(z^{-2})dz)/r$ above it within the collar. Shifting the mass integration constant does not change the matter equations. The radial metric inside the gap is $A_M(-d\eta^2+dt^2)$, with $dr/d\eta=-A_M$. This is the exact domain of dependence between the initially disjoint pulses, up to first contact. In the shifted Cauchy data replace $h$ and $h_+$ by their shifted values, including in the extrinsic curvature constraint.

Hold the **initial proper separation** of the leading fronts fixed at $2\sqrt{A_0(r_+)}B_0$. The necessary conformal travel time from either side is
$$
 L_M=B_0\sqrt{A_0(r_+)/A_M(r_+)} .
$$
First contact occurs at positive radius exactly when $L_M<S_M$. Finite signal speed prevents either pulse changing the intervening solution ahead of its own front. Here we are comparing the leading null characteristics in the development of the intervening data. If the geometry instead ends before the characteristics intersect, their futures cannot meet through that gap. This statement assumes no continuation through a singularity. For any fixed member, smooth vanishing at each leading front permits local continuation from the unperturbed side up to any regular first contact. Equivalently, use the characteristic strip estimate on arbitrarily thin strips along the two compact regular rays, with constants allowed to depend on that member.

## Where the margin vanishes

Let $\alpha=M/(b\lambda^2)$ be bounded, $s=\sqrt{1+2\alpha}$ and $d=r_+-b$. Uniformly as $\lambda\to0$,
$$
 B_0=\frac{\pi}{2\lambda}-\frac1d+o(1),\qquad
 S_M=\frac{\pi}{\lambda s}-\frac1d-\frac1b+o(1),\qquad L_M=B_0+O(\lambda).
$$
For $B_0$ replace $C$ by one. Smoothness and constancy below $b$ give $C(b+x)=1+O(x^2)$, hence an integrated error $O(\lambda)$ by comparison with $\lambda^2x^2/(x^2+\lambda^2)^2$. For $S_M$ replace $C(b+x)+2b\alpha/(b+x)$ by $s^2$. On a small symmetric neighbourhood its linear Taylor correction in the inverse denominator is odd. The remaining errors integrate to $O(\lambda)$, bounded by multiples of
$$
 \frac{\lambda^2x^2}{(x^2+\lambda^2)^2}+
 \frac{\lambda^4x^2}{(x^2+\lambda^2)^3}.
$$
Outside that neighbourhood use dominated convergence, even near $r=0$, since the positive mass term only decreases the integrand. The two elementary arctangents give the constants.

Consequently the critical mass satisfies
$$
 \boxed{\frac{M_{\rm crit}}{b\lambda^2}
  =\frac32-\frac{8\lambda}{\pi b}+o(\lambda)} .
$$
Indeed set $S_M=L_M$ and expand $1/s$ near $\alpha=3/2$. There is exactly one threshold. We do not assume monotonicity of $S_M/L_M$. On $M=O(\lambda^2)$ the derivative of $S_M$ is at most $-c/\lambda^3$ by restricting to $|r-b|<\lambda$ (use one-sided comparisons at zero). Meanwhile $|L_M'|\le C/\lambda$. For $M\ge K\lambda^2$ up to a small fixed mass, $S_M\le C'/\sqrt M$ by quadratic comparison whereas $L_M\ge c'/\lambda$. Take $K$ sufficiently large. For larger $M$, $S_M\le r_+^2/(4M)$ and $L_M\ge c''/(\lambda\sqrt{1+M})$, so no later threshold is possible.

At $M=o(\lambda^2)$, $M>0$, the shift is
$$
 L_M-B_M\sim\frac{\pi M}{2b\lambda^3}.
$$
Indeed $B_0-B_M$ is the integral of $2M/(r A_0 A_M)$ above $b$. Set $r=b+\lambda x$ and use $\int_0^\infty(1+x^2)^{-2}dx=\pi/4$. The separation adjustment is only $O(M/\lambda)$. A fixed conformal width represents an initial proper width tending to a nonzero constant. Timing relative to $r=b$ can be very sensitive even before the ability to meet is lost.

## Retiming and a conditional cutoff

Instead launch with proper separation $2\sqrt{A_M(r_+)} B_M$. The fronts now meet at $b$. Let $M,\lambda\to0$ with no ordering. On the fixed collar $A_M$ and its derivatives are uniformly bounded and $A_M(b)=\ell_M^2$. The background again has $h\asymp k$ and $\int k=O(1)$ in the long strip. On the overlap $\bar r=b+O(\ell_M^2)$ and $h=\ell_M^2[1+O(\ell_M^2)]$ since $A_M'(b)=O(M)$. On fixed initial portions the limiting linear equations are unchanged. The scalar potential still varies on the scale $\lambda^2\le\ell_M^2$. Thus every estimate through equation (9) of [the proof](collision.md) holds with $\lambda$ replaced in the metric estimates by $\ell_M$. Take $\rho=o_{(\lambda,M)\to(0,0)}(1)+O(\varepsilon^2)$ including $\ell_M^2$, with the strip tail controlled by the same compact-interval argument. For the mass comparison subtract the shifted background at the same radius. The additional difference from $2M/r$ between $r$ and $\bar r$ is $O(M\varepsilon^2)$, within the error in (11). On a plateau,
$$
 |(\nabla\chi)^2|\asymp\frac{\varepsilon^2}{\lambda^2+2M/b},\qquad
 \Delta m\asymp\varepsilon^2+\frac{\varepsilon^4}{\lambda^2+2M/b}.
$$
Here $\Delta m$ excludes the seed $M$. A seed $M\gtrsim\varepsilon^2$ keeps the gradient bounded and the new mass variation of order $\varepsilon^2$. The unseeded example shows that the energy of the two later packets alone cannot justify such a lower bound on the **earlier** mass.

[Quadrature checks](timing_check.py) use the permitted choice $C=1$ through $r_+$. The issue left open is how much mass and continuing flux an early pulse from one exterior must leave between the two signals it produces. A scalar tail there would invalidate the static-gap assumption. See [the scattering comparison](incoming.md) and [the smooth crossflow antecedents](collision.md).

## A travel-time bound with continuing flux

The following necessary condition does **not** assume the gap stays quiet. It tests whether an outgoing characteristic can still be at or above $b$ when a second signal catches it. Restrict to a smooth trapped collar $b\le r\le r_+$, with every ingoing ray used below starting on $r=r_+$. In the [coupled notation](collision.md) put
$$
 A=-r_u,\quad B=-r_v,\quad D=\frac{\Omega^2}{2A},\quad
 \mathcal F=\frac{4AB}{\Omega^2},\quad
 \mu=\frac r2(\mathcal F-a^2(r)).
$$
Here $a^2$ is the **unshifted** function. Both $A,B$ are positive. Along each fixed $v$ one has
$$
 (\log D)_u=-r\phi_u^2/(2A)\le0,\qquad
 \frac{\partial(rB)}{\partial r}\bigg|_v=\frac D2(q-1).
$$
These follow directly from the null constraint and the mixed radius equation. Subscript $+$ denotes the value at $r_+$. The increment $d\zeta=D_+(v)dv$ equals $ds_+/\sqrt{\mathcal F_+}$ for initial proper length $ds_+$ along that slice. This gives a physical calibration invariant under null relabelling. It labels the incoming signals. Neither a proper time on a null path nor a calibration against infinity is assumed.

**What sources the initial mass?** At fixed $r=r_+$, $du/dv=-B/A$. Differentiating the spherical mass and using the null constraints gives
$$
 \mu_v=-B(q-q_{\rm bg})/2+r^2 A\phi_v^2/\Omega^2,\qquad
 \mu_u=-A(q-q_{\rm bg})/2+r^2 B\phi_u^2/\Omega^2 .
$$
Combine the derivatives along the slice. The potential cancels, giving
$$
 \frac{d\mu_+}{d\zeta}=\left.\frac{r^2}{2}\left[
 \left(\frac{\phi_v}{D}\right)^2-\left(\frac{B\phi_u}{AD}\right)^2
 \right]\right|_{r=r_+}.
$$
Thus one needs an initial mass value and the **difference** of two directional fluxes. In the interior velocity data used earlier these squares coincide on the slice. Even nonzero kinetic energy there can coexist with zero excess mass.

Here $q_{\rm bg}-1=(r-b)(3r-b)+\lambda^2(rC)'=(r-b)(3r-b)+\lambda^2r^2G(r^{-2})\ge0$. Suppose a function $M_*(v)$ satisfies
$$
 M_*(v)\le \mu_+(v)-\frac12\int_b^{r_+}[q(r,v)-q_{\rm bg}(r)]_+\,dr .
$$
It suffices to use an upper bound on the integral. If a ray ends before reaching $b$, use the integral over its available portion through the test ray. Since $D\le D_+$, integrating the second identity inward and using $(ra^2)'=q_{\rm bg}-1$ gives $rB\ge D_+[ra^2/2+M_*]$. Hence on an outgoing ray $u$ constant,
$$
 -\frac{dr}{d\zeta}\ge\frac{a^2(r)}2+\frac{M_*}{r},\qquad
 \Delta\zeta+2\int\frac{M_*}{r a^2(r)}\,d\zeta\le 2B_0 .
$$
The last inequality holds as long as the ray remains in the collar. If $M_*\ge M\ge0$, one has the sharper direct comparison $\Delta\zeta\le2B_M$, attained in the quiet solution. A corrected mass floor much greater than $\lambda^2$ leaves only $O(1/\sqrt M)$ delay to reach $b$. A delay of order $1/\lambda$ would then be too long.

One can even test a varying budget without the unknown path $r(\zeta)$. For $M_*\ge0$ put $y=(r-b)/2$ and take any real smooth test function $g$ vanishing at the start of the delay. The previous inequality gives
$$
 y'+y^2\le -\frac{\lambda^2 b}{4r_+}-\frac{M_*}{2r_+},\qquad
 \int\left(\frac{\lambda^2 b}{4r_+}+\frac{M_*}{2r_+}\right)g^2\,d\zeta
 \le\int (g')^2\,d\zeta .
$$
Indeed integrate by parts, discard the nonpositive final term $-y g^2$ and complete the square. With $g=\sin(\pi\zeta/(2\Delta\zeta))$ starting at $\zeta=0$, any ray still present at a delay of order $1/\lambda$ requires the $g^2$-weighted mean of $M_*$ to be $O(\lambda^2)$. For bounded scalar displacement the potential correction in the definition of $M_*$ is $O(\lambda^2)$ on this collar. The theorem does not supply the mass history on $r_+$, a lower bound on it from incident energy alone, or a bound on what happens after the ray passes $b$.
