# How many measurements resolve a missing part of the lens?

D164, 28 December 2026. Can precision inside a fixed field substitute for a wider field or another measurement? [Optical precedents](PRIOR-OPTICS.md) and [a closely matching tomography example](PRIOR-TAIL.md) supply the component methods. This is a conditional GR construction.

**Follow-up.** [D170](kinetic/README.md) uses this same transform on a smooth kinetic seed and proves a linear radial estimate. The specific tapered cluster below remains a stress construction.

## Full data and the cutoff

Use the [static sphere](PRESSURE.md), $s=\sqrt{1-2m/r}$, known smooth lapse $e^\Phi$ at every areal radius, normalised at infinity. Exact local circular speeds everywhere give this by integrating $q=r\Phi'$ with that boundary condition. Set
$$
 R=r e^{-\Phi},\quad A(R)=[(1-q)s]^{-1}.
$$
Assume $0\le q<1$, a regular centre, $m\ge0$, asymptotic flatness with $A-1=O(1/R)$ and smooth decaying derivatives (one more inverse power per derivative). The turning map $dR/dr=e^{-\Phi}(1-q)>0$ runs from zero to infinity. No folds, opacity or trapping. $R$ is optical circumference radius. Misner–Sharp mass at fixed areal radius is invariant.

Measure absolute unwrapped deflection from infinity back to infinity. Angular momentum divided by energy gives impact $b=R^2 d\phi/dt$. Null propagation gives $A^2(dR/dt)^2=1-b^2/R^2$. Double the outgoing integral and subtract the flat sweep $\pi$:
$$
 \alpha(b)=2b\int_b^\infty\frac{A(R)-1}{R\sqrt{R^2-b^2}}\,dR.
$$
For $x=R^2,t=b^2$ put $f(x)=[A(\sqrt x)-1]/x$, $g(t)=\alpha(\sqrt t)/\sqrt t$. Thus $g=If$ where $If(t)=\int_t^\infty f(x)(x-t)^{-1/2}dx$. Exchanging integrations gives $I^2 f(x)=\pi\int_x^\infty f(u)du$ by the beta integral. The decay ensures absolute convergence for $x>0$. Hence $f=-(Ig)'/\pi$. This is also a right inverse for smooth bumps of $g$ away from zero. Writing the integral in the displacement variable moves the derivative onto the bump and $I^2g'=-\pi g$.

**Full profiles determine $A,s,m,\rho,p_r,p_t$ uniquely.** Matching forces equal total stresses but leaves particle identity and decomposition open. Differentiating noisy mass records is another problem. To first weak-field order [Faber and Visser](PRIOR-OPTICS.md) already give $m=2m_{\rm lens}-m_{\rm RC}$ from deprojected profiles. Errors of at most $e_L,e_D$ cost at most $2e_L+e_D$ there, before modelling errors. This does not apply to raw projected masses.

**Finite aperture.** Suppose two models agree for $0<b\le B$. Use differences in the same order. For $0<R<B$ differentiate the integral starting at $B^2$ and change variables:
$$
 \Delta A(R)=-\frac{R^2}{\pi}\int_B^\infty\frac{\Delta\alpha(b)}{(b^2-R^2)^{3/2}}\,db,\qquad
 \Delta(m/r)=\frac{(1-q)s_1s_2(s_1+s_2)}2\Delta A.
$$
If the unmeasured difference has magnitude at most $\eta$ radians,
$$
 \frac{|\Delta m|}{r}\le|\Delta A|\le\frac{\eta}{\pi}\left[(1-R^2/B^2)^{-1/2}-1\right].
$$
Use $d[b/\sqrt{b^2-R^2}]/db=-R^2/(b^2-R^2)^{3/2}$. The coefficient for $A$ is the exact supremum per unit tail amplitude, approached by smooth windows tending to one on $(B,\infty)$. Amplitude for physical realisation may shrink with the window. The loss is quadratic well inside and deteriorates at the edge. A bound $|\Delta\alpha|\le K/b$ gives instead $K(\tan\theta-\theta)/(\pi R)$ with $\theta=\arcsin(R/B)$ by $b=R/\sin u$. This assumes **identical interior records**. At $R/B=1/2$ the first bound gives $0.04924\eta$ in compactness. For 200 km/s an independent bound $\eta=9.0\times10^{-7}$ rad would certify under 10% of $m_c$ in tail error alone.

## Realising the invisible perturbation

Take $m_0=Mr^3/(a^2+r^2)^{3/2}$ with $0<M/a<1/10$. Then $0\le y_0\le2M/(3\sqrt3 a)<1/6$ and $\rho_0=3Ma^2/[4\pi(a^2+r^2)^{5/2}]$. Set $q=y_0/(1-2y_0)$ and $\Phi=-\int_r^\infty q(u)du/u$. The field equations give $p_r=0$, $p_t=q\rho_0/2$. This is an Einstein cluster. At each shell random orbital planes and senses give zero flux and two equal transverse second moments, with speed $\sqrt q<1$. Streams follow circular geodesics. The distribution is singular in velocity and satisfies strict DEC at finite radii.

Prescribe $\Delta\alpha=\epsilon h$, with $h$ a smooth nonzero bump compactly supported in $B<b<C$. Use the right inverse above, add $\Delta A$ to $A_0$ and set $m=r[1-((1-q)A)^{-2}]/2$ **holding the lapse fixed**. The change in $A$ is smooth in $R^2$, is $O(R^2)$ at zero and vanishes for $R\ge C$. Put derivatives on the translated bump under the integrable square-root kernel. Hence $\Delta m/r^3$ is smooth and even near zero. The stresses vary continuously with $\epsilon$ there too (divide $D,S,P$ by $4\pi r^2$ using the even expansion). The affected ball is compact. Its strict density and DEC margins persist for small enough $|\epsilon|$. The exterior and ADM mass agree. For $\epsilon>0$ and $h\ge0$ the mass decreases at **every** positive $R<B$ and the density must change somewhere inside. The differences need not obey DEC.

For non-negative pressures first change the background to $p_r=\lambda\rho_0\chi(r)$ with a smooth non-negative cutoff equal to one through $r=C$ and zero beyond $2C$. Recompute $q=(y_0+S)/(1-2y_0)$, $\Phi$ and $P$ before freezing the lapse. Near zero $S'\ge0$ and $p_t(0)=\lambda\rho_0(0)>0$. On the remaining compact region through the taper the original $p_t$ has positive minimum. Sufficiently small $\lambda>0$ preserves strict DEC, $q<1$ and positive transverse pressure. Since $\Phi\le0$, $R\ge r$, so the affected ball lies within the positive radial-pressure core. A still smaller perturbation preserves both signs. These perturbed equilibria have **no demonstrated microphysics, material sound cone, collective stability or formation history**.

A simpler example with a specified particle model is to add a smooth, sufficiently small mass bump supported strictly within a shell to $m_0$, recomputing $q$ by the zero-radial-pressure rule. Positivity of $m'$ persists on the shell. Both Einstein clusters agree outside the shell, including all exterior orbits and rays turning there. One circular speed where the bump is nonzero separates them. Here the entire lapse no longer agrees. These examples redistribute real energy.

## Which extra measurement?

A small radial epicycle at known radius gives one mass value if the local lapse and derivatives are known. For proper time $\tau$ and fixed specific energy and angular momentum $E,J$,
$$
 (dr/d\tau)^2=s^2(E^2e^{-2\Phi}-1-J^2/r^2).
$$
The bracket and its derivative vanish at the orbit, giving $E^2=e^{2\Phi}/(1-q)$ and $J^2=r^2q/(1-q)$. Differentiate twice and multiply minus half the second derivative by $(e^{2\Phi}/E)^2$ to obtain the coordinate-time frequency
$$
 \kappa^2=\frac{e^{2\Phi}s^2}{r^2}\,[rq'+2q(1-q)] .
$$
This inverts for $s^2$ when the bracket is positive. For the particle example the bracket equals $[m'+y(1-6y)]/(1-2y)^2>0$ at positive radii. The common-lapse perturbation retains this stability of test orbits, including for sufficiently small $\lambda$ by continuity away from zero and the positive leading $q\propto r^2$ near zero. In vacuum the frequency squared divided by the circular frequency squared is $1-6M/r$. The local probe is [known](PRIOR-TAIL.md). Near marginality it is ill-conditioned.

**Exact count.** Suppose the continuous difference of the two missing deflection curves on $(B,\infty)$ changes sign at most $k$ times, ignoring zero intervals. Then agreement at $k+1$ distinct interior mass values ($0<R_i<B$), in addition to the common lapse and inner deflection curve, forces complete equality. Any $k$ such radii can fail. With unrestricted sign changes no finite list universally suffices. The condition is on the **difference**, not monotonicity of each profile. The count concerns point measurements of mass or equivalent calibrated frequencies, not arbitrary encodings or direct access to a tail integral.

To prove it set $x_i=B^2-R_i^2$, $u=b^2-B^2$. Agreement means the tail difference is orthogonal in $db$ to $K_i=(x_i+u)^{-3/2}$. For ordered distinct positive $x_i$ and ordered distinct positive $u_j$, every square minor of this kernel is positive. Indeed write the kernel as the integral of $e^{-x_i t}e^{-u_j t}$ against $t^{1/2}dt/\Gamma(3/2)$. Expanding the determinant and symmetrising yields the integral over ordered $t$ of the two exponential determinants multiplied together. Each determinant is nonzero since a sum of $n$ distinct real exponentials has at most $n-1$ distinct zeros (divide by the first exponential, differentiate and use Rolle inductively). Both have the same sign by continuity on the connected ordered domain. The integrals converge absolutely. This rederives the [known sign rule](PRIOR-TAIL.md).

For $j\le k$ sign changes choose one separating $u$ at each switch. Take $j+1$ rows, form the determinant with those fixed columns in increasing order and last column variable. This linear combination of kernels changes sign just at the switches by column permutation. Up to overall sign its product with the difference is non-negative, strictly positive on an interval if the difference is nonzero. This contradicts orthogonality. Thus the tail agrees and full inversion applies.

Conversely, put $k+1$ non-negative smooth nonzero bumps on disjoint ordered exterior intervals. The $k$ by $k+1$ matrix of integrals of the kernels against them has positive ordered maximal minors by multilinearity. Alternating signed maximal minors give nonzero coefficients in its kernel. The sum has exactly $k$ sign changes and is physically realisable at small amplitude by the preceding construction. For $k=0$ use one bump. No additional interior radius can agree by the upper bound. Even adaptive deterministic choices on the baseline can be defeated by using the radii selected on its transcript. No uniform finite-precision guarantee follows, since the bumps can be scaled down indefinitely.
