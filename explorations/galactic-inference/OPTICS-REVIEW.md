# Independent check of the finite-aperture result

D164, 28 December 2026. This tests whether measuring local dynamics can compensate for missing large-impact deflections in the exact spherical inverse problem. A counterexample would be a tail with at most $k$ changes of sign invisible at $k+1$ positive interior radii. The lower bound would also fail if the scalar null functions forced a singular centre, a negative pressure or a change in the common lapse once the Einstein equations were imposed.

**Verdict.** The conditional result in [OPTICS.md](OPTICS.md) survives. I checked the written argument and obtained the count independently by Rolle's theorem below. I used the [optics](PRIOR-OPTICS.md), [tail](PRIOR-TAIL.md) and [stress](PRIOR-STRESS.md) searches for scope. The scalar constructions and orbit inversion have precedents. This is a check of the mathematics, with no independent priority claim or specialist review.

## Optical factors and normalisation

Dividing the spatial metric by $e^{2\Phi}$ gives radial length $dR/[(1-q)s]$. Conservation of $R^2d\phi/dt$ and unit optical speed give the stated angular integral. Substituting $R=b/\sin\theta$ gives $\alpha=2\int_0^{\pi/2}(A(b/\sin\theta)-1)d\theta$. This checks the flat subtraction, the sign for $A\ge1$ and $O(1/b)$ decay. The squared-radius substitution cancels the factor of two.

As an independent right-inverse check, a unit step $g(t)=\mathbf1_{t<c}$ in squared impact has inverse $f(x)=1/(\pi\sqrt{c-x})$ for $x<c$ and zero elsewhere. Its forward integral is exactly the step by the beta integral. Superposing these steps with weights $-g'(c)dc$ recovers every smooth compact bump. Below the support, integration by parts gives the minus sign and the factor $1/2$ in squared impact. Changing back to $b$ gives $dt=2b\,db$, cancelling the half and the divisor $b$ in $g$. The result is precisely the stated $\Delta A$. For general full data, $f=O(x^{-3/2})$ at infinity makes the iterated Abel integral absolutely convergent. Inverting at fixed lapse gives the stated positive mass multiplier, bounded by one because $0<s_i\le1$ and $0\le q<1$. The remaining Einstein equations recover total stresses. At jumps this means one-sided limits or equality almost everywhere.

Both tail integrals check, including the $1/b$ case by integrating $\tan^2\theta$. Smooth windows attain the claimed limiting ratio by dominated convergence at each fixed $R<B$. This tests sharpness for $A$ per unit amplitude. A single prescribed physical amplitude need not work for the whole sequence. At $R/B=1/2$ the factor is $0.04924271$, giving $0.099579$ of $m_c$ for the stated example. The weak-field error follows directly from the triangle inequality applied to the deprojected relation.

## Centre, matching and pressure

The seed compactness peaks at $r=\sqrt2a$. Its derivative of mass is $3Ma^2r^2/(a^2+r^2)^{5/2}$, and conservation at $S=0$ gives $2P=qD$. An isotropic mixture in the tangent plane has precisely those second moments. The shell modification can keep both $m'>0$ and $y<1/6$ by choosing it small in $C^1$. Integrating the lapse inwards from infinity leaves the exterior unchanged. That separate example does change the lapse within the shell.

For the main construction the order of choices matters. Fix $C>B$ and the non-negative taper first. Near the centre $S'=4\pi\lambda r\rho_0(2-5r^2/(a^2+r^2))$ where the taper is one. Thus $P>0$ for small positive radii. Farther out, compactness of the remaining closed annulus through $2C$ allows one small $\lambda>0$ to work throughout. Beyond the taper the seed is unchanged.

Freeze this lapse. With $q=q_2r^2+O(r^4)$ and $m=dr^3+O(r^5)$ the central values are
$$
4\pi\rho(0)=3d,\qquad 4\pi p_r(0)=4\pi p_t(0)=q_2-d.
$$
Initially $d=M/a^3$ and $q_2=(1+3\lambda)d$. The smooth Abel perturbation changes $d$ continuously while holding $q_2$ fixed. Its translated integral is smooth in $R^2$ and vanishes above its support, so the central expansions extend smoothly and the outer match needs no layer. All pressure and DEC margins have a positive minimum on the affected closed ball since $r\le R\le C$ there. Taking the perturbation sufficiently small now works for either sign. A positive tail lowers $m$ at every positive interior radius, which also forces a density change by integration from zero. A prescribed equation of state could remove the freedom.

## Epicycles and the count

At fixed $J$, use $V=e^{2\Phi}(1+J^2/r^2)$. The circular conditions are $E^2=V$ and $V'=0$. Converting the linear radial oscillator to time at infinity gives $\kappa^2=s^2 e^{2\Phi}V''/(2E^2)$. Substitution yields the stated bracket. For $q=y/(1-2y)$ its numerator after clearing $(1-2y)^2$ is $m'+y-6y^2$, positive for the seed and small shell changes. In Schwarzschild this gives the ratio $1-6M/r$. The taper changes the bracket by a small amount on a compact annulus and its central leading term is $4q_2r^2$. The final optical perturbation leaves the bracket fixed. Only a calibrated frequency in the stable regime yields a mass this way.

For an independent zero count, put $h=\Delta\alpha$, $u=b^2-B^2$ and $F_\nu(x)=\int_B^\infty h(b)(x+u)^{-\nu}db$. Start at $\nu=3/2$. If $c$ separates two successive signs in $u$, then
$$
\frac{d}{dx}\big[(x+c)^\nu F_\nu(x)\big]
=\nu(x+c)^{\nu-1}\int_B^\infty\frac{(u-c)h(b)}{(x+u)^{\nu+1}}db .
$$
The new numerator has one fewer sign change. Each step preserves integrability at infinity and differentiation is valid locally for $x>0$. Each step loses at most one distinct zero by Rolle's theorem. Starting with $k+1$ zeros would therefore force a zero for a nonzero one-sign input, impossible. The map $x=B^2-R^2$ reverses order but preserves distinct radii.

Conversely, any $k$ distinct interior radii impose $k$ homogeneous linear conditions on $k+1$ non-negative, nonzero bumps with disjoint supports. A nonzero solution exists and has at most $k$ switches, hence exactly $k$ by the same argument. This confirms the determinant proof, including its sign convention when the rows are sorted in $x$. For an adaptive deterministic scheme fix the background before recording the selected radii, then choose the bumps inside the already fixed $(B,C)$. Repeated radii only reduce the count. The baseline and alternative now give identical transcripts.

What remains open is whether a physical model bounds the sign changes of *differences* of admissible tails and gives separation large enough to distinguish them with noisy probes. The count applies to exact interior point measurements and absolute unwrapped scattering. It supplies no corresponding count for observed shear.
