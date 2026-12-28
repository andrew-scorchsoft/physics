# Why a fixed anisotropic cloud is different at high angular degrees

D180 · [Previous energy sign criteria](PRIOR-LIMIT.md) · [Conventions](FIELD.md)

Fix the optically changed R404 star with nonzero one-signed bump. On a regular open set of its occupied core $F_L\ne0$. Otherwise the correction would have no angular part on accessible orbits and would have isotropic stresses. The isotropic uniqueness argument in [R408](../kinetic/RANGE.md) would then give identical mass profiles. Smoothness gives the open set, and the circular and radial sets have zero measure.

**Claim.** In every sufficiently large individual total angular degree $l$, there are smooth compact particle rearrangement generators for which the constrained quadratic energy is negative, and others for which it is positive. The threshold may depend on the fixed star. These are initial directions, not eigenfunctions. This rules out a uniform extension of the positive canonical energy argument to that star. It does **not** prove growth or even exclude a different positive conserved form.

## Which energy?

For a real canonical generator $g$, put $h=\{g,F\}$, choose the free TT initial variations zero, and solve the linear constraints in [FIELD §1](FIELD.md). Use the generated quadratic form
$$
 \mathcal E(g)= -\int (Tg)h\,dx\,dp+Q_c((h,0,0),(h,0,0)).
$$
Indeed the particle rearrangement has second derivative $\{g,\{g,F\}\}$ which pairs with $E$ to give the first term by parts. Remaining second derivatives of the path pair with vanishing first field variations of the background-lapse Hamiltonian. The first-order field variation enters $Q_c$. This is the constrained second variation on generated linear data, with the convention of a full second derivative. We need no assertion that every finite perturbation integrates to a specific nonlinear family. In the positive band this expression agrees with $Q$ since $h=-S Tg$. Here we use no inverse of the torque multiplier.

By [FIELD §§1–2](FIELD.md), $|Q_c((h,0,0),(h,0,0))|\le C_0\|h\|_{1/D}^2$ with $C_0$ independent of angular degree. Only the upper estimates on moments, auxiliary fields and the Hessian are needed. They are estimates on the full three-dimensional spaces before any harmonic restriction.

## Choose a harmonic before localising

Use the frame and angles of [ORBITS §2](ORBITS.md) on regular tori. At an interior point in the open set above, define $a=2JF_L/D\ne0$. A generator with right weight $k=l$, left degree $l$ and radial frequency index $n$ has
$$
 Tg=i\omega g,\qquad h=-iD(\omega-la)g,\qquad
 \omega=n\Omega_r+l\Omega_\phi .
$$
Take a nonzero rotation matrix coefficient of this weight, times $\exp(in\theta)$ and a smooth invariant cutoff in $(E,J)$. These are smooth away from the circular and radial sets. Indeed both turning points are simple and vary smoothly, and the transverse section of zero radial momentum at pericentre gives smooth time from pericentre modulo the period by the implicit function theorem. The in-plane correction is periodic. A compact cutoff strictly inside a regular patch gives a smooth generator by zero extension. Conjugate harmonics are orthogonal for $l>0$ and have the same ratios, so taking real parts works. The ratio of the orbital term to the squared particle norm is the weighted average of
$$
 \frac{\omega}{\omega-la}
$$
with weight $D|\omega-la|^2 |g|^2$.

At the chosen point take $n$ the nearest integer to
$$
 \frac{l((1\pm l^{-1/2})a-\Omega_\phi)}{\Omega_r}.
$$
Then $\omega-la=\pm\sqrt l\,a+O(\Omega_r)$, where the error is at most $\Omega_r/2$. Thus the ratio divided by $\sqrt l$ tends to $+1$ or $-1$ respectively. For every sufficiently large $l$ choose a small open neighbourhood of that point in which the signed ratio keeps its sign and magnitude greater than $\sqrt l/2$, and support the cutoff there. The two signs survive the full constraint term once $\sqrt l/2>C_0$. In fact the signed energies normalised by squared kinetic norm are unbounded in both directions along such sequences. A uniform relative bound on derivatives of the generators has **not** been imposed.

The [finite-band proof](FIELD.md) first chooses a highest degree and only then selects the star. This calculation first fixes a star with nonzero angular derivative. These quantifiers are compatible. The equilibrium itself still has positive matter energy. A negative perturbation energy can coexist with bounded linear motion, as in the uncoupled oscillators of Kandrup & O'Neill §V. The next question is whether coupling the two signs to the field produces actual growth.

## Sharper for the actual two-pressure inversion

In fact the normalised generated energy is unbounded in both directions **within each sufficiently high degree**, for either spatial parity. Here we use the extra R404 property that $F_L$ is independent of $J$ at fixed occupied energy in the correction (the two terms are affine in $L$). Choose one strictly interior energy with $F_L\ne0$ as above. We may follow its regular orbits towards $j=0$ since the strict concavity of $aP(a)$ in [ORBITS](ORBITS.md) gives a whole interval of allowed $j$ starting at zero. Define
$$
 \alpha=\Theta/(2\pi),\qquad q_1=\frac{2JF_L}{D\Omega_r},\qquad \beta_*=\alpha-q_1 .
$$
Here $\alpha-1/2$ is comparable to $j$ and $|q_1|\le C|\epsilon| j$. Take the amplitude sufficiently small as in the angular estimate. Thus $\beta_*>1/2$ for positive $j$ and tends to $1/2$ at zero. On some compact regular $j$ interval it takes two distinct values, and $q_1$ has fixed sign and magnitude bounded away from zero. No monotonicity is needed.

Choose a rational $p/k$ strictly between these values with positive even $k$, and another with positive odd $k$. They exist by choosing large denominators of the prescribed parity. For each degree $l$ at least the larger denominator, both right weights occur. Use $n=-p$ and the chosen $k$ instead of $l$ in the preceding calculation. Inversion $(x,p_{\rm momentum})\mapsto(-x,-p_{\rm momentum})$ rotates the frame about its third axis by $\pi$ on the right, leaving the radial phase unchanged. Thus the weights give opposite spatial parities. The orbital quotient is now a weighted average of
$$
 \frac{\alpha-p/k}{\beta_*-p/k}=1+\frac{q_1}{\beta_*-p/k}.
$$
Continuous variation along the interval gives arbitrarily large ratios of either sign on open sets, by taking nonzero small denominators of either sign and then varying energy slightly. Use compact cutoffs **off** the zero set. The same bounded constraint correction cannot prevent either divergence. Arbitrary smooth action cutoffs within each such open patch even give infinite-dimensional definite subspaces for the respective signs. This sharpens the obstruction without making any assumption about transport on the exact resonant surface.
