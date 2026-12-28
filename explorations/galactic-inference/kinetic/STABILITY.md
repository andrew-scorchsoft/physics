# D170 · Collective stability of the two stars under radial linear evolution

This test concerns a self-gravitating distribution. A good orbit or a stress inequality would not suffice. The [sources and limits](PRIOR-STABILITY.md) matter here. In particular we use the mass-constraint argument of Lin and Wang, [§§6–7, Theorem 7.2](https://arxiv.org/abs/2612.26846), and their increment argument in Theorem 5.3. We derive what we need below. Their analytic cutoff theorem does not itself cover the smooth anisotropic stars.

**Statement.** Take a family of regular spherical static equilibria as specified below, with unit rest mass, $f=F(E,L)$ smooth, compact in physical phase space and $D=-F_E>0$ on the occupied interior, zero off it. Here $L$ is squared angular momentum. Under the weak-field limits below, sufficiently close members have a quadratic energy gap at least $1/32$ on the zero first-order ADM mass space. Their linear radial evolution is uniformly bounded for all times in the kinetic norm below, even without imposing zero mass or dynamical accessibility on the initial perturbation. This includes the small smooth optical alternatives. The neighbourhood is existential. The estimate is for each fixed star in its own norm.

## Linearised dynamics

Write $e^\mu$ for the lapse, $e^{-2\lambda}=1-2m/r$, $\epsilon=\sqrt{1+|v|^2}$, $E=e^\mu\epsilon$ and $w=x\cdot v/r$ with local orthonormal spatial momentum $v$. A spherical perturbation $h=\delta f$ has moments
$$
 (\rho_h,j_h,p_h)=\int (\epsilon,w,w^2/\epsilon)h\,dv,\qquad
 z(r)=4\pi\int_0^r s^2\rho_h(s)\,ds.
$$
The energy space $X$ consists of spherical functions supported on the occupied set, modulo null sets, with
$$
 \|h\|_X^2=\int e^\lambda |h|^2/D\,dx\,dv<\infty
$$
integrated there. It does not allow new populations in empty phase space. We give the proof for real perturbations. Real and imaginary parts give the complex version.

With $l=\delta\lambda$, $n=\delta\mu$ and $n(\infty)=0$, the equations are
$$
 l=e^{2\lambda}z/r,\qquad
 n'=4\pi r e^{2\lambda}p_h+(2\mu'+1/r)l,\qquad
 \dot l=-4\pi r e^{\mu+\lambda}j_h,
$$
$$
 (\partial_t+T)h=-D\left(e^\mu\frac{w^2}{\epsilon}\dot l+e^{2\mu-\lambda}w n'\right),\qquad
 T=e^{-\lambda}\{\cdot,E\}.
$$
The field relations differentiate the mass, lapse and radial flux equations. The bracket is canonical in $(x,v)$, or $(r,w)$ holding $L$ fixed on spherical functions. For the particle equation the perturbed streaming velocity has the static factor $e^{\mu-\lambda}$ varied on both transport terms, multiplying zero on the steady state. The remaining change in radial acceleration is $-w\dot l-e^{\mu-\lambda}\epsilon n'$. Multiply by $\partial_w F=-D e^\mu w/\epsilon$ and change sides. Spherical evolution preserves $L$, so there is no $F_L$ term. This agrees with [Günther, Rein and Straub, §4.2](https://arxiv.org/abs/2204.10620).

**Existence in this norm.** The complete static characteristics preserve $E,L$ and $e^\lambda dx\,dv$ by Hamiltonian divergence cancellation. They remain in the compact occupied closure, and the Cartesian vector field is regular at the centre. They give a strongly continuous isometric transport group on $X$ by density of smooth interior data. The two sources, with $\dot l$ replaced by flux, form a bounded operator on $X$. Indeed, by fibre Cauchy–Schwarz and bounded momenta and $D$, all three moments are bounded into $L^2(r^2dr)$, and $|z(r)|\le C r^{3/2}\|h\|_X$ on the matter ball. Even $z/r^2$ is then bounded into that weighted space, which suffices for $n'$. Multiplying by $D$ times bounded velocity factors maps the field sources back to $X$. The bounded perturbation theorem gives a strongly continuous group $U(t)$.

**Compatibility and energy.** Testing transport against $\epsilon$ and a radial test function gives
$$
 \int \epsilon T h\,dv=e^{\mu-\lambda}(j_h'+2j_h/r+2\mu' j_h).
$$
Equivalently integrate by parts in $x,v$ using $T\epsilon=-e^{\mu-\lambda}\mu'w$ and $Tr=e^{\mu-\lambda}w/\epsilon$. Also $e^\mu\int D w^2 dv=\rho+p_r$ by integrating $-\epsilon w\partial_w F$, with no boundary term. Thus
$$
 \dot\rho_h=-e^{\mu-\lambda}(j_h'+2j_h/r+2\mu'j_h)-(\rho+p_r)\dot l
 =-r^{-2}(r^2 e^{\mu-\lambda}j_h)',
$$
using $\lambda'+\mu'=4\pi r e^{2\lambda}(\rho+p_r)$. The identity holds weakly including the origin by using smooth Cartesian radial tests. Hence $\dot z=-4\pi r^2e^{\mu-\lambda}j_h$, validating the flux substitution, and $DM[h]=z(\infty)$ is conserved.

Skewness of transport gives
$$
 \tfrac12\partial_t\|h\|_X^2
 =-4\pi\int r^2\left(e^{\mu+\lambda}p_h\dot l+e^{2\mu}j_h n'\right)dr
 =\int e^{\mu-\lambda}(1+2r\mu')l\dot l\,dr.
$$
The $p_hj_h$ terms cancel by the field equations. Consequently the conserved form is
$$
 Q[h]=\|h\|_X^2-\int_0^\infty e^{\mu+3\lambda}(1+2r\mu')\frac{|z(r)|^2}{r^2}\,dr .
$$
Keep the exterior for general perturbations. These differentiations apply to generator-domain data using weak transport, testing with smooth weights on the compact occupied closure and taking the Hilbert inner product. The field map is bounded by the centre estimate and the integrable exterior weight. Continuity and density extend both conservation laws to every mild solution.

## The limiting mass estimate

Use $v=\sqrt\kappa\,u$ and keep $x$ fixed. The assumptions for the limit, as central depth, smoothing and optical amplitude go to zero in the construction's scaled variables, are

* all occupied $(x,u)$ lie in one bounded box, and $\mu,\lambda,r\mu'$ tend uniformly to zero, including the vacuum exterior
* $\kappa^{3/2}D(x,\sqrt\kappa u)$ stays bounded and converges almost everywhere to $\mathbf1_{|u|^2/2<Y(r)}$, extended by zero off the limit star
* the limiting Newtonian relative potential starts at $Y(0)=1$, $Y'(0)=0$ and solves $(r^2Y')'=-4\pi r^2\rho_N$ with $\rho_N=\int (Y-|u|^2/2)_+du=cY^{5/2}$ on the positive interval ending at its first zero $R_*$.

The amplitude here normalises the limiting slope to one. For a different fixed positive slope multiply both the limiting density and the indicator weight by that slope.

First restrict to the occupied limit ball and let $g$ be a spherical unweighted $L^2(dx\,du)$ perturbation there. Put $z'=4\pi r^2\int g\,du$ and $z(0)=z(R_*)=0$. The second endpoint is the mass constraint. The occupied velocity volume equals $\partial_Y\rho_N$, so by Cauchy–Schwarz
$$
 \|g\|^2\ge\int_0^{R_*}a|z'|^2dr,\qquad
 a=(4\pi r^2\partial_Y\rho_N)^{-1}.
$$
For $Z=4\pi r^3\rho_N$ and $n_*=5/2$ one has $aZ'=3Y/n_*+rY'$. The differential equation and decreasing density give
$$
 -(aZ')'-Z/r^2=(1-3/n_*)Y'\ge Z/(15r^2).
$$
Indeed $-Y'=m_N/r^2\ge Z/(3r^2)$. For smooth interior data away from the centre with zero mass, $z$ vanishes near both endpoints. Expansion and integration by parts give
$$
 \int a|z'|^2=\int aZ^2|(z/Z)'|^2+\int\frac{-(aZ')'}{Z}|z|^2
 \ge\frac{16}{15}\int |z|^2/r^2.
$$
This is the comparison in Lin and Wang's Theorem 7.2 with the last constant retained. Smooth spherical interior data away from the endpoints are dense by truncation, smoothing and rotation averaging. Correct their mass by subtracting a fixed such test of unit mass times the mass error. The bounded field map below passes the inequality to the limit. Hence $Q_0\ge\|g\|^2/16$ on the limiting mass kernel. Unused directions outside the ball contribute their squared norm only.

## Transfer and the group estimate

Identify each $X$ isometrically with a subspace of unweighted spherical $L^2(dx\,du)$ on the common box by
$$
 g=\sqrt{\kappa^{3/2}e^\lambda/D}\,h(x,\sqrt\kappa u),\qquad
 W=\epsilon\sqrt{\kappa^{3/2}D e^{-\lambda}} .
$$
Extend both by zero. Then $DM=\langle W,g\rangle$. The field operator is
$$
 (Kg)(r)=\frac{e^{(\mu+3\lambda)/2}\sqrt{1+2r\mu'}}{r}
 \int_{|x|<r} Wg\,dx\,du,\qquad Q=\|g\|^2-\|Kg\|_{L^2(dr)}^2 .
$$
In the limit $W$ is the occupied indicator. The gradients converge in norm by domination and the limit is nonzero, so the orthogonal projections $P$ onto $W^\perp$ converge in operator norm. The squared integral kernel is bounded by $C\mathbf1_{|x|<r}/r^2$ on the box times $0<r<\infty$. Integrating in $r$ gives $C/|x|$, locally integrable in three dimensions. Dominated convergence gives Hilbert–Schmidt convergence of $K$. The constrained operators $I-(KP)^*KP$ thus converge in norm. On the full box the limiting operator is bounded below by $1/16$ by the previous estimate applied to $Pg$ and orthogonality. For operator error at most $1/32$ this yields the stated $1/32$ gap on each physical mass kernel. This argument compares the energy forms, with no assertion that general spectral stability is open.

On that kernel $\|U(t)\|\le\sqrt{32}$. For arbitrary initial $h$, put $d=U(t)h-h$. Mass conservation gives $DM[d]=0$, and energy conservation gives
$$
 \|d\|_X^2/32\le Q[d]=-2Q[h,d]\le 2(1+\|K\|^2)\|h\|_X\|d\|_X .
$$
Thus $\|U(t)\|\le 1+64(1+\|K\|^2)$ uniformly in time, also uniform over a sufficiently small family by the operator convergence. This uses only the forward increment argument of Lin and Wang. It covers perturbations generated by admissible spherical rearrangements whenever they lie in $X$. No equality of the particle numbers or Casimirs of the two backgrounds is needed.

This is linear boundedness of the coupled distribution and its constrained field in the indicated norms. It gives neither decay nor pointwise control of every derivative. A uniform gap here need not control nonlinear changes of support, non-spherical disturbances, or radial perturbations outside the kinetic space. In particular it does not settle Q0002. It gives a lower bound on stability of these examples, not a threshold for instability or a maximal hidden mass.
