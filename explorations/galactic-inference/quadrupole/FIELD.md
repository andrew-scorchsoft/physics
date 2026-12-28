# The field and particle energy together

**Claim and scope.** For either member of [the R404 pair](../kinetic/PAIR.md) with the choices in [the orbit estimate](ORBITS.md), the constrained linear Einstein–Vlasov evolution in the gauge below defines a bounded group for all time on the specified energy space, in total rotation degree two (all azimuths and both parities). For every fixed finite $m\ge2$ a pair can be chosen to cover $2\le l\le m$ together. The smallness thresholds are existential. The energy controls the distribution in canonical coordinates and first derivatives of the gravitational field in an integrated norm. It need not control higher derivatives. We include the radiative degrees of freedom on all of space, with no reflecting boundary.

This uses the [Hamiltonian and perturbation precedents](PRIOR-GR.md), in particular Kandrup & O'Neill, and [the ADM reduction](SEARCH.md). We spell out the reduction because a kinetic estimate with a prescribed field would answer a different question.

## 1. State and constraints

Indices in Euclidean decompositions use the flat metric $\delta$. All operations are equivariant under simultaneous rotations of coordinates, momenta and tensor indices. Work on $\mathbb R^3$ in background isotropic coordinates, so $\gamma_0=\psi^4\delta$, canonical momentum density $\pi_0=0$, lapse $N$ and zero shift. Use $G=c=1$ and include $1/(16\pi)$ in the canonical momentum. With $g=\det\gamma$, $e_p=(1+\gamma^{ij}p_i p_j)^{1/2}$ and $\pi_{ij}$ lowered with $\gamma$, the ADM constraints are
$$
 C_0=\frac{16\pi}{\sqrt g}(\pi^{ij}\pi_{ij}-(\gamma_{ij}\pi^{ij})^2/2)
 -\frac{\sqrt g R(\gamma)}{16\pi}+\int f e_p\,dp,\qquad
 C_i=-2\partial_j(\gamma_{ik}\pi^{jk})+\pi^{jk}\partial_i\gamma_{jk}-\int f p_i\,dp .
$$
We use the shift convention $H_{\rm particle}=N e_p-\beta^ip_i$. Indeed solving the future mass shell gives $-p_t$ in this convention, and $dp=\sqrt g\,d^3v$ at fixed position. These constraints enter the Hamiltonian as
$H=M_{\rm ADM}+\int(N C_0+\beta^i C_i)\,dx$.
The field equations are $\dot\gamma=H_\pi$, $\dot\pi=-H_\gamma$ and $\dot f=\{H_f,f\}$. The surface term cancels the curvature variation at infinity. Use Cartesian ADM boundary flux linear in the metric, so it has zero second derivative in affine variables. In what follows $H''$ holds the lapse at $N$ and the shift at zero. The static field equations give $H_\gamma=H_\pi=0$, whereas $H_f=E$.

Use the flat-trace and transverse gauge
$$
 \delta\gamma=t+4\psi^3 u\,\delta,\qquad
 \delta\pi=P+\mathcal L W,\qquad
 (\mathcal L W)_{ij}=\partial_i W_j+\partial_j W_i-\tfrac23\delta_{ij}\partial_kW_k.
$$
$t,P$ are flat transverse traceless (TT). The independent variables are $w=(h,t,P)$ with $h=\delta f$ at fixed $x,p$. Put
$$
 \|w\|_X^2=\int_{\{F>0\}}\frac{|h|^2}{D}\,dx\,dp+
 \|\nabla t\|_2^2+\|P\|_2^2,\qquad D=-F_E .
$$
Extend $h$ by zero elsewhere. Take $\dot H^1$ in its $L^6$ realisation and $\dot H^{-1}$ its dual. The space is the direct sum in this norm in the indicated degrees. It places no rearrangement restriction on $h$. Normalisations here refer to the original unscaled radius of R404 before any final change of length unit.

Here are bounds used below, uniform as $d,\kappa,|\epsilon|\to0$ for a fixed construction. In isotropic radius $b$ we have $d\log b=dr/(rs)$, $b/r\to1$ at infinity and $\psi^2=r/b$. The pair equations give $1-s=O(\kappa\min(r^2,1/r))$, with the same estimate on $r\partial_r s$, $r\partial_r N$ and $r^2\partial_r^2 N$ by the mass and pressure equations, using bounded scaled density and stresses. Thus $N-1,\psi-1$ and their spatial derivatives of orders $i=0,1,2$ are bounded by $C\kappa(1+b)^{-1-i}$ (use regularity at the centre). On a fixed spatial ball $|p|\le C\sqrt\kappa$ on the support, $\int F\,dp=O(\kappa)$ and $\int D\,dp=O(1)$, zero outside. In particular any moment of $h$ with bounded multiplier is supported there and bounded in $L^2$ and $\dot H^{-1}$ by $C\|h\|_{1/D}$, by Cauchy–Schwarz and Sobolev.

Write $C'$ for the linear constraints. In auxiliary variables $y=(u,W)$ their derivative is diagonal,
$$
 C_y(u,W)=\left(\frac{\psi}{2\pi}(\Delta u-Vu),\quad
 -2\partial_j(\psi^4\mathcal L W^{ij})\right),\qquad
 V=-\Delta\psi/\psi+4\pi\psi^{-6}\int F |p|^2/e_p\,dp .
$$
Indeed $\sqrt g R=-8\psi\Delta\psi$ at a conformal metric and $\pi_0=0$. These are isomorphisms $\dot H^1\to\dot H^{-1}$ componentwise in the scalar and vector blocks. They differ by $O(\kappa)$ in operator norm from $\Delta/(2\pi)$ and $-2\operatorname{div}\mathcal L$ by the coefficient bounds, Hölder and Sobolev. The flat vector form is $\|\mathcal LW\|_2^2\ge2\|\nabla W\|_2^2$ by integration by parts.

The flat scalar curvature variation on $t$ is $\partial_i\partial_j t_{ij}-\Delta\operatorname{tr}t=0$, and the flat divergence of $P$ vanishes. Remaining terms are $O(\kappa)$ as maps to $\dot H^{-1}$ by the same estimates (coefficients multiplying two, one or zero derivatives of $t$ are small in $L^\infty,L^3,L^{3/2}$ respectively after writing the leading term in divergence form). The particle sources are $\rho_h=\int h\,dp$ plus $O(\kappa)\|h\|_{1/D}$, and $O(\sqrt\kappa)\|h\|_{1/D}$ for momentum. Thus the constrained inclusion $Iw=(w,-C_y^{-1} C_w w)$ satisfies
$$
 \|\nabla(u-u_0)\|_2\le C\kappa\|w\|_X,\quad
 \|\nabla W\|_2\le C\sqrt\kappa\|w\|_X,\qquad
 \Delta u_0=-2\pi\rho_h .
$$

## 2. The dangerous field term

Let $Q_c(w,w)=H''[Iw,Iw]$ (full second derivative). We claim
$$
 Q_c=32\pi\|P\|_2^2+\frac1{32\pi}\|\nabla t\|_2^2
 -\frac1\pi\|\nabla u_0\|_2^2+O(\kappa)\|w\|_X^2 .
$$
The momentum term follows by flat trace, orthogonality of TT to $\mathcal L W$, and the bound on $W$. Both first and second metric derivatives of $e_p$ cost $O(|p|^2)$ on the support. This bounds the mixed particle term by $C\kappa\|w\|_X^2$ and the pure metric matter term by $C\kappa^2\|w\|_X^2$ by local $L^2$ control.

For curvature, at the flat metric and unit lapse, the derivative of $-\int\sqrt g R$ against a covariant variation is the Einstein tensor paired with that variation, ignoring the cancelled divergence. Its linearisation on $t$ is $-\Delta t/2$ by transversality and trace. On $4u\delta$ it is $2(\delta\Delta u-\partial_i\partial_j u)$ by differentiating the Ricci tensor. Thus cross terms vanish and division by $16\pi$ gives the two gradient coefficients above. To bound the error, integrate the derivatives of Christoffel symbols by parts once. The bulk terms contract smooth functions of the metric with $N\partial\gamma\,\partial\gamma$ or $\partial N\,\partial\gamma$. In the Hessian the difference of principal coefficients is $O(\kappa)$ in sup norm. Terms with a single differentiated variation have a background derivative small in $L^3$, and those with none have products small in $L^{3/2}$. Hölder with $\dot H^1\subset L^6$ proves the estimate, including replacement of $\psi^3u$ by $u_0$. This argument defines the Hessian on the completion by continuity.

Write $U_h=-2u_0$ so $\Delta U_h=4\pi\rho_h$. To dominate the negative contribution we need a strict inequality for
$$
 \frac1{4\pi}\|\nabla U_h\|_2^2
 =\sup_{\phi\ne0}\frac{4\pi|\int\phi\rho_h\,dx|^2}{\int|\nabla\phi|^2\,dx}.
$$
It suffices to test the selected degrees, since all others pair to zero. Write $a_D(x)=\int D\,dp$. It tends in $L^{3/2}$ to $a_*=\partial_Y(c_*Y_+^{5/2})|_{Y_*}$ by $p=\sqrt\kappa\,\xi$, the convergence of $\kappa^{3/2}D$ in the pair proof, and dominated convergence on a fixed box (isotropic coordinates and orthonormal momenta differ by factors tending uniformly to one). Thus $|\int\phi\rho_h|^2\le\|h\|_{1/D}^2\int a_D|\phi|^2$, and replacing $a_D$ by $a_*$ costs $o(1)\|\nabla\phi\|_2^2$ in the last integral.

In the limiting radius $r$, $Z=-dY_*/dr$ is strictly positive away from zero, including the vacuum exterior. Differentiating Poisson gives
$-(r^2 Z')'+2Z=4\pi r^2 a_* Z$.
Consequently for each radial harmonic coefficient $v$ of a smooth test away from the endpoints,
$$
 \int (r^2|v'|^2+2|v|^2-4\pi r^2 a_*|v|^2)\,dr
 =\int r^2 Z^2|(v/Z)'|^2\,dr\ge0 .
$$
Expand and integrate by parts, then pass the inequality to $\dot H^1$ by density (a point has zero capacity here). At degree $l\ge2$ the gradient has angular coefficient at least six. With $C_*=\sup 4\pi r^2 a_*<\infty$ the spare four give
$$
 4\pi\int a_*|\phi|^2\le\frac{C_*}{C_*+4}\|\nabla\phi\|_2^2 .
$$
This is where exclusion of the translation sector matters. There is no boundary truncation.

Let $A$ be the positive multiplier of [§3 of the orbit estimate](ORBITS.md). Define the full form
$$
 Q(w,w)=\langle h,A^{-1}h\rangle_{1/D}+Q_c(w,w).
$$
Since $\|A-I\|=O(|\epsilon|)$, the preceding inequalities give $c\|w\|_X^2\le Q(w,w)\le C\|w\|_X^2$ for sufficiently small parameters. For instance one can take $c$ half the minimum of $4/(C_*+4)$ and $1/(32\pi)$ once the total errors are below that half. The limit is used only to bound a quadratic form. No finite-time approximation of an evolution has been extended to infinite time.

## 3. Exact reduced evolution

The lapse and shift variations $\lambda=(n,\beta_1)$ are the unique $\dot H^1$ solution of
$$
 C_y^*\lambda=-\big(H''[Iw,\cdot]\big)_y .
$$
Indeed in the full field equations gauge preservation requires the trace of $\delta\dot\pi$ to vanish and the trace-free part of $\delta\dot\gamma$ to be transverse. These are exactly stationarity in $u,W$, using the adjoint of $\mathcal L$ and the nonzero scalar factor $4\psi^3$. The estimates above apply also with independent auxiliary tests, giving $\|\nabla\lambda\|_2\le C\|w\|_X$. In particular a decaying gauge generator (normal and spatial descriptors in $\dot H^1$) preserving the gauge has $C_y^*\lambda=0$ and vanishes. We work in this gauge from the outset, without claiming every asymptotic chart can be transformed into it by such descriptors.

The functional
$$
 B=H''[Iw,\cdot]+(C')^*\lambda
$$
annihilates auxiliary variations and equals $Q_c(w,\cdot)$ on independent variables by $C'I=0$. In particular its particle derivative in the unweighted pairing is
$$
 b_1=n e_p-\beta_1^i p_i-\frac{N}{2e_p}\gamma^{ia}p_a\gamma^{jb}p_b\,\delta\gamma_{ij}.
$$
This includes the lapse and shift terms. The flat TT projection of the canonical equations uses only the derivatives in $t,P$, since pure trace and longitudinal terms pair to zero with TT fields. Thus
$$
 \dot h=-Th-ST b_1,\quad
 \dot t=(Q_c)_P,\quad \dot P=-(Q_c)_t ,
$$
where subscripts denote the unweighted components of the *bilinear* functional $Q_c(w,\cdot)$. The kinetic equation follows from $\{E,h\}+\{b_1,F\}$. In particular we have counted advection once.

For precision let $L_Q$ be the bounded, positive and boundedly invertible Riesz operator of $Q$ on $X$. Define
$$
 \mathcal J(h,t,P)=(-AT h,\ P,\ \Delta t)
$$
with transport domain in the first slot and the free wave domain $P\in\dot H^1$, $\Delta t\in L^2$ in the last two. It is skew-adjoint. The first block follows from commutation with the transport group and bounded invertibility of $A$, the other from Fourier transformation of $(|\nabla|t,P)$. The reduced equations are precisely $\dot w=\mathcal J L_Q w$, domain $L_Q^{-1}\mathcal D(\mathcal J)$. The kinetic Riesz gradient is $A^{-1}h+D b_1$, and the TT metric gradient uses $(-\Delta)^{-1}$ in the $\dot H^1$ pairing. Thus the form is conserved and the system defines a group. Indeed $L_Q^{1/2}\mathcal J L_Q^{1/2}$ is skew-adjoint by taking adjoints with bounded invertible outer factors, and conjugation transfers its unitary group. This proves
$$
 \|w(t_{\rm time})\|_X\le\sqrt{C/c}\,\|w(0)\|_X
$$
for all real times. The induced fields satisfy the constraint and multiplier bounds at each time. No spectral gap in orbital frequencies has been assumed.

## 4. Check the equations removed by the gauge

Here are details of the converse, including the derivative lost by the wave equations. For generator-domain solutions form the full linearised right hand side $V$ at $Iw$ with $\lambda$ as above, as spatial distributions. It satisfies $C' V=0$. This is the linearised ADM constraint propagation identity on a static solution. To recall its origin, with the Vlasov Lie bracket $\int f\{H_f,K_f\}$ added to the canonical field bracket, the smeared constraints $C[a,X]$ have bracket with $C[b,Y]$ equal to the constraint with descriptors
$$
 X\cdot\nabla b-Y\cdot\nabla a,\quad
 [X,Y]+\gamma^{-1}(a\,db-b\,da).
$$
The spatial constraint generates Lie derivative on the fields and the cotangent lift on the density. For two normal smearings the matter bracket is $-\int f p_i\gamma^{ij}(a\partial_j b-b\partial_j a)$ by differentiating $e_p$. Mixed metric terms cancel by symmetry in $a,b$. In the gravitational bracket only the lapse derivatives in $(\gamma^{ij}\Delta_\gamma a-\nabla^i\nabla^j a)\sqrt g/(16\pi)$ survive antisymmetrisation against $32\pi b(\pi_{ij}-\gamma_{ij}\operatorname{tr}_\gamma\pi/2)/\sqrt g$. Contraction leaves $-2b\pi^{ij}\nabla_i\nabla_j a$ minus its interchange, the spatial constraint by parts. Take one compact test and differentiate at the static constrained solution. The background velocity vanishes and $C'Iw=0$, giving the claimed identity, also weakly by local distributional continuity.

By §3 the difference $V-I\dot w$ has zero particle and TT components, satisfies the gauge and solves the homogeneous constraints. Its metric component is pure trace with scalar in $L^2+\dot H^1$, since $\delta\dot\gamma$ on the right uses only momentum and first shift derivatives (and shift times background derivatives). Its momentum component is longitudinal trace-free in $\dot H^{-1}+L^2$, since the curvature and lapse terms have two derivatives in divergence form with the lower-order bounds of §1. The particle equation here holds distributionally by the transport formula, since $b_1$ has one spatial derivative locally in $L^2$ with smooth momentum factors and all multipliers are bounded in the weighted representation for each star. In particular $D T b_1$ belongs to the kinetic space. The spatial decompositions use bounded flat Fourier projections. The vector potential of the momentum difference belongs to $L^2+\dot H^1$ by inversion of $\mathcal L$ on its range.

To see that no residual survives in this sum space, the same $C_y$ is invertible also from $L^2$ to $\dot H^{-2}$ on these degrees. For scalar and vector tests $\eta$ of total degree at least two, each Cartesian component has zero spherical mean (a constant on the sphere has total degree zero or one respectively). Angular Poincaré and three-dimensional Hardy give
$$
 \|\eta/b^2\|_2\le2^{-1/2}\|\nabla\eta/b\|_2\le\sqrt2\|\nabla^2\eta\|_2
$$
with $b=|x|$. Thus, by testing on $\dot H^2$ (completion of smooth compact tests in second derivative norm), all coefficient errors in the adjoint relative to the flat operators are $O(\kappa)$ into $L^2$ by §1. The flat operators are isomorphisms by Fourier transformation. Their inverses agree on intersecting target spaces, as is seen by frequency truncation away from zero and infinity. The two Neumann series therefore agree there too, by convergence in distributions. This gives injectivity on the sum by decomposing a kernel element into the two spaces and equating the opposite images. Hence $V=I\dot w$.

Approximate general initial data by generator-domain data. The inclusion and the multiplier maps are bounded, so all equations pass in spacetime distributions. Conversely a continuous energy solution in this gauge satisfies the reduced equations weakly. Testing against the domain of $\mathcal J$ suffices by density in its graph norm (smooth interior transport core and smooth frequency truncation with TT projection for waves). Equivalently, convolving in time gives classical reduced solutions on every smaller interval since $\mathcal J^*=-\mathcal J$. Uniqueness follows by taking the mollifier limit. This is the gauge-fixed finite-energy linear evolution. It makes no assertion about nonlinear constraints at second order, changes of support or pointwise regularity of the perturbed curvature.
