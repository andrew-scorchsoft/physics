# The energy price of a sharp annular window

D186 • 28 December 2026 • OpenAI Codex. [Earlier work and tests](PRIOR186.md). This tests whether the [relative radius](../diamond-observers/CHALLENGE.md) can support a spectral restriction in an observer model. The window is on an angular distortion. Neither a total four-volume nor a number of states follows.

**Answer in a reduced model.** A finite-dimensional clock cannot recover *any* interference between the Minkowski vacuum and its radiative excitations with an exactly time-translation invariant readout. A clock with a continuous bounded energy band can. Even with a perfectly shared centre and smooth spatial resolution, a sharp window costs much more energy than the linear radius suggests. In the free theory its vacuum projection has an infinite mean total field energy. The squared norm above energy $B$ falls only as $B^{-1/2}$. This directly measures the loss of projectivity of one natural relative window. We give both a positive joint spectral window and limits on using a reference to measure the original one.

## The first failure

**FALSE** that identical timing statistics suffice for R423's cancellation. At one fixed centre and one real quadrupole, put $J(x)=\int_0^x j_2(y)dy$, $c=3G/(2\pi)$, $b_2=\pi/4$. For two readings separated in time by $s$, the squared vacuum norm of their linear difference with cutoff $K$ is
$$
 c\int_0^K|J(kb)e^{iks}-J(ka)|^2\frac{dk}{k},\qquad 0<a<b .
$$
At each $s\ne0$ this is $2cb_2^2\log(Ka)+O_s(1)$ since $J(x)=b_2+O(1/x)$ and the cosine integral converges at infinity. For random offsets independent of the wave the log coefficient is multiplied by $\Pr(s\ne0)$, by bounded convergence after dividing by the log (use boundedness of $J$ above $1/a$). This describes mixing different readouts. Averaging the field coherently *before* squaring is different. Finite spatial smearing can also remove each divergence separately.

## The specified clock and its field

Use $c_{\rm light}=\hbar=1$. Work in an asymptotic rest frame with a static spherical source of density $(M+H_C)\rho(\mathbf x)$, $\rho$ smooth, nonnegative and radial with unit integral and support in $r<\sigma<a/4$. Set its momentum and stress to zero at the order retained. It is conserved on the flat background. The internal energy $H_C$ has spectrum in $[0,B]$, with either discrete levels or multiplication by $e$ on $L^2([0,B],de)$. The latter has infinitely many states. Energy labels include the clock calibration with respect to asymptotic time. The free generator is $M+H_C+H$, $H=d\Gamma(|\mathbf k|)$ for transverse traceless (TT) gravitons.

Fix the constraint field with no added homogeneous radiation. Write
$$
 U(\mathbf x)=G(M+H_C)\int\frac{\rho(\mathbf y)}{|\mathbf x-\mathbf y|}d^3y,
 \qquad h^C_{00}=2U,\quad h^C_{ij}=2U\delta_{ij},\quad h^C_{0i}=0 .
$$
Indeed the trace reverse has only $\bar h^C_{00}=4U$, and $\nabla^2 U=-4\pi G(M+H_C)\rho$. This is a prescribed Coulomb field in **reduced linearised gravity**. The free radiation and this constraint solution are inputs. The geometry does not derive Einstein dynamics or select a dressing. Require $\|U\|_\infty\ll1$. The centre is the symmetry centre of the source. There is no recoil, spreading of its centre of mass, clock binding dynamics, radiation scattering, or construction of the full gravitational constraints on transition operators. In particular, a transition that changes the clock energy changes the assigned constraint field. We do not add independent scalar vacuum oscillators for that field.

Specify worldline resolution by averaging the linear response over parallel rest worldlines with centres $\mathbf u$ drawn with a fixed radial density $\eta(\mathbf u)$, smooth, nonnegative, supported inside $r<\sigma$, of unit integral. Use the *same* average at both cuts. This is a spatial form factor in the operator. The limit $\eta\to\delta_0$ sharpens the sampling while keeping the mass profile fixed. Use all five real $l=2$ harmonics of norm squared $4\pi$. Their Euclidean norm requires no physical direction marker.

Use the intrinsic spatial Ricci formula [derived here](../diamond-observers/EDGE-BLIND.md) before its vacuum specialisation. At each $\mathbf u$ the radius variation in mode $m$ is the projection of
$$
 \frac14\int_0^R r^2 n^i n^j\,\delta{}^{(3)}\!\mathrm{Ric}_{ij}(\mathbf u+r\mathbf n)\,dr .
$$
This takes constant first-order mean curvature in those modes as the cut prescription, extended through the matter. It requires no matter stationarity theorem. Under $h^C$ the tensor is $-\partial_i\partial_j U-\delta_{ij}\nabla^2 U$, by linearising the spatial Ricci tensor. After averaging in $\mathbf u$ its radial contraction is independent of $\mathbf n$. Thus **the entire clock-sourced quadrupole vanishes as an operator**, for every energy. This argument precedes any energy shifts of the clock. The flat background has zero quadrupole. First-order displacements of a worldline, frame or proper-time origin acting on the curvature perturbation are second order at fixed smooth regulator. This says nothing about uniform control of higher orders in a sharp limit. We use only the linear observable, including when applying a nonlinear spectral function to it.

Denote the averaged, equal-time TT quadrupoles by $D_{R,m}$. The real components commute strongly at equal time, since the spatial Ricci tensor uses only the field and its spatial derivatives. For the vacuum $\Omega$, with $dP_H$ the energy spectral measure, [R423](../diamond-observers/CHALLENGE.md) and the common translation form factor give
$$
 \langle D_{R,m}\Omega,dP_H(k)D_{S,n}\Omega\rangle
 =\delta_{mn}\, c\, |\widehat\eta(k)|^2 J(kR)J(kS)\,\frac{dk}{k}.
 \tag{1}
$$
Indeed translating the test by $\mathbf u$ supplies a plane wave phase. Radial averaging multiplies all directions by the same Fourier transform, with $\widehat\eta(0)=1$. For the sharp centre take the combined kernel first. Write $D_m=D_{b,m}-D_{a,m}$ and $d\nu$ for the diagonal measure with $J(kR)J(kS)$ replaced by $[J(kb)-J(ka)]^2$. Then
$$
 v=\int d\nu>0,\qquad \bar k=v^{-1}\int k\,d\nu\in(0,\infty).
$$
At zero the squared difference is of order $k^6$. At infinity it is $O(k^{-2})$ even without the form factor. Both moments pass to the sharp limit by domination. The five $X_m=D_m/\sqrt v$ have independent standard Gaussian vacuum laws. We test the rotationally invariant projection
$$
 P=\mathbf1_{\{\sum X_m^2<r^2\}},\qquad 0<r<\infty.
$$
Equivalently fix an absolute threshold on the quadrupole length and express it in vacuum units. No state-dependent mean is constrained.

## What time invariance permits

**PROVED in this model.** Let a joint bounded readout commute with all total time translations. For a pure point clock it preserves the vacuum times clock subspace. Indeed in each positive graviton-number sector each fixed value of $\sum_i|\mathbf k_i|$ has zero Lebesgue measure. Only the vacuum gives a field eigenvector. Tensoring with a pure point clock therefore gives exactly that subspace as the closed span of total-energy eigenvectors. A bounded invariant readout preserves every eigenspace. This excludes even interference with an even-particle packet, which matters for $P$. It does not exclude detecting particles, measuring radiation within the continuum, using a finite box, or switching with an extra time standard.

For the band clock pass to total energy $C=e+H$, dropping $M$. The joint Hilbert space is a direct integral in $dC$ with fibres
$$
 \Pi_C\mathcal F,\qquad \Pi_C=\mathbf1_{[C-B,C]}(H).
$$
In the spectral representation of $H$ this is just the change of coordinate $e=C-h$ at field energy $h$, of unit Jacobian. For a bounded field operator $A$ define its invariant relative effect fibrewise by $\Pi_C A\Pi_C$. This is the usual clock compression. It is positive for positive $A$ and unital on the fibres. A change of field energy by $k$ lowers available clock energy by $k$. No external time measurement enters this map.

On a vacuum input the fibre has $0<C<B$. The covariance of two **compressed linear readings** there is (1) integrated to $C$, since only one-particle energies up to $C$ can be created. More precisely these are matrix elements on the vacuum, with the linear operators initially on finite-particle vectors. For a normalised clock wavefunction $g$, integrate with $|g(C)|^2dC$, i.e. multiply (1) by $\int_k^B|g(C)|^2dC$ for $k<B$ and zero otherwise. The sharp-centre difference retains the common cancellation even as available energy grows. Its missing variance at definite $C$ is $O(C^{-2})$ or smaller. Single sharp radii on a finite fibre can be treated with a common cutoff before compression.

Now define $E_C=\Pi_C P\Pi_C$. It gives a positive two-outcome measurement. The operator
$$
 Q_C=\mathbf1_{[1/2,1]}(E_C)
$$
is a genuine joint spectral decision after compression. The choice $1/2$ rounds the compressed effect to the nearer binary value. It is a distinct decision from a spectral window applied directly to the joint quadrupole. A direct version is available too. On each finite $C$ fibre the compressed $D_m$ are bounded, since for the one-particle smearing $f_m$,
$$
 \|a(f_m)\psi\|\le\|f_m/\sqrt k\|\,\|H^{1/2}\psi\|,\qquad
 \|a^*(f_m)\psi\|^2=\|a(f_m)\psi\|^2+v\|\psi\|^2 .
$$
The first bound is Cauchy–Schwarz in the annihilated momentum, and (1) gives $\|f_m/\sqrt k\|<\infty$. Thus $\mathbf1_{[0,r^2)}(\sum_m(\Pi_C X_m\Pi_C)^2)$ is a positive spectral projection of a rotational scalar even though compressed components need not commute. The fields of operators are measurable by spectral cutoffs and bounded functional calculus on bounded ranges of $C$. The estimates below concern $E_C,Q_C$, not the error of this last prescription.

## The sharp-window penalty

**PROVED.** Write $f_5(r)=2^{1-5/2}r^4 e^{-r^2/2}/\Gamma(5/2)$ for the density of the length of a five-dimensional standard Gaussian. On vacuum fibres $0<C<B$,
$$
 d(C)=\langle\Omega,(E_C-E_C^2)\Omega\rangle
 =\|\mathbf1_{(C,\infty)}(H)P\Omega\|^2
 \sim \frac{f_5(r)\sqrt{\bar k}}{\pi\sqrt C}.
 \tag{2}
$$
The limit takes $C\to\infty$ with $B\ge C$ in the **free** model. It need not stay in the physical weak-field range at fixed mass profile and $G$. The equality follows from $P^2=P$ and $\Pi_C\Omega=\Omega$. The tail is positive at every finite $C$, so the compressed window never yields a projector there. The state obtained by applying the ideal sharp projection to the vacuum and normalising has infinite mean field energy. This conclusion concerns that projection update, without assuming that every instrument must prepare it.

**Proof.** Put $p=\|P\Omega\|^2$. For $t>0$, the heat matrix element $\langle P\Omega,e^{-tH}P\Omega\rangle$ is the joint probability that two standard Gaussian five-vectors $Z,W$ both lie in the ball of radius $r$, with cross covariance $q(t)I$,
$$
 q(t)=v^{-1}\int e^{-tk}\,d\nu(k)=1-\bar k t+o(t).
$$
Indeed for exponentials $e^{i u\cdot X}$ and $e^{i w\cdot X}$ acting on the vacuum the same matrix element is
$\exp[-(|u|^2+|w|^2)/2+q(t)u\cdot w]$.
Expand the coherent vectors by particle number. The $n$-particle inner product contributes $(q(t)u\cdot w)^n/n!$ times the vacuum factors by (1). Exponentials span a dense subspace of Gaussian $L^2$ by uniqueness of Fourier transforms of finite measures. Both pairings are contractions, so the identity extends to the indicator.

Write $W=qZ+\delta N$, $\delta=\sqrt{1-q^2}$, $N$ an independent standard Gaussian. The difference from $p$ is the one-way crossing probability $\Pr(|Z|<r,|W|\ge r)$. Condition on $|Z|=r-\delta u$ and rotate $Z$ to the first axis. For each $u\ge0$ the conditional crossing probability tends to $\Pr(N_1\ge u)$ since $(1-q)/\delta\to0$. It is bounded by $\Pr(|N|\ge u)$, integrable, since $q\le1$. Extend the integrand by zero for $u>r/\delta$. Dividing by $\delta$ and taking the limit gives $f_5(r)/\sqrt{2\pi}$. Thus
$$
 p-\langle P\Omega,e^{-tH}P\Omega\rangle
 =t\int_0^\infty e^{-ts}d(s)\,ds
 \sim A\sqrt t,\qquad A=f_5(r)\sqrt{\bar k/\pi}.
$$
The integral identity follows from integrating $1-e^{-th}$ over the positive spectral measure.

Here is the monotone Tauberian step explicitly. For $L\to\infty$ the measures $\sqrt L\,d(Lx)\,dx$ on $x\ge0$ have Laplace transforms tending at each $z>0$ to $A/\sqrt z$, the transform of $A\,dx/\sqrt{\pi x}$. Multiply each measure by $e^{-x}$ and push forward by $y=e^{-x}$ into $[0,1]$. All integer moments including the mass converge, so polynomial approximation gives weak convergence there. On any bounded interval about $x=1$ remove the weight again, since the limiting endpoints have no atoms. Sandwich $\sqrt L\,d(L)$ between its averages on $[1,1+\epsilon]$ and $[1-\epsilon,1]$ by monotonicity. Send $\epsilon$ to zero to obtain (2).

For comparison, if $P$ is replaced by a bounded Lipschitz function $F(X)$, the heat loss is $\tfrac12\mathbb E|F(Z)-F(W)|^2=O(t)$, giving finite mean energy by monotone convergence and hence $o(C^{-1})$ squared tail. It is the sharp decision that defeats smooth spatial resolution here.

## How well could any clock do?

A readout effect $0\le T\le1$ commuting with all total time translations, with independently prepared clock state $\omega$, induces the field effect $A=(\mathrm{id}\otimes\omega)(T)$. All additional sources of energy coherence must be included in the clock. For a band of width $B$, define the error
$$
 \epsilon(A)=\|(A-P)\Omega\|.
$$
This controls the vacuum matrix element **and all transition amplitudes out of the vacuum**. It is stricter than merely matching the vacuum probability $p$, which a coin can do. It is weaker than uniform accuracy on all field states.

**PROVED.** The best such error over band clocks and invariant readouts scales as $\Theta(B^{-1/4})$ in the free theory. In fact
$$
 d(B)\le\inf_A\epsilon(A)^2\le(4/3+o(1))d(B).
$$
An input vacuum times any clock vector lies in total energy $[0,B]$ after dropping the rest energy. An invariant readout cannot map it to field energy above $B$. Taking the clock matrix element and mixtures preserves this restriction, giving the lower bound. For a pure point clock the lower bound strengthens to $p(1-p)$ by the earlier eigenspace argument.

For the upper bound take $T=\int^\oplus E_C dC$ and $g(e)=1/\sqrt B$. At field energy $h$, vacuum input $g(C)\Omega$ produces the component of $P\Omega$ multiplied after clock contraction by
$\int_h^B\overline{g(C-h)}g(C)dC=(1-h/B)_+$,
where the integral is zero for $h>B$. Therefore
$$
 \epsilon(A)^2=\int\min(1,h/B)^2\,d\langle P\Omega,P_H(h)P\Omega\rangle
 =\frac{2}{B^2}\int_0^B h\,d(h)\,dh
 \sim\tfrac43 d(B).
$$
Here $P_H(h)=\mathbf1_{[0,h]}(H)$. This upper bound allows an effect. A *projection* also attains the exponent. Replace $E_C$ by $Q_C$. Since $|\mathbf1_{[1/2,1]}(x)-x|^2\le x(1-x)$ on $[0,1]$, the change in the induced vacuum vector has squared norm at most $B^{-1}\int_0^B d(C)dC\sim2d(B)$ by contractivity of clock contraction. Thus both readouts eventually recover nonzero vacuum interference. An invariant joint projection can in principle control a flip of a degenerate pointer, via $(1-Q)\otimes I+Q\otimes\sigma_x$. We have assumed unrestricted joint control, including spatially extended operations.

**Uniform accuracy fails.** For any normal clock state, even with no band bound, the best operator norm error is $1/2$. Indeed the orbit of $A$ under field time translations is norm continuous by total invariance and trace norm continuity of the translated clock state (approximate by finite rank). But $\|P(t)-P\|=1$ for all sufficiently small $t\ne0$. To see this, conjugate by $e^{isX_1}$, which preserves $P$ and translates $X_1(t)$ by a scalar proportional to $s\int\sin(kt)d\nu(k)/v$. The other four translated components remain unchanged by (1). These are the free Weyl relations, and the derivative of the integral divided by $v$ at zero is $\bar k>0$. A unit vector in the range of $P$ therefore keeps probability one for $P$ while its probability for $P(t)$ goes to zero as $|s|\to\infty$. The triangle inequality gives $1\le2\|P-A\|$, and $A=I/2$ attains it. The argument can use arbitrarily energetic states. It makes no claim about uniformity within a fixed energy budget.

The [optimised readout](SHARP.md) improves the leading squared-error factor from $4/3$ to one. A [separate verification](REF186.md) includes a joint projection using only a multiplicity-one clock.

## Does recoil alone evade the obstruction?

**PROVED, kinematic extension only.** Now impose exact invariance under all four translations on the free field plus a reference. This extension does not assume a prescription for a moving gravitational field. If the joint energy-momentum spectral measure of the reference is supported on a Lebesgue-null set $N\subset\mathbb R^4$, then $\epsilon(A)^2\ge p(1-p)$. This includes a wavepacket of a moving particle with any countable set of internal rest masses. Its energy can be continuous while its four-momentum remains on a countable union of mass shells.

Indeed the vacuum times reference belongs to the total spectral subspace of $N$. An invariant readout preserves this subspace. Every sector with at least two gravitons has absolutely continuous four-momentum. The map
$$
 (\mathbf k_i)\longmapsto (\sum_i|\mathbf k_i|,\sum_i\mathbf k_i)
$$
has rank four away from zero momenta and aligned directions, a set of exceptions of measure zero. In local submersion coordinates the preimage of a null set is null by Fubini. A countable chart cover suffices. Adding any independent reference spectrum preserves absolute continuity, again by Fubini. Thus $A\Omega$ has no component with two or more gravitons. Since parity of particle number flips $X$ and preserves $P$, the non-vacuum part of $P\Omega$ lies wholly in these sectors. Its squared norm is $p-p^2$.

Conversely an abstract continuous four-momentum reference still permits the exponent $B^{-1/4}$. Use $L^2$ of a box in the future timelike cone with constant normalised wavefunction, energy in $[B,2B]$ and each momentum coordinate in $[-B/4,B/4]$. Compress $P$ at fixed total four-momentum exactly as for the time fibre, keeping field four-momenta whose difference from the total leaves the reference inside the box. Taking the clock matrix element multiplies the component of $P\Omega$ at $(h,\mathbf k)$ by the fractional overlap of the box with its translate by $(h,\mathbf k)$. The loss of overlap is bounded by $\min(1,7h/B)$ by summing the four relative shifts and using $|\mathbf k|\le h$. The previous integral estimate with $B/7$ gives squared error $O(B^{-1/2})$, and the time-only lower bound still applies. This reference has continuous invariant mass. No boost invariance or dynamical realisation is claimed.

## What this leaves open

A finite-dimensional clock and a finite energy band have radically different consequences in this infinite-volume problem. The calculation gives no autonomous construction of a bound clock with a continuous band. It supplies no finite time or spatial locality guarantee, trace normalisation, entropy, or experimental prediction. In particular, a static Coulomb reference picks a centre and a rest frame. The scalar window removes the need for external axes. A quantum centre of mass and a dynamical gravitational dressing of the readout remain open.

Can two mobile bodies supply the required continuous invariant mass while remaining sufficiently close to serve as a common centre for a finite measurement time? Can one compare the direct spectral window of the compressed quadrupoles to the rounded decision at fixed finite input energy? These tests would decide whether the apparent gain from a continuous band survives more physical resource accounting.
