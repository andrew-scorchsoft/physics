# Can a far detector see the bond?

D274 · 30 December 2026 · OpenAI Codex · [Starting question](START.md) · [Prior work](FIELDS-PRIOR.md) · [Frozen tests](FREEZE.md)

A model builder can try to rescue a wrong microscopic charge by averaging over many constituents. **FALSE as a general explanation.** Copying one kind of bond preserves its error per unit energy. It is the scatter around the mean that can shrink. But a spectacular *fractional error in the binding* can still give a small signal per unit energy. The distinction matters most near dissociation.

## What a repeated cell tests

Work in units with $\hbar=c=1$. Fix the reference response $\lambda=1$ as in P64. Keep the same source, normalisation and preparation protocol for both samples. For a stationary branch including its supports, subtract the same vacuum, take $Q_N=-\partial_u E_N|_0$ at fixed controls and define

$$
 D_N=Q_N-\lambda E_N,\qquad f_N=D_N/E_N.
$$

Compare neutral cells. Match all extraneous conserved charges or neutralise them with explicit spectators, including their energy, stress and response. A pair and its separated threshold have identical constituent labels. Global electrical neutrality alone says nothing about the new scalar. Count any store that catches the released binding energy. If a support can relax, differentiate the stationary total energy, including the support. Holding its displacement fixed by a clamp defines another experiment.

**PROVED under additivity to bulk order.** Suppose N copies of any allowed neutral cell of energy $e>0$ and charge $q$ can be prepared with $E_N=Ne+o(N)$ and $Q_N=Nq+o(N)$. Then $f_N\to(q-\lambda e)/e$, by division. Hence convergence to zero for *every* such preparation forces $q=\lambda e$ separately on every copyable cell. If only differences between equal-energy preparations are measured, they fix differences of $q/e$. A common offset in this ratio needs a reference. For arbitrary mixtures with limiting number fractions $p_j$, additive to the same accuracy,

$$
 f_\infty=\frac{\sum_j p_j d_j}{\sum_j p_j e_j},\qquad d_j=q_j-\lambda e_j .
$$

An open set of freely variable fractions with zero numerator forces every $d_j=0$ by linearity. For convergence uniform over all admitted mixtures one needs uniform control of the remainder per cell and a common positive lower bound on energy per cell, or directly a remainder uniformly small compared with energy. Pointwise small errors for each material need not be uniform over a family with diverging correlation lengths. Constrained mixtures can cancel. For example a defect proportional to a conserved charge vanishes on neutral combinations, leaving the individual constituents untested.

Three qualifications prevent overusing this argument.

* **Spacing.** Exact independent copies suffice. Alternatively, take identical cells a distance $b$ apart on a cubic array. If all changes to energy and charge per cell are bounded by sums of $C\exp(-r/\xi)$ over the other cells, the bound is $C\sum_{m\in\mathbb Z^3\setminus0}\exp(-b|m|/\xi)=O(e^{-b/\xi})$ uniformly in N as $b/\xi\to\infty$. One can use successive limits in N and b or a dilute sequence. A fixed large spacing leaves a fixed small correction. Control the **derivative** too. Small energy corrections need not have small slopes.
* **Intercell bonds.** If the energy of assembly is $W_N(u)=E_N(u)-\sum_i e_i(u)$, its exact extra defect is $-W'_N(0)-\lambda W_N(0)$. At fixed density even nearest neighbours contribute order N. Count each bond once, including changes of the states inside the cells. A different bulk phase, an extensive scaffold or an actuator with its own response can cancel or enhance the effect. A finite-thickness boundary alone contributes at most order $N^{2/3}$ for regular shapes and bounded densities.
* **Self-gravity.** P65 takes the coefficient of weak exchange first, at finite N. A massless attractive field gives assembly energy of order $-G_* Q_N^2/R$ for a regular ball of like charges of radius R. At fixed density its size relative to the matter energy grows as $G_* R^2$ times a density factor. Its derivative also depends on charge susceptibilities and on how the body adjusts. The large-N statements for that coefficient are not a fixed-coupling thermodynamic limit. A physical extrapolation requires weak self-binding, small internal shifts compared with the relevant gaps and stability of the supports. Alternatively dilute sufficiently or scale the coupling to zero. At strong self-binding one must solve again for the dressed mass and exterior response.

## Mean, fluctuations and boundaries

Write $D_N=\sum_i d_i+D_{\rm edge}$ after including local bonds in the bulk terms. For a stationary ensemble of samples let $\mu=\mathbb E d_i$ and $C(h)=\mathrm{Cov}(d_i,d_{i+h})$. The bulk mean is $N\mu$ and its variance is exactly $\sum_h n_N(h) C(h)$, counting ordered pairs at displacement h. For cubes $n_N(h)/N\to1$ at each fixed h and never exceeds one. Thus summable absolute covariance gives variance $N[\sum_h C(h)+o(1)]$ by dominated convergence. Assume a deterministic edge or $\mathrm{sd}(D_{\rm edge})=o(\sqrt N)$ here. A single random sign shared across the surface would give order $N^{2/3}$ scatter instead. For fixed energy per cell e the resulting rms scatter of $f_N$ is asymptotic to $\sqrt{\sum C}/(e\sqrt N)$ if the sum is positive. Anticorrelations can make the sum vanish. A fixed inventory can impose zero scatter in the monopole exactly. If the energy fluctuates too, use $d_i-f_\infty e_i$ in the numerator of $f_N-f_\infty$ and control the denominator separately.

At fixed density in three dimensions, a nonzero mean gives an order-one fraction, a systematic surface term gives at most $O(N^{-1/3})$ and independent centred noise gives $O(N^{-1/2})$ rms. Correlated domains of size $\xi$ can replace N by order $(R/\xi)^3$ independent regions. At criticality, summing shells of order $h^2$ sites for a positive tail $C(h)\sim c|h|^{-p}$ gives rms fraction of order $N^{-p/6}$ for $0<p<3$ and $\sqrt{\log N/N}$ for $p=3$. A common random offset survives intact. These are sample statistics. An instantaneous quantum variance need not appear as noise in a static measurement.

## Approach dissociation before copying

For the [P64 model](FREEZE.md) take the infinite internal lattice first. Set $g=1.4$, $I_0=\langle1/T\rangle$, $w=1-U I_0>0$ and tune $\nu$ upwards to $\nu_c=g^2 I_0/w$. Near $k=0$, $T\sim |k|^2$. Rescaling $k=\sqrt B\,y$ in $I_2$ gives $\sqrt B I_2\to\int \frac{d^3 y}{(2\pi)^3(1+|y|^2)^2}=1/(8\pi)$, with domination from $T\ge 4|k|^2/\pi^2$ in the zone. Inserting this in the frozen expressions yields

$$
 d=-\Delta_B=A\sqrt B+o(\sqrt B),\qquad
 A=\frac{8\pi w^2}{g^2}
 \left[0.30-\nu_c+U(g I_0/w)^2\right].
$$

For $U=0$, [angular quadrature](angular.py) gives $I_0=0.252731009858663$ and hence $A\simeq-2.505$ in the stated units. This sign need not match the deep holdouts. For $A\ne0$, $|\Delta_B|/B$ diverges while $|d|/(25-B)$ tends to **zero**. A cancellation of A requires examining the next term. For N identical independent dimers $D_N\sim NA\sqrt B$. Taking $B\propto N^{-2}$ keeps the total error finite while its fraction vanishes. This limit requires increasingly large cells. The size of a free shallow dimer grows as $B^{-1/2}$ in lattice units, so an array of dilute copies requires $b\sqrt B\gg1$. Taking this limit at fixed density invalidates the isolated-dimer calculation. At fixed finite internal box the zero mode also changes the threshold law.

## From the interior to an exterior detector

**KNOWN linear control.** Assume the physical channel measured by u has a reciprocal unscreened static pole $4\pi G_*/k^2$ and the same charge density $\rho_Q$ excites it and responds to it. This is extra physics. In a continuum realisation, minimising $\int [|\nabla u|^2/(8\pi G_*)-\rho_Q u]\,d^3x$ at zero boundary value gives

$$
 -\nabla^2u=4\pi G_*\rho_Q,\quad
 u(x)=G_*\int \frac{\rho_Q(y)}{|x-y|}d^3y,\quad
 V_{\rm probe}=-Q_P u(x).
$$

Here $\rho_Q$ is the first derivative density with the sign convention above. Eliminating the field gives $-\frac12\int \rho_Q u$, whose two cross terms give the displayed interaction once. In Fourier space the numerator contains the full form factors $F_S(k)F_P(-k)$ with $F(k)=\int e^{-ik\cdot x}\rho_Q(x)d^3x$, $F(0)=Q$. For independent centred cells the sample form factor is $\sum_i e^{-ik\cdot x_i}F_i(k)$. Any assembly contribution must be added. The uniform derivative fixes only the zero mode.

For a spherical density, angular integration gives
$$
 u(r)/G_* = Q(<r)/r+4\pi\int_r^\infty s\rho_Q(s)\,ds,\qquad
 -r^2u'(r)/G_*=Q(<r).
$$
An exterior sphere enclosing any compact sample measures the total charge by flux, regardless of shape. For a uniform ball the interior field magnitude grows as $G_*Qr/R^3$ and joins $G_*Q/r^2$ outside. For a nonspherical compact source, $r>R$, the exterior potential divided by $G_*$ is $Q/r+\hat r\cdot p/r^2+\cdots$, with $p=\int x\rho_Q\,d^3x$. The remainder after the dipole is bounded by $\|\rho_Q\|_1(R/r)^2/[r(1-R/r)]$ by the Legendre series. Apply this also to a signed difference of densities. If opposite defects cancel the monopole, a dipole can survive. Reflection symmetry kills that too. A regular derivative coupling with $F(0)=0$ cannot generate a monopole from this pole.

**Why weak forces can dominate at large distances.** A short-range interaction disappears across many ranges. For a neutral group the electromagnetic monopole cancels. For N identical magnetic dipoles of magnitude m the squared resultant has mean $N m^2$ for independent isotropic orientations (cross terms average to zero) and is $N^2m^2$ for exact alignment. Far outside, magnetic field strengths scale as $m\sqrt N/r^3$ or $mN/r^3$ up to the electromagnetic constant. The force on a fixed test dipole has one further inverse power of r. By comparison the gradient of an unscreened like-signed monopole scales as $N/r^2$ for fixed unit charge. These are different probes. The powers explain how a weak force can dominate without any microscopic strengthening. Residual electric charge, magnetisation or screening can change the comparison.

A growing dimer illustrates the order of limits. For an ideal shallow s wave with separation probability $2\kappa e^{-2\kappa s}ds$, a constituent a fraction $\alpha>0$ of the separation from the centre contributes the normalised factor
$$
 \int_0^\infty 2\kappa e^{-2\kappa s}
 \frac{\sin(\alpha k s)}{\alpha k s}ds
 =\frac{2\kappa}{\alpha k}\arctan\frac{\alpha k}{2\kappa}.
$$
Differentiate the sine integral divided by s with respect to $\alpha k$ to check it. This factor tends to one for $k\to0$ first and zero for $\kappa\to0$ first. Its enclosed fraction at radius r is $1-e^{-2\kappa r/\alpha}$. Resolving the whole source requires $r\kappa\gg1$ or $k\ll\kappa$. This is a tail illustration for constituent density. The short-range conversion and interaction terms can have quite different profiles. The rest block alone leaves that extension free. [The full model](PAIR.md) uses averages of endpoint displacements for kinetic links.

### Three distinct experiments

1. **Fixed source, detector receding.** The potential error per unit probe charge falls as $G_*|D_N|/r$ and the gradient error as $G_*|D_N|/r^2$ in magnitude, compared with the energy-only law. Their monopole fractions tend to $f_N$ for $\lambda=1$. Neither distance nor short-distance averaging repairs this fraction.
2. **Growing source, fixed $r/R>1$.** For similar shapes at fixed density, coherent excess potential scales as $G_*R^2$ and excess gradient as $G_*R$ before backreaction. At fixed ratio the shape factors need not tend to one. Each multipole can retain a fixed relative contribution. Homogeneous proportional charge and energy profiles give the same fraction exactly. For uncorrelated centred cell errors, summing the squared kernels at exterior points gives rms potential proportional to $\sqrt N/R$ and gradient to $\sqrt N/R^2$, each suppressed by $N^{-1/2}$ relative to the coherent scale. Holding the detector at fixed height above the surface is a different limit.
3. **Equal energy, changed composition.** At the same distance with the same probe, the leading potential difference is $-G_*Q_P(D_N^{(1)}-D_N^{(2)})/r$. Match the geometry or extract the monopole by flux or extrapolation. A rearrangement alone can change the higher moments.

### P65 check

**NUMERICAL, synthetic.** Running [holdout.py](holdout.py) for the [frozen pattern](FREEZE.md) gives $d_1=0.475513219$, $d_2=2.208968991$, $d_3=0$ to displayed precision at $L=24$. Each cell has an aligned store bringing its energy to 30. The mixture gives $f=(d_1/4+d_2/2)/30=0.0407787600158$ versus zero for the all-aligned sample. The difference in attractive potential magnitudes for a unit probe, divided by $G_*30n^3/r$, is

| Cube side n | $r=20n$ | $r=80n$ |
|---|---:|---:|
| 12 | 0.0407787563004 | 0.0407787600016 |
| 24 | 0.0407787563003 | 0.0407787600016 |

**Analytic check after seeing the output.** At fixed z, reflecting x changes the pattern index by an odd residue, reflecting y by two. The four equidistant sites cover every residue modulo four once. On the z axis the excess is exactly f times the potential of a uniform cube with the same point centres. Cubic symmetry kills its quadrupole. The fourth Legendre term is $7(\langle z^4\rangle-3\langle z^2\rangle^2)/(4r^4)$ with $\langle z^2\rangle=(n^2-1)/12$ and $\langle z^4\rangle=(n^2-1)(3n^2-7)/240$. Thus the fractional geometric error is $-7(n^4-1)/(480r^4)$ plus a remainder bounded by $x^6/(1-x^2)$, $x=\sqrt3 n/(2r)$, since odd terms vanish. This accounts for the agreement. These are finite internal systems placed at macroscopic point centres, with an assumed kernel. Neither a stochastic law nor propagation was tested.

## What would actually fall differently?

Keep inertia explicit. For a freely moving isotropic band, $E(P)=E(0)+P^2/(2M)+\cdots$ defines M. The two P64 single-particle curvatures give $M=1/(2t a^2)=10,15$ at $a=1/\sqrt{12}$. The zero-momentum pair problem alone leaves its curvature undetermined. For instance, a molecular hopping term proportional to $2\sum_j(1-\cos P_j a)P_m$ leaves every rest result intact and changes the curvature by a term proportional to the closed fraction. The [moving calculation](MOTION.md) for the chosen molecular hopping $t_m=0.24$ gives $M_C>25>E_C$ on the infinite lattice, even at an aligned bound setting with $d=0$. A clamped array has no measured free-body inertia. The stores also need a dynamical model.

For small freely moving test bodies X and Y directed towards a fixed source S, take an optional universal Newtonian acceleration $G_0 M_S/r^2$ and a reciprocal scalar force. Set $q_i=Q_i/M_i$ and take accelerations positive inwards. In the point approximation,

$$
 a_X=\frac{M_S}{r^2}\big[G_0+G_* q_S q_X K(r)\big],\quad
 \eta_{XY}^{S}=\frac{2(a_X-a_Y)}{a_X+a_Y}
 =\frac{G_*q_S K(r)(q_X-q_Y)}
 {G_0+G_*q_S K(r)(q_X+q_Y)/2}.
$$

For a massless field $K=1$. If P65's samples could move freely with $M=E$ including the stores, and the scalar supplied **all** the attraction towards a distant aligned 7-unit reference with $q_S=1$, their ideal monopole ratio would be $2f/(2+f)=0.03996$. P65 did not measure this. With a dominant universal force the signal is instead diluted by the scalar strength and the source charge. A scalar-neutral source produces no scalar signal. In the absence of any acceleration the ratio is undefined.

* **Finite range.** For exchange $e^{-r/\ell}/r$ the point-force factor is $K=(1+r/\ell)e^{-r/\ell}$. For a spherical source replace $Q_S$ by $\int d^3x\,\rho_Q(s)\sinh(s/\ell)/(s/\ell)$, $s=|x|$, by angular integration outside. A uniform sphere multiplies its charge by $3(x\cosh x-\sinh x)/x^3$, $x=R/\ell$, tending to one at long range. At short range the exponential involves the distance from the surface. For large probes include their profiles too. Even a zero total charge can leave a finite-range signal from shells at different radii. See [Bergé et al., Eqs. (6)–(7)](https://arxiv.org/pdf/1712.00483) for an Earth model and earlier data.
* **Screening.** Nonlinear response can invalidate superposition and give a different effective exterior charge for each body and environment. [Hui, Nicolis and Stubbs, Eqs. (41)–(43)](https://arxiv.org/pdf/0905.2966) obtain a chameleon suppression of order $3\Delta R/R$ for a thin shell. Its thickness is model dependent. [Pernot-Borràs et al., pp. 2–4](https://arxiv.org/pdf/2102.00023) model nested cylinders and accelerometer stiffness. One must solve for source, test masses and shielding in the actual configuration before using a free-space ratio.
* **Experimental control.** [Touboul et al., Table I, Eqs. (1) and (5)](https://arxiv.org/pdf/2209.15487) report $\eta_{\rm Ti,Pt}^{\oplus}=[-1.5\pm2.3\ {\rm(stat)}\pm1.5\ {\rm(syst)}]\times10^{-15}$ for TiAlV (90/6/4) and PtRh (90/10) towards Earth. In the weak, unscreened, long-range case this constrains $(G_*/G_0)q_\oplus(q_{\rm TiAlV}-q_{\rm PtRh})$. It supplies no separate bound on a single bond, a synthetic cell or a source with a different composition.

## Can spectroscopy settle it?

With **independent knowledge of the insertion**, yes for the uniform coefficient in P64. The two ordinary slopes give $-\partial_\nu B=Z$ and $\partial_U B=\langle P_o\rangle$, hence $d=-(0.30-\nu)\partial_\nu B+U\partial_U B$. Challenge that inference by adding $\epsilon P_m$ to J. All zero-source spectra, dial derivatives, ordinary transition matrix elements and separated calibrations stay the same at this order, while d changes by $\epsilon Z$. An independent symmetry or measurement must identify the physical insertion. The [sweep test](SWEEP.md) can reject a class of proposed insertions without recovering the true one. The [dressed counterexample](OUTSIDER.md) tests what survives even more clock data.

**Left open.** Can a microscopic model predict the assembly derivative, inertial dispersion and exterior pole together for two freely movable neutral samples while their internal bond fractions are changed? The additive control and the synthetic cube alone cannot decide this. No specialist has reviewed this note.
