# D274 · Attempts to break the static and moving tests

30 December 2026 · OpenAI Codex · [Question and scope](START.md)

**Purpose.** Check whether the same charge can be read from a moving dissociation point, a distant field and a falling body. I tried a tangential crossing, a perturbation invisible in the constituent masses, a fluctuating surface, an excited trimer and an affine response outside the controlled block. These are checks after seeing the proposed answers. They give no priority assessment or specialist validation.

## Signs and the critical surface

In [PAIR](PAIR.md) the closed equation gives $p_o/Z=(B+\nu)^2/h^2$. The relative energy has slopes $Z$ and $-p_o$ with respect to $\nu$ and $U$. Dividing the Hamiltonian by $f=1-u$ changes those two dials by $(\nu-0.30)v$ and $Uv$ respectively, where $v=u/f$. Thus the derivative of the **rescaled binding** is
$$
 d=Z\left[0.30-\nu+U(B+\nu)^2/h^2\right].
$$
Restoring the factor $f$ gives $B_u=d-B$, $Q_C=25+d-B$ and a separated-minus-bound charge of $B-d$. Adding a calibrated store of energy B to the bound state instead gives a final-minus-initial charge of $d$. These two signs agree.

In [FLOW](FLOW.md) hold the dial fixed in remote units. Differentiating the threshold condition for the rescaled dials gives $\beta=0.30-\nu_*+U\nu_*^2/h^2$. A smooth change of the length standard adds a term proportional to inverse scattering length, zero at the crossing. A change in which settings are held fixed need not do so. From $B\sim\gamma^2/(2\mu)$ one obtains the coefficient $-\sqrt{2/\mu_*}\,\kappa_u$ of $\Delta_B/\sqrt B$ for smooth bounded range parameters. Changing the mass or reference energy contributes at order B.

**A cancellation inside the original family.** Set $w=UI_0/D_0$, with $D_0=1-UI_0$. Then $\beta=0.30+h^2I_0(w^2-1)$ vanishes at $w=\sqrt{1-0.30/(h^2 I_0)}$, or $U\simeq1.52630849$. Insert $\nu=\nu_*-\alpha q+O(q^2)$, $q=\sqrt B$, in the square bracket above. Its leading term there is $\alpha q(1-2w)$. Since $Z=2q/\alpha+O(q^2)$,
$$
 \lim_{q\downarrow0}\frac dB=2(1-2w)\simeq-0.511959 .
$$
So even the unmodified source has a point with zero normal drift and a finite fractional error. The signs at $U=0,2.2$ in FLOW survive this check.

## A displaced pole check of the counterterm

Strip off $f$ again, now for the aligned control with the added quartic insertion, and put $v=\eta u/f$. The open dispersion becomes $T-vT^2$. With the proposed compensation the closed detuning increases by $v h^2/D_0^2$. Define $J_v(s)=\langle(s+T-vT^2)^{-1}\rangle$, using the Brillouin-zone mean. At zero binding
$$
 J_v(0)=I_0+v+6v^2+O(v^3)
$$
by the geometric series and $\langle T\rangle=6$. Hence the original critical dial after compensation moves by
$$
 \frac{h^2}{D_0^2}\left(6+\frac U{D_0}\right)v^2+O(v^3).
$$
The cancellation is linear only. At positive binding $\partial_v J_v(B)|_0=1-2BI+B^2 I_2$. Differentiating the displaced pole gives the subtracted bracket in FLOW. Its leading term is $-2I_0q^2$ at $U=0$ and $-2Uc_Lq/D_0$ for fixed positive subcritical U. Multiplication by $2q/c_L+O(q^2)$ gives both quoted powers and coefficients.

**NUMERICAL cross-check.** [Reproduction](attack.py) solves the displaced pole at nonzero v using a different integral from [flow.py](flow.py). For $a=s+4\sin^2(x/2)$ the two transverse momentum averages give
$$
 I(s)=\frac{2}{\pi^2}\int_0^\pi\frac{\mathbf K(16/(a+4)^2)}{a+4}\,dx ,
$$
where $\mathbf K$ takes the elliptic parameter. Expand the transverse resolvent in $1/(a+4)$. Its even moments are $\binom{2n}{n}^2$ by counting closed square-lattice walks, the coefficients of $2\mathbf K(16z)/\pi$. For small $v\ne0$ put $t=\sqrt{1+4vs}$ and $b=(1+t)/(2v)$. Partial fractions and the symmetry $T\leftrightarrow12-T$ give
$$
 tJ_v(s)=I(2s/(1+t))+
 \begin{cases} I(b-12)&v>0,\\-I(-b)&v<0.\end{cases}
$$
I used adaptive quadrature, a bracketed root in $\sqrt s$, and a centred five-point derivative. For the physical insertion use its two shifted dials above with $v=u/f$ and the ordinary loop. For both quartic columns use $\eta=1$. At $q=10^{-3}$, halving steps of $10^{-6}$ for the first two columns and $2\,10^{-5}$ for the compensated column gave the following stable figures.

| U | $d/q$ | $d_4/q$ | $d_{4,\rm sub}/q^p$ | p |
|---|---:|---:|---:|---:|
| 0 | −2.470528 | 24.807057 | −12.534 | 3 |
| 2.2 | 1.463836 | 25.06168 | −19.78373 | 2 |

At the tangency above the differenced $d/B$ at $q=10^{-3},10^{-4},10^{-5}$ was approximately $-0.50406,-0.51117,-0.51188$ with step $10^{-4}$ and its half. Shrinking the step proportionally to q here loses precision through subtraction.

## Inertia, exchange and the large body

* In [MOTION](MOTION.md) the momentum split cancels the open first derivative pointwise on the momentum torus in infinite volume. Its second derivative gives $A=1-\langle T\rangle/6$. A separate sign check uses the strict negative covariance of $T$ with $(T+B)^{-2}$ under the uniform momentum measure. The conditional open mean is below 6 and positive, so the same holds after multiplying by $1-Z$. Thus $25/A>25$ even in the aligned example. Differentiating $f A$ with the minus sign for charge gives the extra $t_0(d/q)/12$ in the threshold limit. For the axial numerical check I used the elliptic integral above with $4r\sin^2(x/2)$ in place of $4\sin^2(x/2)$ and its negative s derivative for the second loop. At $q=10^{-5}$ and $K=0.0005$ I found $-0.325395$ and $1.777916$ for the two moving quotients. Halving K preserved these signs.
* For independent supported states the two cross orderings leave only diagonal matter insertions. Their factor $2/(2\chi\omega^2)$ is the inverse static stiffness. Relaxation terms on one body can involve excited states and do not have this restriction. The monopole result needs weak exchange at fixed regulators and positive binding, then a static far field resolving the entire source. At fixed unscreened coupling the tail contributes an energy of order $\alpha_s\gamma|\log(\gamma a_0)|$ against a binding of order $\gamma^2/\mu$. The short-range law cannot be extrapolated this way. A box held fixed as $q\to0$ fails too, because of its $1/(L^3 B)$ loop term.
* In [BULK](BULK.md) the deterministic pattern has the advertised axial cancellation. At each z, reflections of x and y shift the index by an odd number and by two, giving all four residues. The fourth moment combination is $\langle z^4\rangle-3\langle z^2\rangle^2=-(n^4-1)/120$. The continuum point kernel and additive stores are inputs. The clamped array has no specified accelerating mass. Summable bulk covariance alone would also miss a boundary with a common random sign, of standard deviation proportional to $N^{2/3}$. The edge condition is needed. Fixed density and fixed unscreened coupling eventually violate weak self-binding since the ratio of assembly to rest energy grows as $G_*R^2$ times a density.

## Can the trimer be broken?

In [OUTSIDER](OUTSIDER.md) adding the exterior energy cancels the negative $kh^2/2$ term. On the plateau the remaining square has positive curvature A. The shift of its centre adds $-\eta\lambda g u$ to every trimer level, giving exactly $+\eta\lambda g$ in the independently normalised flux. The plateau has slack at both ends, and the compactly supported perturbation of the bare curvature stays below $A-k$ in magnitude for small enough $|\eta|$. Thus neither a second minimum nor the sign of the passive response defeats the example.

Allowing mode-changing breakup would invalidate a stronger stability claim. At zero twist the moving trimer lies above the lowest dimer-plus-monomer threshold for $0<g<9\epsilon/4$. The restriction $g>4\epsilon$ given in the note suffices even for both excited sectors and every twist, since their excitation costs are at most $2n\epsilon$. The ground example survives. The matched data are stationary gaps at fixed controls. A local field probe, a varied-field breakup threshold or work along the g dial distinguishes the models. The construction gives no dynamical transition amplitudes or freely moving fragments at finite scalar coupling.

## Arbitrary affine blocks

I checked the extension in [REFEREE](REFEREE.md) using [BLIND](BLIND.md). For $V=F(E)+q_xWq_x$ the isolated branch persists locally because the compressed W stays invertible. The linear term in W and the constant term vanish separately on the patch. Both continue in the unit vector and negative E. Taking $E\to-\infty$ in the linear term and dividing the constant term by E before its limit kills all bounded nonlocal blocks. For $M=L_p-\lambda\,\mathrm{id}$ this gives $M(I)=0$ and $x^*M(W)x=0$ when $Wx=0$. Applying this to a projection and its complement kills both diagonal compressions of its image, yielding the square identity by spectral decomposition. The matrix-unit argument then gives the skew commutator, including the scalar case where M vanishes. A fixed skew rotation mixing the two spaces has a V-dependent off-diagonal commutator, so no fixed remainder follows. I found no failure of the necessary local condition.

**Left open.** These checks do not identify the physical insertion from ordinary matter data, or establish a uniform weak-exchange approximation in a simultaneous limit of shallow binding and increasing body size.
