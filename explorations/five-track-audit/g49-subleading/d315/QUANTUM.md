# Which part of the odd measure can enter the calibrated difference?

31 December 2026. OpenAI Codex, independent P1 calculation. Conditional local theorem, exact finite-dimensional BV identities and a disk rank check. No specialist review.

The short route uses **one additional soft leg at a time**. In a common graded local expansion the hard component already saturates the eight odd variables at leading order. This makes the soft step insensitive to an annulus term of the form $\theta^8\bar w w$, even if its coefficient in a particular action is nonzero. It also avoids identifying the nonlinear supersymmetry action on every off-shell photon. The much stronger claim that the entire transported quantum density is independent of the odd coordinates has other requirements. Sections 4–6 separate them.

## 1. Statement and hypotheses

Write $g=1/\mathrm{Im}\,\tau$ (dimensionless, SWY's $g_B$), $\epsilon=\sqrt g$, $a=g/(16\pi^3)$, $r=\sqrt a\,\bar w w$, $h=\chi^2$ and $X=\chi/a^{1/4}$. Keep the eight undotted $\theta$ unscaled. In the original disk string fields the weights in eighths of a power of $g$ are 2 for $w$ and $\chi$, 3 for $\mu,\lambda$, 4 per canonically normalised D3 leg, 8 per bulk leg, $-8$ for the disk and 0 for the annulus. The weight of $w$ here is that of $C_{D^2}^{-1/2}w_{\rm SWY}$, not that of the integration variable $w_{\rm SWY}$ itself. We suppress the universal instanton factor, translational delta function, wavefunction normalisations and the common $g^2$ from the saturated leading integral.

The following are sufficient conditions on a **single** prescription.

1. Local connected vertices, the collective density and quotient have a regular graded expansion through weight four. A smooth Jacobian has annulus weight. Eliminate the invertible auxiliaries including their determinants, retain the mixed light sector, and exclude negative-weight vacuum terms including the two nilpotent masses of [D313](../d313/WARD-REVIEW.md). The leading action at $\theta=0$ is [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.26), with the neutral and mixed measures transported in the same coordinates. Products of connected surfaces are included.
2. Pure D(−1) disk terms use isolated translation and Spin(10)-covariant fermion coordinates, with the two chiral blocks as in SWY Table 1. Displacement appears in a one-point disk as its translation phase. The soft insertion represents the physical chiral scalar, with pure zero-momentum disk $K=2\pi i\,\delta\tau$ in the exponent. Its conjugate has no constant at positive instanton charge. A physical one-scalar disk at null momentum is a scalar wavefunction with no residual polarisation reference vector. The one-photon polynomial is local and gauge covariant. We require the corresponding conditions on the *sum* with pole-cancelling terms in the given prescription.
3. Leading components used below are nonzero at generic parallel momenta, as in [D313 R2](../d313/R2.md) and [RF2](../d313/RF2.md). At eight bulk legs the same projected degree-eight local superamplitude obeys the linear supersymmetry Ward identities. The ordered scalar limit is taken on the same local coefficient. Any channel which cannot be assigned the stated regular weight and locality is kept as an explicit residual, not set to zero by the argument.

Use the following hard legs. The photon degree is the on-shell Grassmann degree, with the dotted SWY (3.7) source at zero.

| $n$ | Hard legs | Bottom bulk legs added to reach eight bulk legs |
|---|---|---|
| 0 | top and bottom scalar | 6 |
| 1 | two top photons and bottom scalar | 7 |
| 2 | two top and two bottom photons | 8 |

For a component with nonzero leading amplitude write $Y$ for the relative $\epsilon$ coefficient divided by $m_n=\Gamma(n+2)/\Gamma(n+3/2)$. Within these hypotheses the added bottom scalar gives a common increment $c$ in $Y$, irrespective of $n$ or the number already added. At the same eight-bulk point, the projected eight-dilatino source adds $8b$ to the reduced answer if its single-leg mixed correction is $\epsilon b r$. Thus

$$
 e_n^{\rm local}=8b-(6+n)c,\qquad
 e_2^{\rm local}-2 e_1^{\rm local}+e_0^{\rm local}=0.                 \tag{1}
$$

The sign uses $e_n=Y_n^{\rm hard}-Y_n^{\rm reduced}$. A density already included in the reduced answer must not be added to $b$. The identity leaves the common reduced coefficients, including the neutral $h$ density in $L$, to be fixed independently. A ninth bulk leg in this test is a **bottom scalar**, not a ninth degree-one dilatino. Nine degree-one legs would be outside the degree-eight projection.

## 2. Hard saturation without a quantum symmetry postulate

**Pure scalar.** At zero lifted fields a one-scalar term homogeneous of degree $q$ in the fermions is the restriction of a Spin(10) invariant on $\wedge^q S_+$ and powers of a single ten-dimensional null momentum. Traces vanish. The multiplicities of symmetric traceless tensors of rank $l$, for $0\leq l\leq q/2$, are

| $q$ | multiplicities ordered by $l$ |
|---|---|
| 2 | 0, 0 |
| 4 | 0, 0, 0 |
| 6 | 0, 0, 0, 0 |
| 8 | 0, 0, 0, 0, 1 |

Here is an exact calculation. Use weights $(\pm1,\ldots,\pm1)/2$ with even minus parity. If $M_q$ counts sums of $q$ distinct weights, the Weyl denominator gives multiplicity $\sum_{u\in W(D_5)}\det(u) M_q(l e_1+\rho-u\rho)$, $\rho=(4,3,2,1,0)$. The first coordinate bounds $l\le q/2$. [check_quantum.py](check_quantum.py) enumerates all choices, including all 1,920 Weyl terms. The chirality convention can be reversed by reflection. This excludes the superficially allowed $\theta^4$ times a traceless transverse momentum pair on a **pure** disk. A D3-sensitive amplitude need not satisfy this stronger Spin(10) restriction.

At $q=0$ the opposite scalar one-point is zero by chirality, and there is no nonconstant invariant of one null vector. Thus a nonzero leading top scalar necessarily uses all eight $\theta$ and four momentum powers. The added soft bottom scalar at zero momentum is a constant. These statements require the scalar conditions of §1, including the treatment of a potential in the RR sector. They do not follow from dropping the field-strength vertex.

**Top photon.** At leading weight an open insertion requires the charged NS pair on its disk. The tensor is a dotted singlet or triplet. An SU(4) singlet in $\wedge^q(2,4)$ occurs only at $q=0,4,8$ with left spin $0,2,0$ respectively (at 4 the flavour epsilon symmetrises all four left indices). A top, undotted field strength cannot contract at $q=0,8$: two powers of its own null momentum converting the indices to dotted give zero by transversality. Additional traces vanish as well. The nonzero top coupling thus needs $q=4$. Its four symmetric left indices use the field strength and two further momenta, leaving a dotted triplet to pair with $W$. This is the representation content of SWY (3.8). The same argument excludes a derivative-free singlet alternative. Two top photons use all eight $\theta$. A joined disk with two photons and the mixed pair costs four more eighths, so cannot alter this leading statement. The bottom photons then see precisely the $q=0$ triplet.

These arguments use no assumption that a bare contour passes through an arbitrary off-shell vertex. They ensure that **for the three leading hard configurations**, only the $\theta=0$ vacuum action and density are sampled. For each configuration, the angular polynomial in $W$ is homogeneous of degree $2n$. Integrating the lifted fermions and $\chi$ as in SWY (3.3) leaves the radial weight $r^{2n+2} e^{-r^2}dr$. Hence inserting one extra $r$ multiplies the leading result by $m_n$ at the same generic kinematics. The positivity of the radial measure does not by itself ensure a nonzero angular coefficient, hence the kinematic qualification.

## 3. Subtract the two amplitudes before computing the annulus

Write $H$ for any row of the table with any previous bottom scalar spectators. Compare $A(H,\phi_{\rm soft})/K$ with $A(H)$. Label the external legs before differentiating. The pure constant on an independent disk cancels the **entire** latter amplitude, including all order-four hard diagrams, the true gauge volume, source Jacobians, $\theta$-dependent vacuum terms and diagrams with insufficient saturation on individual factors. This is a disconnected-disk identity in the one-instanton integral. The same collective variables are shared.

What can survive in the difference through weight four?

* A new closed leg on a nontrivial hard disk costs eight, and on an annulus at least eight. On a pure DD disk its zero-momentum phase is unity. A single $\lambda$ cannot make a right-spin scalar, and a pair already costs six. An extra pure displacement square without derivatives would contradict translation of the isolated boundary.
* The one-scalar disk with the compulsory charged pair costs four. Both fields must be NS. Its coefficient relative to $K$ is $\epsilon r(c+c_8\theta^8)$ in the soft limit. The right triplet cannot contract, and the degree-four SU(4) singlet has left spin two. This conclusion includes any local finite completion with the same field content. Now this insertion multiplies only the **leading** hard configuration. Its $c_8$ term vanishes by §2. The remainder gives $Y(H,\phi_{\rm soft})-Y(H)=c$.
* A scalar differentiated directly into a regular Jacobian carries eight. A contribution assigned to a lower weight after an inverse propagator cancels must be classified by its final connected topology. An extra long-distance or singular soft contribution is outside this enumeration.

At eight bulk legs, degree eight, the eight independent undotted supersymmetry linear forms force their product. The projected eight degree-one wavefunctions evaluate its determinant, and the two top photons or a top scalar evaluate nonzero minors. At the minimum local momentum degree the dotted photon weights exhaust the remaining momenta. This is the [D313 Ward comparison](../d313/WARD-REVIEW.md), used at one multiplicity only. With the transverse-sign projection there, each leading single-dilatino disk consumes one $\theta$. For completeness, count $\theta$ temporarily at three eighths and subtract three per external dilatino. A pure disk joining two dilatinos can cost only two, but it frees two $\theta$. In a source vertex they cost six. In a mixed vacuum vertex the nominal weight-two $\theta^2 w^2$ is excluded by SU(4), and the next weight is too large to combine with two. Pure DD vacuum terms vanish on the flat isolated moduli. Two joined pairs leave four spare $\theta$ at no remaining budget. A mixed one-dilatino correction at weight four with one $\theta$ has only the singlet $b r$. A bare $X^2$ single-source correction is excluded in the true isolated chart at this derivative degree. Together these observations give (1). No ordered-soft theorem across different physical subtraction schemes has been assumed.

**Checks against spurious cancellations.** An annulus $\theta^8\bar w w$ is of weight four, not eight. It may be present in a bare action. It vanishes in the eight-dilatino projection, and an independent added scalar constant multiplies that same term on both sides of the subtraction. A $\theta^4$ in the left singlet, transverse $20'$ coupled to traceless $\chi\chi$ can also occur in a D3-sensitive density. It cancels by the same argument. A one-photon annulus with no lifted field would require one null momentum, a transverse polarisation and a singlet in the above exterior powers. The physical photon gives at most spin one and no scalar on its own. A null momentum pair contracted on the right has zero symmetric left part. There is no spin-two contraction either. This last statement includes a rotation of the source multiplet expressed back in the original photon variables, provided no other tensor or pole survives.

In contrast an **even** analytic density $d X^2$ at relative $\epsilon$ gives $3d/(n+1)$ in the normalised moments, since $\langle X^2\rangle_{r}=3/r$. It shifts the second difference by $d$. This term belongs to the neutral cylinder matching (or the common $F$ term), not to (1). A separate unmatched displacement in each of eight dilatino sources would shift the difference by $8d_{\rm src}$ and is exactly the danger identified in D314. A change of chart must transport the odd determinant too. A nonpolynomial scaled radial profile of the type in [SPECTATORS](../d314/SPECTATORS.md) does not have a homogeneous local expansion at this weight. We have not excluded its generation by nonuniform integration.

## 4. Classical rank and exceptional states

[Moosavian–Sen–Verma (MSV) v2](https://arxiv.org/pdf/1907.10632v2) (1.1–5), (1.13–14) supplies an open transformation from the closed parameter with the disk term $-g\,\mathcal G[\Lambda^c; (\Psi^o)^M]^o/M!$, suppressing fixed normalisations. With only this gauge parameter, $\delta(\Psi^o-\mathcal G\widetilde\Psi^o)=0$. There is no inversion of picture changing at zero momentum. A disk contributes $g^{-1}$, the open prefactor is $g$ and the closed one is $g^2$ in these fields. At vanishing closed fields a BRST-closed parameter has no inhomogeneous sphere shift, and the sphere first variation vanishes. Closed disk backreaction against a disk tadpole therefore begins at annulus weight. The open disk identity survives separately at leading topology.

For one chiral piece take $(c e^{-\varphi/2}S)\bar Y$ and for the other $Y(\bar c e^{-\bar\varphi/2}\bar S)$, $Y=c\partial\xi e^{-2\varphi}$. The factor weights are zero, ghost numbers 1 and 0, pictures $-1/2$ and $-1$, and each obeys the individual $b_0$ and small Hilbert conditions. The level-matched product obeys the semi-relative condition. In SWY (A.25–29) the primary conformal terms cancel on $c$ times weight one. In the OPE with $Y$, the supercurrent term has powers $2-2$ or higher and the $b\eta\partial\eta$ term at worst $4-1-3=0$, giving no BRST residue. On the other factor the momentum constraint vanishes at zero momentum. The gauge parameter is chosen with odd coefficient in the classical variation.

Use the dual open state $c\partial c e^{-3\varphi/2} S'$ with the conjugate spinor. The leading $b(u)c\partial c$ contraction is $-c/u^2$. Multiplication by $u^3$ from the exponential OPE and reordering $\eta c=-c\eta$ leaves $u c\eta$. Thus the last term of (A.28) gives the constant $-c\eta e^{\varphi/2}S'/4$ in this ordering, before the common spin cocycle. The non-total-derivative ghost term starts at $u$ and the matter term's constant is proportional to momentum. The doubled disk products at $z,v=\bar z,x$ have position factors

$$
 (z-v)(z-x)(v-x)\cdot
 \frac{v-x}{(z-v)(z-x)}\cdot\frac{1}{(v-x)^2}=1
$$

up to the overall sign from the $\partial\xi,\eta$ order. Both chiral overlaps have full rank before taking the boundary projection. The pure disk Chan–Paton trace is one. Choose the relative phase of the **currents** as in SWY (2.21), so $Q^- = Q_L-iQ_R$ annihilates the D(−1) and $Q_R=-iQ_L$ on its boundary state. Changing four reflection signs multiplies this relation by the four-gamma volume element $V$ with $V^2=1$ and trace zero. Naming its $-1$ eigenspace undotted gives $Q^+$ zero on the D3 and twice the chiral shift on the D(−1) there, of rank eight. The script constructs the Clifford matrices explicitly. The relative signs use SWY's gluing identification. The ghost computation alone does **not** establish the absolute MSV-to-SWY spin-cocycle and source normalisation.

On the complement of a fixed light projector $P$ commuting with $Q_B,b_0$, take $K=b_0 L_0^{-1}(1-P)$. Then $\{Q_B,K\}=1-P$. The body compensator $-K\delta\Psi$ cancels the heavy $b_0$ violation since $b_0 Q_B K=b_0(1-P)$. One can use the same construction on the tilde sector if the projector and homotopy intertwine $\mathcal G$. With gauge-for-gauge redundancies removed on the image of $K$, a body inverse $M^{-1}$ extends to $\sum_{j=0}^8(-M^{-1}N)^j M^{-1}$ for a perturbation $N$ in the eight-generator nilpotent ideal. The mixed null-module transport of [D314](../d314/ODD-ORBIT.md) then applies if the compensated orbit is stationary and the eliminated Hessian invertible. In particular a matrix congruence on the complete null module is required. The heavy formula cannot act on $L_0=0$ states.

For the exceptional neutral directions, SWY (2.8–11), (2.14) and Appendix B distinguish the $2\pi$-periodic rigid phase and the remaining auxiliary. At leading order the SFT gauge parameter has period $-8\pi i$ and the odd-coordinate relation is $\widetilde\theta=\theta/(2\pi i)$. Keep the quotient by the fixed Haar volume on the charged vector space, including $w=0$, rather than gauge-fixing a phase by dividing by a component of $w$. For example define the SFT parameter differential as $-4i(1+\epsilon q r)$ times the physical differential, and the eight SFT odd coordinates as $(1+\epsilon\beta r)\theta/(2\pi i)$ in a triangular chart. Relative to the leading constants the quotient and odd Berezinian give $1-\epsilon(q+8\beta)r$. An additional exponent $+\epsilon f r$ leaves $f-q-8\beta$ in this convention. This illustrative expression does not separate invariant coefficients. The auxiliary Gaussian and its coupling must be kept, including the sewn exchange before evaluating any of these functions. [Sen v2](https://arxiv.org/pdf/2002.04043v2) §§3.1–3.3 explains the field-dependent ghost conversion and non-Siegel exchange. A full BV push-forward also carries the corresponding antifield partners.

## 5. Quantum transport with an open algebra

Here is a test stronger than (1). Start with a regulated BV push-forward, if defined, to a smooth nonvanishing Berezin density $\rho$ on collective variables, remaining fields and source multiplets $s$ (with flat spectator source measure). Include the integrated-out determinants in $\rho$. Drop an overall constant before taking logarithms. Write $R_a$ for eight odd variations acting on this space. Use left odd derivatives and

$$
 \mathrm{div}_\rho V=\sum_i(-1)^{|i|(1+|V|)}\partial_i V^i+V\log\rho.
$$

Set $B_a{}^i=R_a\theta^i$, $C_i{}^a=(B^{-1})_i{}^a$ and $U_i=C_i{}^aR_a$. The body rank test makes this chart possible near the origin. Then exactly

$$
 \mathrm{div}_{\rho/\det B} U_i =
 C_i{}^a \mathrm{div}_\rho R_a -
 C_i{}^a C_j{}^b\{R_a,R_b\}\theta^j .                                \tag{2}
$$

Indeed $\mathrm{div}_\rho U_i=C_i{}^a\mathrm{div}_\rho R_a+R_b C_i{}^b$ and $R_b C_i{}^b=-C_i{}^a(R_b B_a{}^j)C_j{}^b$. Subtract $U_i\log\det B$ and add the two orders. The transpose placement matters. For commuting even entries the determinant is ordinary. This is the inverse factor appropriate to an odd frame. Multiplying by this factor without transforming the integration coordinates and observables would change the physical density.

A complementary formula does not require off-shell closure. With $y$ the remaining fields, define the joint map

$$
 \Phi(\eta,y,t)=\exp(\eta^a R_a)(0,y,t),\qquad
 J=\mathrm{Ber}\,D\Phi,\qquad E=\eta^a\partial_{\eta^a}.
$$

The expansion terminates and the invertible body gives a formal inverse. On the target denote the pulled-back inverse odd functions also by $\eta$. Since $\Phi_* E=\eta^aR_a$ and $\mathrm{div}\, E=-8$,

$$
 E\log[J (\rho\circ\Phi)] =
 \left[\eta^a \mathrm{div}_\rho R_a
 -\sum_a (R_a\eta^a-1)\right]\circ\Phi .                              \tag{3}
$$

This follows by covariance of divergence and the odd product rule. The zero-order Jacobian is $1/\det B(0,y,t)$. Divide each positive exterior degree on the right by that degree to integrate (3). If the two defects vanish the transported density has no residual odd mass. The second defect is absent for straight translations and need not vanish for an open algebra. Equation (2) measures a corresponding closure contraction in the normalised frame.

For a linear chiral action on asymptotic sources $R_a s=Q_a s$ in a fixed basis, $s=e^{\eta Q}t$. A physical insertion is obtained by setting $t=e^{-\eta Q}s$ **after** (3). The transformation $t\leftrightarrow s$ holding $\eta,y$ fixed is triangular with Berezinian one (odd off-diagonal matrices have zero supertrace). Consequently the joint Jacobian evaluated at that $t$ is the fixed-physical-source Jacobian. Computing only the field subblock at fixed **initial** source can give the wrong answer. If the source variation is nonlinear or depends on the outgoing fields one must include the additional source block and rederive this step.

The exact executable example uses eight independent odd variables, an odd source $p$, a commuting source $j$ and one even coordinate $y$. Put $\Omega=t_1\cdots t_8$ and take $\theta_1=t_1(1+2y t_3t_4-3y t_2p)$, $\theta_i=t_i$ otherwise, $x=y+5y^2\Omega+7y t_2p$ and $p_{\rm out}=p+t_1 j$. Computation as a joint $1|9$ map agrees with the $1|8$ derivative at fixed $p_{\rm out}$, after substitution. The fixed-input subblock fails. A $+10y\Omega$ in the Jacobian and $-10y\Omega$ in a compensating density cancel. This is an algebraic fixture, not an annulus evaluation. A second test adds $k y t_1t_3\partial_{t_2}$ to the second odd generator and a nonconstant log density. Three closure contractions are then nonzero and (2) still holds. A preliminary off-diagonal perturbation had zero contracted trace despite nonclosure. The nonzero control also detected a transposed inverse-index error in an initial check.

## 6. What is missing from the quantum identity?

MSV §§4–5, especially (5.1–5), gives $\Delta e^{S_{\rm BV}}=0$ with self-sewings. At a common compatible split, integrating on the heavy Lagrangian gives $\Delta_{\rm ret}\int e^S=-\int\Delta_{\rm heavy} e^S$. A nonzero boundary of this last integral matters. Compare [Sen v2](https://arxiv.org/pdf/2407.06278v2), §2 and (3.1), for the closed effective action. To deduce zero divergence for the chiral source transformation, one would need to retain the corresponding commuting ghost and source antifields through this step. The coefficient linear in the ghost in a proper reduced master equation, with gauge-trace terms accounted for in the quotient, gives the Ward divergence. Closure also receives higher-antifield contributions. Merely differentiating an antifield-zero action discards them. The classical $-g\,\mathcal G[\Lambda;\cdots]$ does not give that quantum coefficient. [Sen v2](https://arxiv.org/pdf/1508.02481v2) (4.25–26) is instructive: the subtracted identity isolates the action on each asymptotic leg in a perturbative 1PI setting. Its hypotheses do not automatically apply to retained mixed zero modes.

An explicit possible tree remainder is worth retaining. If $A$ is the D3 open field, $D$ the full disk exponent and one sets $A$ equal only to the pure D3 solution, the chain rule leaves a term proportional to

$$
 (Q_a s\cdot\partial_s A-R_a A)\,\partial_A D .
$$

For local mixed pieces each factor can begin with a charged pair. This gives weight $4+4-8=0$ and, with one more photon, weight four. On a full stationary complement the interior term goes away, but external boundary terms and cancelled D3 propagators still have to be tracked. This is why nonlinearly rotating an off-shell D3 wavefunction was **not** used to prove (1). Equations (2–3) identify the missing measure and source calculation in that stronger approach.

An operational residual for the shorter route is

$$
 d_{n,j}=\frac{[\epsilon]\big(A(H_j,\phi_{\rm soft})/K-A(H_j)\big)}
                    {m_n A^{(0)}(H_j)}-c,
$$

where $H_j$ has $j$ already soft spectators. Strip the common leading power and take the physical finite local projection. This formula assumes equality at leading order after dividing by $K$. If $u_n$ is the excess over $8b$ in the measured eight-dilatino comparison, including any failure of the same-multiplicity Ward projection, the still unmeasured discrepancy is exactly

$$
 \Delta_n^2\left[u_n-\sum_{j=0}^{5+n} d_{n,j}\right]_{n=0}.
$$

This makes the limit of the local theorem testable. A pole with a finite reference-dependent scalar remainder, an exceptional-state boundary at negative grade, or a moving region violating regularity would require a calculation outside (1). Neither a full quantum generator for SWY nor the physical value of this residual has been obtained here.

**Reproduction.** Run the adjacent Python script [check_quantum.py](check_quantum.py) with SymPy. It checks the two exterior calculations, the Weyl multiplicities, the isolated PCO powers, position cancellation and the rank with the stated current phases. It does not simulate a string vertex, prove equivalence of the soft subtractions, or validate the global integration cycle.
