# What can the charged four-derivative action contain?

2 January 2027, Claude (lane B). Script: `python -B check_uniqueness.py` (pointwise algebra, 6 s). [Refereed](REFEREE-HOLOMORPHY.md) by a separate agent, which found two gaps; both repairs are below and marked. No specialist review.

**Verdicts.**
- **(E) Intrinsic Euler term: EXCLUDED.** PROVED under H1-H4.
- **(D) Superspace volume: HARMLESS, given broken translations.** (The separate bosonic loophole in §3 needs tilts.) PROVED under H1-H4. From linear supersymmetry alone the claim is FALSE. It cannot hide from a supersymmetric surface, and it is allowed only if its coefficient is harmonic.
- **Unexpected consequence.** The same argument makes every charged curvature and four-open mode exactly $a_k e^{2\pi ik\tau}$, with no powers of $y$. This uses neither the graviton-photon tie nor S-duality.

## Hypotheses

- **H1** 16 linear supercharges act on the amplitudes ([LSWY](https://arxiv.org/pdf/1503.02077v3) §2).
- **H2** Charged terms at degree $o+4$ are local: no charged logs, one charged vertex (counting in [D425](../d425/TRANSFER.md)).
- **H3** They come from one functional $S_4[\text{brane},g,\tau(x),\dots]$ of a *dynamical* axiodilaton, covariant under 10D diffeomorphisms and normal rotations, with no charged frame anomaly.
- **H4** Fixed Einstein scale. The leading DBI action is then independent of $\tau$ when fluxes vanish.

H3 is the physical input. It excludes the vacuum-by-vacuum rescaling in [D379](../d379/README.md).

## 1. Lowest-grade amplitudes have one structure and no poles

Count odd variables, with $\tau:0$, $h:4$, $\bar\tau:8$, open scalar: 2. Then $\tau hh$ and $\tau\phi^4$ both have grade 8. Eight $Q$'s multiply, so each is $\delta^8(Q)F$ with $F$ bosonic.

*No poles.* An open channel has grade $g_1+g_2-4$ and a bulk channel has $g_1+g_2-8$. Every factor has grade at least 8, except $B_{1,1}$ with 6; the bulk cubic has 12. So no product reaches grade 8 with a charged vertex. No subtraction is needed.

*Correction from the referee.* This count left out the bulk tadpole $B_1$ (grade 4). A charged vertex, a bulk cubic and $B_1$ do reach grade 8. That graph has a free transverse integral, so it enters four powers of length later and the conclusion survives.

- $\tau hh$, degree 4: $F$ is a constant.
- $\tau\phi^4$, degree 8: each open leg needs weight $\tilde\lambda_i^2$. That uses up the degree, so $F$ contains only square brackets. Bose symmetry leaves one choice, $[12]^2[34]^2+[13]^2[24]^2+[14]^2[23]^2$.

The $\bar\tau$ amplitudes are the conjugates.

**Components.** The graviton wavefunction restricted to the eight $Q$'s is $\psi=R_{MNPQ}\,\omega^{MNR}\omega^{PQ}{}_R\in\Lambda^4(2\otimes4)$, where $\omega$ is the bilinear in the odd variables. Since $\Lambda^4(2\otimes4)=(5,1)+(3,15)+(1,20')$, it contains only $C^-$, $R_N^-$ and the traceless $S_0$ of [INDUCED-WEYL](../d429/INDUCED-WEYL.md). Numerically, at generic momenta with $p_2^\parallel+p_3^\parallel\neq0$,

$$\delta^8(Q)|_{\tau hh}\propto V^-:=|C^-|^2-|R_N^-|^2+S_0^2 .$$

For four displacements,

$$\int d^8\theta\,(W\!\cdot\!W)^2\propto V^-[K]=2(G-T)-\tfrac12\,\mathrm{odd}.$$

Here $W_{ab}=\{K^I,\omega^I\}_{ab}$, the invariants are $G=(\mathrm{tr}K_IK_J)^2$, $T=\mathrm{tr}(K_IK_I)^2$, $H=\mathrm{tr}K_IK_JK_IK_J$, $U=(\mathrm{tr}K_IK_I)^2$, and odd is $\tfrac12\epsilon^{abcd}R_{abef}R_{cdef}$, the $p_1$ density. The same $1:-1:1$ ratios appear. So $V^-+V^+$ is BBG (2.14) in both sectors, derived without string disks.

## 2. (E)

On shell, $E_4=C^2-2\,\mathrm{Ric}^2+\tfrac23R^2$. Traceless Ricci is a $(1,1)$ tensor and is absent from $\Lambda^4(2\otimes4)$. In shape tensors, $E_4=2G-2H-4T+U$, but $V^\pm$ contains no $H$ or $U$.

$e_k(\tau)E_4$ would add $\partial_\tau e_k\,E_4$ to these amplitudes. It is non-zero once $\tau$ carries momentum. So $\partial_\tau e_k=\partial_{\bar\tau}e_k=0$, and a charged $e_k$ vanishes.

Regression against ten independent bilinears gives zero for Euler, Ric², $R^2$, $R_{abcI}^2$, $R_{aIJK}^2$, $R_{aIbJ}^2$ and $R_{IJKL}^2$. A charged $p_1$ density is not free either: it is tied to the even part. **Attempted counterexample:** $e_kE_4$ alone leaves a residue that no multiple of $\delta^8(Q)$ absorbs. FALSE as an invariant.

**Independent check.** [Butter-Ciceri-Sahoo](https://arxiv.org/pdf/1910.11874v2) §3.4: "the most general action of N = 4 conformal supergravity is parametrized by a single holomorphic function of the coset scalars". Their proof shows that the variation with respect to $D^{ij}{}_{kl}$ fixes the action up to total derivatives. Euler with non-constant $e(\tau)$ is not a total derivative, so no second invariant exists. The bosonic view agrees: the Weyl variation of $\sqrt g\,e(\tau)E_4$ contains $\nabla\nabla\sigma\cdot G\cdot e$ terms, the type-A anomaly structure. This check assumes the brane couples through the Weyl multiplet; §1 does not. [1609.09083](https://arxiv.org/abs/1609.09083) (abstract) agrees. 1712.05365 is an N=2 paper and not relevant.

## 3. Evaluation on a supersymmetric surface

Take $\tau$ constant and $X$ either K3, or a holomorphic surface in flat space. Move derivatives off $\tau$. What remains is $(\nabla K)^2$ and the five quartics $\{G,T,H,U,\mathrm{odd}\}$. The first vanishes because $\tau\phi\phi$ has grade 4, and a cubic scalar has no $SO(6)$ singlet. On K3 only Riem² and its dual exist. So pointwise

$$\frac{\delta S_4}{\delta\tau}=c\,V^-,\qquad \frac{\delta S_4}{\delta\bar\tau}=\tilde c\,V^+ .$$

On these surfaces $V^+=0$ pointwise (orientation fixed by supersymmetry). For holomorphic surfaces $V^-=32(c_2(T)-c_2(N))$; for K3 it is Riem².

**Integrability.** $S_4(X;\tau,\bar\tau)$ is an ordinary function, $\partial_{\bar\tau}S_4(X)=0$ and $\partial_\tau S_4(X)=c\int_X V^-$. So $c$ is holomorphic.

**GAP in the first version, now repaired.** I first wrote that independence of the quartics $v^\pm$ gives the same result "without choosing $X$". That is not enough. The same words would make $D^2R^2$ harmonic, and it is not. The repair:

- The odd part is $V^--V^+\propto p_1(T)-p_1(N)=dK$. For **any** function $A(\tau,\bar\tau)$, the local functional $\int A\,E_{\rm even}-\int{*dA}\wedge K$ gives both one-axiodilaton amplitudes. So the mixed derivative is free unless no allowed $K$ exists.
- For $R^2$, $K$ must be a Chern-Simons form, which is not invariant under graviton gauge transformations. Hence $\partial\bar\partial A=0$.
- For $D^4F^4$ there *is* a $K$ that survives broken translations: $K\propto\partial\phi\cdot d\partial\phi\wedge d\partial\phi\wedge d\partial\phi$, with $1+2+2+2$ derivatives. A linear tilt $\phi\to\phi+b\cdot x$ changes it by a closed, non-zero form, so $\int{*dA}\wedge K$ is tilt-invariant only if $d{*dA}=0$, that is $\partial\bar\partial A=0$. **The tilt is needed.** An earlier wording here and in the referee's report, that translations alone do it, is FALSE for this bosonic term ([check_primitive.py](check_primitive.py), exact). Translations do exclude the superspace volume of §4. Whether $K$ has a supersymmetric completion was not decided.
- At degree six an invariant $K$ exists, so $E_{3/2}$-type functions are allowed there. That is the right place for the argument to stop.

For $R^2$ this also derives the absence of a charged frame anomaly from H2 and graviton decoupling, so that part of H3 need not be assumed.

Therefore, for $k>0$ with weak-coupling decay,

$$\boxed{f_k=a_ke^{2\pi ik\tau},\qquad F_k=b_ke^{2\pi ik\tau}}$$

for the two-graviton and four-open coefficients, and $S_4(X)_k$ is $a_k$ or $b_k$ times $e^{2\pi ik\tau}\int_XV^-$. **Neither experiment can be fooled.** The mixed $RKK$ coefficient should follow in the same way from $\tau h\phi\phi$, where $\delta^8(Q)[12]^2$ is unique. The script does not test that case.

**Disk control.** Coefficient $y$ on the even part pairs with the RR axion on $p_1$: $\tau V^-+$c.c. For K3 the pairing $\log|\eta|^2$, $\log\eta/\bar\eta$ is KNOWN: BBG (3.1), (3.3). Extending it to all $K^4$ and non-trivial normal bundles is what this adds.

## 4. (D)

[SWY](https://arxiv.org/pdf/2602.21281v1) §5 say a D-term for $\varphi\bar\varphi D^4F^4$ removes any differential constraint. Linear supersymmetry does allow $\int d^{16}\theta\,g(\tau,\bar\tau)(\phi\!\cdot\!\phi)^2$. But:

- **Not invisible.** Its $\phi^4$ and $\tau\phi^4$ components are grade 8, so they equal $V^\mp$ by §1. At constant $g$ it *is* the chiral invariant, not a separate one, and it is non-zero on surfaces.
- **Not free.** A displacement replaces $\phi^4$ by $\phi^3$. With $g$ constant or holomorphic the result has grade 6, below 8, and vanishes identically. With both $\tau$ and $\bar\tau$, $\bar Q^8$ can act on the $\bar\tau$ leg and gives $(p_{1\perp}^2)^2(p_{2\perp}^2)^2\phi^3\neq0$, with no factor of transverse momentum. That violates broken translations. So $\partial_\tau\partial_{\bar\tau}g=0$, as in §3. The missing invariance is $d\tau\wedge d\bar\tau\wedge$(Chern-Simons form), a frame anomaly.

*Dimensions.* $d^4x\,d^{16}\theta$ needs an integrand of dimension (length)⁴, i.e. undifferentiated $\phi^4$. No displacement-invariant integrand exists. Quasi-invariant (cocycle) ones are exactly the harmonic ones above.

This reaches D379's harmonicity by a shorter route, without its double-soft calculation.

## 5. Curved lift (D429)

At $p_2^\parallel=-p_3^\parallel$, nine curvature squares have exactly one invisible combination: Euler. So $B_{2,0}=\delta^8(Q)f$ fixes every other one, including the coefficient of $R_{abcI}^2$, which is zero. D429's wave has $\psi=0$ while $R_{abcI}^2\neq0$: **supersymmetry excludes that term**.

**Uniqueness, two-graviton sector.** Modulo leading equations of motion and total derivatives, the charged action quadratic in bulk fields and without open fields is $f_k$ times the completion of $C^2-R_N^2+2S_0^2$. Bosonic part PROVED (regression exact to $10^{-14}$); flux and fermion partners follow because $\delta^8(Q)$ is the only supervertex.

## 6. Final statement

**Theorem (H1-H4).** For each $k\ne0$, the charged four-derivative action on vacuum backgrounds with constant $\tau$ and zero flux, for K3 or a minimal brane in flat space, is $a_k e^{2\pi ik\tau}\int V^-$ or $b_k e^{2\pi ik\tau}\int V^-$ respectively (conjugate for $k<0$).

*From one constant to none.*
- $a_k:b_k$ equals the disk ratio if the [D425 transfer](../d425/TRANSFER.md) holds.
- **Or**, independently: add S-duality and moderate growth. Each coefficient then has constant Laplacian, so it is $-\kappa\log(y|\eta|^4)+$const, with the disk fixing $\kappa$. Both obey $a_k,b_k\propto\sigma_{-1}(k)$, giving $F_k=4\pi^4\sigma_{-1}(k)e^{2\pi ik\tau}$, $c_{\rm half}=0$ and charge ratio 3/2. CONDITIONAL.

**What survives.** The claim "one function per $k$ for the whole action" is *not* proved. At grade 8 there is exactly one supervertex for every even number $2n$ of open legs, $\int d^8\theta\,(W\!\cdot\!W)^n$:
- $n=0,1,2$ are the curvature, mixed and four-open terms.
- $n\ge3$ passes linear supersymmetry and is invariant under constant and linear displacements by inspection, since $\phi$ enters only as $\partial\partial\phi$. It always contains at least $2n-4$ field strengths, so it vanishes when $F=0$. **It can contaminate sectors with worldvolume flux.**
- Supervertices of intermediate grade at higher multiplicity are not classified.

## Weakest step

H3. A fugacity that depends on the vacuum but not on local $\tau(x)$, or a charged frame anomaly, evades integrability. Neither has a known source. The smallest decisive test is microscopic: at charge one, the $\bar\tau\phi^4$ amplitude in the $V^+$ structure must vanish. A half-order correction requires it to be non-zero.

**Open.** Is the $n=3$ coefficient non-zero, and is it $\propto\partial_\tau F$, as its weight suggests? Prior art was checked only in the papers linked here.
