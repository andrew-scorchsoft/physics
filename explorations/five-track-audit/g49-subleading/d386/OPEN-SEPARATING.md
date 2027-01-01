# D386 — separating open NS seam: the actual auxiliary spectator and its marked collar

**Partial physical result, in a regular common even-spin separating chart.** The free-PCO auxiliary one-point on a uniform spectator annulus and its finite W-marked component have an exact QA vertical counterpart. The marked ND4 spectator has a nonzero attached coefficient even though its unmarked supersymmetric character vanishes. That coefficient is a representative/vertical seam term, not a standalone physical source. For a disk with both mixed fields on shell and no scalar, the algebraic-pair Stokes cancellation works with the actual mixed cubic and common orientation. A separate mixed-ground separating channel has a controlled physical scalar kinetic mark, using D385's fixed-M source slope. Neither calculation establishes the full common-background identity or half-order coefficient. No specialist review.

Sources reopened: [SWY 2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.4–9),(2.14–18), A.22–29,B.1–3; [MSV 1907.10632v2](https://arxiv.org/abs/1907.10632v2) form/sewing identities; [Sen–Witten 1504.00609](https://arxiv.org/abs/1504.00609), [Mamade 2612.39804v1](https://arxiv.org/html/2612.39804v1) (4.1–5); [Abel–Schofield hep-th/0412206v2](https://arxiv.org/pdf/hep-th/0412206v2) (2.43–45). Repository bridges: D346/SOFT-CONTACT (actual A,B contractible pair), D345/NEUTRAL and D311/ANNULUS (uniform supersymmetric spectator and common cutoff), D385/VERTICAL-DILATON (conditional βγ Gaussian and marked fiber), D385/DISK-EXCEPTIONAL (actual mixed-disk one-scalar source and restricted off-shell PCO transfer), D348/RR-DISPLACED (RR translation pole), D349/STRIP (retained mixed line split).

## 1. One-open-line separating picture budget

The source-marked mixed annulus has two NS BCC ends and one ordinary closed NSNS source. Original pictures are −1,−1 for the two opens and (−1,−1) for the closed source, so four PCOs are needed. In the useful compact chart two are attached to the closed ghost representative and one to each hard BCC. At a separating open NS node the two components each have an internal NS end in picture −1; no extra X is attached to an ordinary NS propagator.

If the disk bubble contains both BCCs and **the mark**, it requires three PCOs (two mixed −1, internal −1, closed −2, disk anomaly −2). The annulus with only its neutral node requires one. One of the original hard PCOs must leave the disk. If instead the disk bubble contains both BCCs and **no mark**, its three NS opens require one PCO, and the marked spectator annulus with an NS node and closed scalar requires three. Again one hard PCO must be transferred, now in addition to the two on the mark. If the disk contains one BCC, the mark and a mixed NS node, its 2-open/1-closed budget is two, and the annulus two mixed opens likewise needs two: transfer a hard PCO to the mixed annulus end. A disk with the mark and neutral node only uses one PCO and the other component uses three; this requires moving a mark PCO rather than assuming the two mark PCOs stay together.

At the separating channel with both BCCs in the disk, the spectator annulus has **uniform** boundaries. Depending on which arc is left, it can be identical-boundary (D3/D3 or D(−1)/D(−1)) or uniform D3/D(−1) with four ND directions. Their unmarked supersymmetric partition identities hold at each modulus, including the common displacement factor in the ND4 case (D345/NEUTRAL). This does not say that every marked ghost one-point is zero.

## 2. The actual one-A spectator at a free PCO

Use SWY's algebraic DD auxiliary and its BRST image (D346),

    A=c∂c ∂ξ e^(−2φ),     Q A = B = −cη/2.

Set the spectator node u and free PCO a, d=a−u. Work at fixed annulus modulus, even-spin ν, distinct nonsingular points, flat coordinates in the doubled torus. Let

    E(d)=θ₁(d)/θ₁′(0), F(d)=∂_d log E(d),
    Sν(d)=θν(d)/(θν(0) E(d)),       G(r,s)=−Sν(r−s),
    N_bc=⟨B_t c(u)⟩.

The last is the actual single translation/modulus zero-mode pairing: choose the usual normalized flat Beltrami form B_t. At one fixed node the only bosonic modulus of the unmarked annulus is t. Its normalized bc pairing is constant in u; \(\partial c(u)\) has no translation zero mode. The zero-mode-subtracted bc nonzero-mode propagator has the prime logarithmic kernel F plus at most constant/affine source-independent terms; the twice-differentiated kernel is F″. Keep its common orientation: with ghost word \(B_t b(a)c(u)\partial c(u)\), Wick signs give \(N_{bc}F'(d)\) (B_t paired with the first c has one crossing, and \(b(a)\partial c(u)\) is \(-F'(d)\)). Differentiating a gives \(N_{bc}F''(d)\).

The φ charge of A is −2. There is only one PCO on this spectator, so the only horizontal contribution is X₂, the two ghost terms of SWY A.28:

    X₂(a)=−¼[e^(2φ)∂η b+∂(e^(2φ)η b)] (a).
    Y(a)=ηe^(2φ)(a),    P(u)=∂ξe^(−2φ)(u).

The relative even-spin correlator, including the superghost determinant and suppressing common oscillator factors, is

    Tν(d)=⟨Y(a)P(u)⟩ν = 1/[θν(0) Sν(d)²].                    (1)

One derivation uses D385's exact constrained βγ inverse. Delta pair δβ(a)δγ(u) has relative correlator \(B_\nu=1/[\theta_\nu(0)S_\nu(d)]\) and conditioned covariance

    K(r,s)=−Sν(r−s)+Sν(r−u)Sν(a−s)/Sν(d).

The local operators Y(a) and P(u) are the simple-pole coefficients of \(\gamma(s)\delta\beta(a)\) and \(\beta(r)\delta\gamma(u)\), respectively. Multiplying K by their two pole differences and fixing their cocycle/order from the local η–∂ξ and φ OPE gives (1); the relative overall sign is fixed by \(T_\nu(d)\sim d^2/\theta_\nu(0)\). This is not a separate assumption of a periodic ηξ Green's function times an independent φ theta determinant.

A current \(j(p)=\partial\phi(p)=:\beta\gamma:(p)\) on YP gives \(2T_\nu N(p)\), where \(N(p)=S_\nu(p-u)S_\nu(a-p)/S_\nu(d)\). Indeed the conditioned Gaussian has the contraction of j with the βγ pole pair as well as their own pairing (twice the normalized constrained current). From the theta addition formula,

    N(p)=F(p−u)−F(p−a)−θν′(d)/θν(d).

Its regular part at p=a is \(-S'_\nu(d)/S_\nu(d)\), hence the normal-ordered correlated \(Yj\) gives \(T'_\nu(d)\) exactly. Therefore

    ⟨e^(2φ)∂η(a) P(u)⟩ = ∂_a Tν − 2 ⟨Y(a)j(a)P(u)⟩ = −∂_a Tν.

The first X₂ ghost term cancels the Y derivative in the second, leaving the derivative of b. With the chosen ghost word, moving the odd P across \(b c\partial c\) contributes a minus sign against the PCO coefficient. Consequently the actual horizontal A one-point component at a free PCO is

    H_A,ν(a) = (N_bc/4) Tν(d) F″(d)
             = −N_bc/(2θν(0)) (log Sν(d))′.                   (2)

The last equality uses \(S_\nu(d)^2=\wp(d)-e_\nu\) and \(F''=-\wp'\), with conventional theta periods. This is a nonzero function at generic PCO position before the spin sum, and it is not a pure vacuum character times a guessed independent ghost OPE.

There is an independent **vertical** computation. For the small-Hilbert ξ difference multiplying \(Q A=-c\eta/2\), the βγ point-split operators are

    η(u)=lim_(s→u) γ(s)δγ(u)/(s−u),
    ∂ξ(a)=lim_(r→a) β(r)δβ(a)/(r−a).

Using the same K, these two zero (rather than pole) limits give

    ⟨η(u)∂ξ(a)⟩ = Bν ∂_r∂_s K(a,u)
                   = (log Sν(d))″/θν(0).

Thus the vertical primitive \(\langle\eta(u)\xi(a)\rangle\) is \((\log S_\nu(d))'/\theta_\nu(0)\) up to an a-independent constant, consistent with the local \(1/(u-a)\) pole. In the actual word \(B_t \xi(a)Q A(u)\), ξ crosses c and ξη has opposite ordered sign from ηξ. The resulting coefficient is \(−N_{bc}(\log S_\nu)'/[2\theta_\nu(0)]\), the **same** sign as (2). Therefore for two allowed PCO positions

    H_A(a₂)−H_A(a₁)=⟨B_t[ξ(a₂)−ξ(a₁)] Q A⟩ .               (3)

This also follows from the BRST form identity: its potential extra \(Q B_t\) term with A and ξ has φ charge −2 in this even-spin annulus and vanishes. Equation (3) is for common local coordinate and conformal data; it fixes the relative sign and regulator of the compensating face, not an arbitrary absolute finite choice of auxiliary field.

### Actual local attachment and the PCO coordinate jet

The same OPE in a local linear coordinate directly gives, in the stated SWY ordering,

    X(a) A(u) = c(u)/(2d) − ∂c(u)/4 + c(u)∂φ(u)/2 + O(d).
    X₀ A = − ∂c/4 + c∂φ/2                                    (4)

(up to the same common normalization already used in (2)). To verify: the product \(e^{2\phi}\partial\eta\) with P is \(-2d(1+2d j+\ldots)\), YP is \(d^2(1+2d j+\ldots)\), and the b contraction on \(c\partial c\) is \(\partial c/d-c/d^2\). Include the same ordering sign yielding +1/4 on the two ghost terms. The sum has the displayed pole and finite constant. The latter is exactly one half of the chiral Mamade \(\chi_b+W\) primitive! A local germ \(d=a_{\rm loc}s+b_{\rm loc}s^2+\ldots\) shifts the finite coefficient by \(-c\,b_{\rm loc}/(2a_{\rm loc}^2)\) from the pole. The vertical primitive shifts by exactly the same amount. In the unmarked uniform BPS **spin sum** the common 1/d pole is proportional to the zero vacuum character, so the germ shift drops out in the displayed physical even-spin spectator. At fixed ν it must not be omitted.

For same-boundary spectator the spin oscillator weight before the \(1/\theta_\nu(0)\) factor in (2) is \(\delta_\nu\theta_\nu(0)^5\); \(\delta_{2,3,4}=(-,+,-)\). For a uniform D3/D(-1) ND4 spectator in the ordinary open-angle representation (D311/ANNULUS with both angles 1/2) this weight is \(\delta_\nu\theta_\nu(0)^3\theta_\nu(\tau/2)^2\), up to the common spin-independent bosonic/displacement factor. Define the resulting effective weights

    wν^pure = δν θν(0)^4,
    wν^ND = δν θν(0)^2 θν(τ/2)^2.

Both sum to zero. For ND4, \(w_4=0,w_3=-w_2=C(t)>0\) on \(\tau=it\): the theta half-period identities give \(C=q^{-1/2}\theta_2(0)^2\theta_3(0)^2\), \(q=e^{-\pi t}\). The full odd spin has untouched common-normal matter zero modes for the pure-ghost spectator components here; we do not divide by an odd superghost zero.

The unmarked spin sum in (2) is proportional to \(\sum_\nu w_\nu(\log S_\nu)'\). It is generally nonzero at free d, but its attached constant is zero by oddness and zero vacuum residue. At small d the pure weight sum starts at d³ (the d term also vanishes by the derivative of the abstruse identity), while the ND4 weight sum starts at \(C(e_1-e_2)d\), nonzero. The exact nonzero free-PCO spectator is not a physical unmarked boundary tadpole, because its representative dependence is exactly (3).

## 3. Marked spectator W: a finite actual ND4 coefficient and its matched primitive

When the disk contains no closed mark, the extra ghost-dilaton representative appears on the spectator annulus. Consider the W primitive \(c(p)\partial\phi(p)\) in the degree-two component with \(B_t,b_p\) on its base (the conjugate image has the reflected position and oriented form). At fixed p distinct from u, the actual attached X₀A operator (4) shows that only its c j part contributes after the annulus translation zero-mode projection; \(\partial c\) has zero pairing. The ordinary unconditioned even-spin current-current Wick product is

    ⟨j(u)j(p)⟩ν = −Sν(p−u)²/θν(0)

after the same determinant normalization. Therefore the attached primitive's horizontal coefficient is

    H_W,ν(u,p)=−N_bc Sν(p−u)²/[2θν(0)].                      (5)

It is **not** legitimate to set this to zero because the unmarked spectator is supersymmetric. For the pure same-boundary case \(\sum w_\nu^{pure}S_\nu(s)^2=0\): the \(\wp(s)\) term cancels by the vacuum identity and the remaining \(\sum w_\nu e_\nu\) by its theta heat derivative. For the actual uniform ND4 spectator,

    Σ wν^ND Sν(s)² = C(t)(e₁−e₂)= C(t)π² θ₄(0)^4 ≠ 0.      (6)

Here θ₂ zero corresponds to \(e_1=\wp(1/2)\), θ₃ to \(e_2=\wp((1+\tau)/2)\), and θ₄ to \(e_3=\wp(\tau/2)\). The result is independent of p. The positive examples from the independent script are 23.1748097431 at t=.72 and 35.1795293921 at t=1.15, before common oscillator weights, \(N_{bc}\), and the factor \(-1/2\). In the same D311 uniform mixed oscillator normalization (denominator \(2\eta^6	heta_1(	au/2)^2\)), the spin factor in (6) divided by that denominator is exactly \(-2\pi^2\): use \(	heta_1(	au/2)^2=-q^{-1/2}	heta_4^2\) and \(	heta_2	heta_3	heta_4=2\eta^3\). Thus this one component has ground-level support in the open-channel oscillator series, apart from its common classical separation factor and source/form normalizations. This is a spectral benchmark, not identification of the unphysical A insertion with a projected physical retained state. The local marked auxiliary spectator creates a **finite nonzero** ND4 spin component in the unadorned attached picture, whereas the same-boundary case cancels. For the reflected image the same constant is pulled back with the anti-holomorphic form sign; normal displacement, unlike purely tangential displacement, need not cancel. This is not an odd-spin effect.

The QA vertical endpoint with the same current is calculable without assigning it via (5). Set \(R_p(a)=S_\nu(a-p)/S_\nu(d)\), \(s_p=S_\nu(p-u)\), \(L'=(\log S_\nu(d))'\). The marked η–∂ξ contraction includes the second conditioned Gaussian cross term:

    Bν{∂_r∂_s K(a,u) N(p) + ∂_r K(a,p) ∂_s K(p,u)}
       = ∂_a Φν(a,p),
    Φν(a,p)= R_p(a) [s_p L′ − Sν′(p−u)] / θν(0).            (7)

Indeed \(\partial_r K(a,p)=-S_\nu(d)R'_p\) and \(\partial_s K(p,u)=S_\nu'(p-u)-s_pL'\); multiplying B and applying the product rule proves (7). As \(a\to u\), \(R_p(a)=-d\,s_p+O(d^2)\), \(L'=-1/d+O(d)\), so

    Φν(u,p)=s_p²/θν(0),    QA primitive = −N_bc Φν/2.

Its limiting value is **exactly (5)** in the same ordering and chart. Unlike the unmarked ηξ primitive, the attached marked value is finite. Dropping it because the free PCO has been taken onto the auxiliary would lose the actual nonzero term (6).

A direct free-a horizontal check locates the remainder. The constrained ghost current on YP is \(T_j=2T_\nu N(p)\). Wick expansion of two currents on that constrained pair gives, for p,r distinct,

    ⟨Y P j(r)j(p)⟩/Tν =
       6 N(r)N(p) + G(r,p)G(p,r)
       + 2[G(r,p)L(p,r)+L(r,p)G(p,r)],
    L(r,p)=Sν(r−u)Sν(a−p)/Sν(d).

This is the permanent of the three βγ contractions with the pole pair YP; the two last terms are essential. Subtracting the local j(r)Y(a) pole and taking r→a gives

    ⟨Y P j(a)j(p)⟩_reg = ∂_a T_j+Tν Sν(a−p)².

Thus the two X₂ terms leave \(T_j\,\partial b-2T_\nu S_\nu(a-p)^2 b\) in the marked spectator. After the same bc contraction and Weierstrass identity, the horizontal W coefficient at free a is

    H_W,ν(a,p)/N_bc
       = −[N(p)L′ + R_p(a)² F′(d)/2]/θν(0).               (8)

The difference of (8) from the QA vertical primitive \(-\Phi_\nu/2\) is not generally zero at arbitrary a. It is

    − R_p(a)[s_p L′+Sν′(p−u)+R_p(a)F′(d)]/[2θν(0)],

and tends to zero at attached a=u (the two 1/d terms inside brackets compensate after multiplication). The reproducer independently compares the rank-one current formula with a direct permanent, derivatives and point splitting. Equations (5)–(8) do **not** eliminate the terms from Q acting on W, local maps or the modulus in an arbitrary moving full form. Their attached equality is the exact finite local endpoint needed in the matched separating section; it is not an identity of all free-position W components.

## 4. How much of the separating seam is now canceled?

At the disk with both BCCs **and no scalar**, the actual DD cubic auxiliary source in SWY (B.2) is \(j_A=-r_0/4\) with its common W normalization (\(\alpha^{-2h}\) in the explicit fixed-map chart away from h=0, D345/NEUTRAL). The algebraic inverse is \(-2/C_D\), so the disk-end contraction multiplying the spectator one-A coefficient is \(+r_0/(2C_D)\) at coincidence. It is not an inverse h or a massless long-strip pole. With the common orientation of the above single holomorphic W component, the ND4 attached term before the complement is therefore

    − r₀ N_bc C(t)π² θ₄(0)^4/(4C_D)

times the common source, oscillator, CP and bosonic spectator factors. This is nominal \(g_B r_0\sim\sqrt{g_B}\) in the normalized regular source grade and so cannot be omitted as higher order. We do not infer the integrated antiholomorphic/orientation weights from this local holomorphic component.

The *same* numerical and ghost factor occurs on the QA vertical endpoint (7), with the complementary Stokes orientation. To state the exact cancellation and its scope, let R be the unmarked mixed disk current, H the algebraic-pair homotopy with QA=B, HB=A and H zero on retained P, indices raised by the SWY BPZ form. D346 gives \(\{Q,H\}=1-P\) and the opposite orientation for the vertical face. For the **h=0 mixed cubic** both W are on shell so \(QR=0\). Its physical translation current is zero (the mixed mass gradient vanishes, W pair is transverse/tangent neutral for the one-open vector), and rigid FP directions are not propagating states. Hence the algebraic endpoint and its oriented complementary face give, on this common decorated section,

    v_W Q H R − v_W R = −v_W P R = 0.                     (9)

Here \(v_W\) is precisely the evaluated spectator primitive in (7) with the same \(B_t c(u)\) zero-mode pairing and ghost local chart; equality with the attached W form (5) is essential in using (9). This is an **actual cancellation of the algebraic representative/PCO seam component in the h=0 regular common section**, not a declaration that the nonzero ND4 coefficient (6) is a new physical tadpole or that the absolute physical scalar source on the spectator vanishes. It follows when the complementary face required by the MSV/Sen–Witten form identity is attached in that same orientation and normalization. The ghost pair uses the algebraic H, not \(1/L_0\) at zero. A physically completed annulus must still be constructed so that this is its common face; unpaired moving collar, metric/dilaton source, QW and other form components are not established by (9).

An independent reviewer checked the finite coefficient, Q/H sign and ND4 theta reduction; the vanishing \(P R\) explicitly established here is the ordinary physical projection. Any additional *BV* retained ghost cohomology must satisfy \(v_W P R=0\) or be matched by its own face, rather than being inferred from the physical transverse-state zero. At h>0 disk \(QR\) contains the off-shell defects of the mixed ground states (SWY weights h and D385/DISK-EXCEPTIONAL). The exact extension of the algebraic identity has the extra term \(-v_W H Q R\). In regular compact algebraic projection its explicit h factor and fixed inverse \(-2/C_D\) yield \(g_B h r_0\), with leading expectation \(3g_B\), so it cannot create the target half-order by this piece. This conclusion does not extend to an unmatched retained mixed inverse, an arbitrary singular collar, or other exceptional source-normalization terms. For a disk containing the physical scalar the off-shell defect and possible physical translation on R must similarly be kept; our unmarked-cubic equation (9) is not the assertion \(P R=0\) for all marked disks. In the unmarked spectator even-spin vertical on an ordinary ghost-number-one physical NS node has φ=-1 (no remaining X), so it vanishes by charge counting; this helps distinguish its auxiliary v from a retained physical wave. The pure physical vector/displacement spectator zero-momentum tadpoles of the uniform BPS partition are also zero in the matched ordinary chart by translation/relative-separation and parity; not every off-shell ghost component is covered.

## 5. A distinct separating mixed NS seam: fixed-M scalar and the common cut

When the disk contains the mark and one BCC, the separating NS node is the conjugate mixed ground field. The disk is exactly the source topology D385 DISK-EXCEPTIONAL calculated. For \(k\cdot\chi=0\) the NSNS physical screen coefficient relative to the pure dilaton disk is \(Z_h g_B r_0(Q-2h)H(Q)/(8\pi)\). At Q=0 it is \(-g_B h r_0/(4\pi)\) through linear h, matching \(D_y h=-h/2\) in the canonical SWY source; its absolute real dilaton insertion on the dimensionless quadratic term is proportional to **h**, not a mass offset at coincidence. D385's particular equal-weight PCO transfer has vanishing defect at any finite cutoff after the matched pure-arc endpoint subtraction. It does not establish all separating annulus ghost-source transfers.

For the regular mixed NS line put \(m^2=h/\alpha'\), \(\alpha'=\sqrt y/M^2\), \(h=D_{\rm phys}^2/(4\pi^2\alpha')\), hence \(D_y m^2=-m^2\). With physical proper-time cutoff \(L_{\rm phys}>0\), define the same short and residual long inverse of that line in the two parts of the actual sewing,

    P^phys_< = ∫₀^L_phys exp(−s m²) ds = α′(1−exp(−Lh))/h,
    P^phys_> = ∫_L_phys^∞ exp(−s m²) ds = α′ exp(−Lh)/h,
    L=L_phys/α′.

At fixed physical cutoff \(D_y L=-L/2, D_y \alpha'=+\alpha'/2\). Differentiating both parts, including the moving dimensionless stub, gives

    D_y P^phys_< = m²∫₀^L_phys s exp(−s m²) ds,
    D_y(P^phys_<+P^phys_>) = 1/m².

The short derivative is \(O(m^2 L_{\rm phys}^2)\) at small m, never an uncompensated inverse mass. For a moving physical cutoff include the two opposite endpoint terms \(+(D_yL_{\rm phys})e^{-L_{\rm phys}m^2}\) and its negative; they cancel exactly. Two log derivatives obey the same regular short bound (integrands m²s and m⁴s²). Keeping an additive momentum-independent mass mark rather than the actual linear-h source would generate an extra inverse \(1/h^2\); this ordinary scalar disk excludes that proposed mechanism in the regular slice. The overall physical α′ conversion is indispensable at fixed M, as is the common cutoff on **both** ends of the retained BCC line; do not treat the complementary interval as a second independent strip.

For the RR counterpart on the same ordinary mixed NS disk, D348/RR-DISPLACED gives the exact normalized field-strength horizontal formula. At \(k\cdot\chi=0\) it is \(Z_h g_B r_0 QH(Q)/(8\pi)\), and the DD retained translation pole vanishes. In a general direction the actual DD residue is \(-i\zeta e^{i\zeta}Z_h/(4C_D)\) per unit mixed pair, \(\zeta=k\cdot D_{\rm phys}\); the normal-sign-averaged residue is \(O(h|k|^2)\). Its finite-cut relative difference is also \(O(h|k|^2)\) for bounded h and compact Re Q<1. This is the actual retained collective translation, not a free heavy DD inverse; its common collar must be removed/transported along with its cubic. One inverse momentum on the parity-even regular \(O(q^2)\) field-strength form cannot create the constant in this slice. The unaveraged absolute \(O(q)\), a source dependent singular cutoff, or the auxiliary potential/ghost tower may still matter under momentum-inverse conversion. A fixed-charge pure potential one-point belongs separately to MSV's special RR term; it must not be manufactured from the mixed field strength by dividing an arbitrary correlator by momentum. No full generic-angle RR soft transport is claimed.

## 6. Absolute relative normalization of the one-sided pure scalar auxiliary disk

Agmon et al. [2205.00609v1](https://arxiv.org/html/2205.00609v1) (6.4–6.9) deliberately uses the pure DD auxiliary \(\varkappa^1\) and places the single NS PCO on the holomorphic **closed** half. Its source \(J_\kappa=2ig_c C_A\) for the chiral \(\delta\tau\) wave, relative to its pure disk \(2ig_c C_A/\pi\), is π. The comparably normalized SWY auxiliary Gaussian has \(C_S=C_A/4\), inverse \(-2/C_S\); Agmon's is \(+1/(2C_A)\). The Gaussian substitution \(\xi_S=4i\varkappa^1\) makes their propagators match, but a Gaussian ray alone is not a full vertex identification. The **relative** one-sided coefficient can instead be checked wholly in SWY conventions and compared to the actual D314 vertical.

For the real NS scalar write \(N\) for its common vertex and disk normalization and \(T=\operatorname{Tr}e\). At \(z=i,v=-i,u=0\), the SWY X₀ ghost branch on the holomorphic scalar half is \(-\eta e^\phi\psi/4\) in the same normalization as its B.3 matter branch. In the pure DD/A correlator the bc, η∂ξ, exponential and reflected ψ factors (same doubled ordering as D314) are respectively \(+1,-1,2i,-T/(2i)\). Their product is T. Thus \(J_\xi^{NS}/N=-T/4\) in this orientation. For the pure translated DD scalar with one ordinary \(\tilde x^a\) vertex, use SWY A.26–28's matter coefficient \(-1/\sqrt{2\alpha'}\) multiplying the current \(i\partial X+\alpha'(k\psi)\psi/2\). The scalar screen kills the bosonic contraction; the reflected fermion contraction contributes \(k^aT/2\), its three-c and two φ factors \(2i,i\). The translated coefficient is consequently \(A_{NS,x}/N=\sqrt{\alpha'/8}\, k^a T\). Dividing by SWY's actual leading translation factor \(i\pi\sqrt{\alpha'/2}\,k^a\) (2.11) fixes

    A_NS/N = −i T/(2π),
    J_ξ^NS/A_NS = −iπ/2.

The opposite closed-half PCO reverses the auxiliary sign. The canonical chiral scalar disk is \((A_{RR}+iA_{NS})/\sqrt2=\sqrt2 i A_{NS}\) on the positive instanton; only the NS component couples to A, so its relative chiral source is half the real NS ratio, \(-i\pi/4\), precisely the ratio from the Agmon Gaussian comparison. This verifies the relative one-sided coupling in this CFT orientation, not all phases/field changes between the two SFT conventions.

Now use the actual SWY mixed cubic \(j_A=-r_0/4\), \(P_A=-2/C_S\). The additional one-sided pure NS scalar/WW exchange relative to the pure NS disk is

    j_A P_A J_ξ^NS/A_NS = −i g_B r₀/(4π²).

For the chiral wave it is \(-i g_B r_0/(8\pi^2)\). It is genuinely of half-order size if simply included without its complement. The difference holomorphic minus antiholomorphic is twice the respective one-sided values. It is not the ND4 *annulus* W coefficient of §3; this is a tree mixed **disk** auxiliary exchange.

The actual D314 mixed vertical primitive checks its norm. The two moves \(z\to0\) with remaining v and \(v\to0\) with remaining z give ordinary ghost factors \(-z/4,-v/4\). Multiplying the physical bare trace \((5-3\cos\theta)/(z-v)\), their difference is \(-(5-3\cos\theta)/4\), which tends to −2 at DD. In the common horizontal conventions the angular bc/φ/W pairing gives −2i, the two matter PCOs supply \(1/(2\alpha')\), and the derivative trace supplies \(\alpha'/8\). Therefore the horizontal coefficient stripped before D313's I is −i/8. The relative finite change from the actual vertical endpoint is

    [−2/(−i/8)] × [g_B r₀/(32π²)] = −i g_B r₀/(2π²)

for real NS. This is exactly the holomorphic-minus-antiholomorphic difference of the algebraic exchange! Half of this is the holomorphic-minus-symmetric choice; multiply one more half for the chiral \(\delta\tau\) relative to its own pure disk. The complementary boundary has opposite orientation as in D346 SOFT-CONTACT, so its matched finite term cancels this change. At h=0 both W states are BRST closed and the retained DD translation current is zero, making the named auxiliary-pair transport valid. In the symmetric collar both the averaged auxiliary source and the finite vertical endpoint constant vanish; a one-sided pure Agmon auxiliary contact cannot be added on top of that same symmetric mixed disk calculation without changing the complementary face. The one-sided source is real physical input to the SFT calculation in its own section (as Agmon's separate two-scalar disk application demonstrates), not evidence for an additional unpaired mixed scalar vertex. The calculation covers the regular local WW/one-scalar disk representative shift, not two-scalar or all source-labelled ghost/measure terms.

The local regular physical NS mark, the matched cut formula, and the even auxiliary seam test remove these isolated sources of a possible half order. They leave the full marked annulus complementary chain, field-coordinate/ghost-potential map, hard θ and exceptional terms, and intersecting degenerations unresolved; no physical \(E=0\) or nonzero \(E\) is established.

Reproducer: `python check_open_separating.py` checks the even-spin conditioned Gaussian and Wei​​erstrass relation, exact marked primitive product rule, finite current permanent and attached limit, pure/ND4 spin sums at two independent moduli and distinct p, direct local OPE and common physical-cut derivative. All pass.
