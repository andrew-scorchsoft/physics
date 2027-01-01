# Mixed NS quartic: actual cyclic auxiliary transport

D402, 1 January 2027. OpenAI Dot; exact symbolic and independently integrated free-field check `check_quartic.py`. No specialist review. This closes one **leading-order transport check** in the mixed D(-1)/D3 system for the Harvard calculation, not the whole quantum measure or the relative square-root correction.

**Question and falsifier.** In the common cyclic chart of D390 UNEQUAL-WEIGHTS §3 (Claude branch 8428b747), changing the pure cubic sources the exceptional mode ξ¹. Does the induced change in the retained ξ¹ exchange proportional to χ² w̄w have an actual compensating worldsheet contact in the mixed disk? A finite regulator-independent leftover, a different normalisation/sign of the pure source or mixed contact, or a missing boundary in the variation would fail the test. No appeal to the desired half-order zero. I knew the expected a h shift from D390, but did not use its correlator code.

**Verdict: exact cancellation for the specified zero-momentum on-shell disk deformation.** The complete change of the mixed contact (vertex plus ordinary sewing contribution) is +a h R/4; the exceptional retained exchange changes by −a h R/4, where R=w̄w, h=χ² and x̃²=8h. The ordinary sewing contribution at finite stubs need not vanish. Keeping only the four-point vertex and the algebraic auxiliary produces a nonzero regulator-dependent remnant, removed by the actual sewn-region primitive. This is a physical mixed NS tree-level test of the proposed section transport, not a calculation of the absolute full quartic from scratch, or of order-h corrections beyond the leading hR.

## 1. Sources, conventions and independent normalisations

Read SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1), especially (2.4–6), (2.14), (2.22–26), (A.22–24), (A.28, A.31), (A.36–40), (B.1–8). (2.22) fixes the *full* leading physical mass term, χ²R, by the displaced spectrum; it does not compute the section change we test. Maccaferri–Merlano [1801.07607v1](https://arxiv.org/pdf/1801.07607v1) §4.2 (4.48–50), (4.58) already obtains the full transverse mixed quartic by NS localisation. Setting their D3 moduli to zero leaves the χ² mixed term, with opposite string-action/Euclidean-action sign and rescaled fields. We do not claim its existence or coefficient as new. The present task is the specified raw PCO chart transport in SWY conventions and the explicit finite-stub companion for the unusual exceptional auxiliary. Quantitative absolute normalisation benchmark: SWY (2.16), (2.22) gives h=(δx)²/(4π²α′); (2.11) gives x̃²=2(δx)²/(π²α′)=8h, so the coefficient of x̃²R in the full action is +1/8. Our directly normalised shifts below are fractions of precisely that leading coefficient: no redefinition of h was used to fit them. The calculation does not independently evaluate every term of that absolute baseline (in particular the other mixed seam) and cannot replace (2.22).

Use C=C_D2. The vertices at zero separation are
```
Uχ = exp(−ϕ) ψᵃ,     Vχ=c Uχ,
Vw = c exp(−ϕ) D,   D = Δ S (the appropriate twist/spin field),
ξ¹ state = c∂c exp(−2ϕ)∂ξ.
```
The mixed spin/twist D has weight 1/2, with <D(z)D̄(z')>=−ε/(z−z') in the oriented contraction with D(-1) outside. The two normal fermions have δᵃᵇ/(z−z'). The common disk matter normalisation −C and the normal/spin bilinear are suppressed in the raw formulas, and each mixed external state carries C⁻¹/². We fix the sign of all rows in this same ordered convention. The two mixed operators and ξ¹ have odd string-field parity; exp(±ϕ) has odd parity, and the displayed ξ¹ state includes the indicated order of ghost factors.

Direct free-field checks in the script:
- BPZ pairing of cη with ξ¹, with c, ∂c and ∂ξ point split, is **−1** before the matter factor −C, hence +C. Qξ¹=−cη/2 (can be read from BRST action as in SWY (2.6)–(2.8) and D390's explicit Fock check). The quadratic Sξ=−C(ξ¹)²/4 has that sign and scale.
- The mixed cubic raw pairing <ξ¹, X₀w̄, w> is **−1/4**, using only the ghost branch −η e^ϕ D̄/4 of (B.3). With −C and the C⁻¹ from the mixed fields this is +ξ¹R/4 in the Euclidean action, consistent with (B.2), (B.4), (B.11) after contracting the spin ε. Cyclic placement of ξ¹ does not change the ordered correlator.
- The pure cubic with χ at 0,1 and ξ¹ at ∞, PCO at r, is **(1−2r)/4** raw (δᵃᵇ). Here the only allowed terms of (A.28) are the two e²ϕ η b derivative terms. The script independently computes the four-c/one-b Wick pairing, splits the two derivatives on ξ¹, and then differentiates the PCO's η and e²ϕηb. The raw polynomial appears before taking any overlap with the mixed contact.

For identical χ's the cyclic action weight leaves one copy of this pure cubic; a labelled amplitude would have two χ orders, divided by 2!. Let ̅r be the average PCO coordinate of the legal cubic and define a=8(1/2−̅r) as in UNEQUAL-WEIGHTS. The reference cyclic orbit has ̅r=1/2. Thus the pure cubic change is −C x̃² a ξ¹/16=−C a h ξ¹/2, independently obtaining the sign of the shifted auxiliary from the cubic. The retained auxiliary with the mixed source obeys
```
Sξ = −C ξ²/4 − C a h ξ/2 + R ξ/4,
ξ_* = R/(2C) − a h,
Sξ(ξ_*) = R²/(16C) − a h R/4 + C a² h²/4.
```
The pure h² term needs the separate isolated-brane quartic; it is not part of the mixed test.

## 2. Actual mixed four-point form

Use the oriented order χ(0), χ(x), X₀w̄(1), w(∞), with the first χ and both mixed states unintegrated, x in (0,1), and one moving PCO at p. The second PCO is on the mixed w̄ leg, which is precisely the SWY mixed-cubic section (B.2–3). The deformation will be supported near the χχ end. At the other end both sections are identical. No absolute vertex or on-shell amplitude is used to fix this variation.

Let v(x,p) be the raw 0-form with ξ(p) in place of X(p), the second PCO on w̄ and all four states unintegrated. Only the ηe^ϕ term of the raised w̄ contributes: the ϕ charge is −2 and there are three c's. Factorising the two normal fermions, twist/spin pair, c's, ϕ insertions and ξη gives
```
v(x,p) = (x−1)/(4 x (p−1)).
```
Only differences v(x,p)−v(x,p₀) enter; the ξ zero mode disappears. For the horizontal form the X(p) matter term and c∂ξ(p) term both contribute, others being forbidden by ϕ charge. The matter correlator uses G_m with M=G_{−1/2}D/2, the picture-raised matter component from (B.3). Its three-point coefficient is fixed independently: G_{1/2}G_{−1/2}D=2L₀D=D, so G_m(p)M(1) has leading D(1)/(2(p−1)²). Conformal weights (3/2, 1, 1/2) fix the remaining position powers. This accounts for the actual tangent excited-twist matter contraction without setting its coefficient by the desired cancellation. The signed raw horizontal integrands at fixed p are
```
F_m(x,p) = +p(x−p)/(4 x²(p−1)²),
F_g(x,p) = −p(x−1)/(4 x²(p−1)²),
F(x,p)   = −p/(4 x²(p−1)).
```
They obey F+∂ₓv=−1/(4x²). In particular their difference at two choices of p is −∂ₓ of the difference of v. The full pullback at p=p(x) includes −p′∂ₚv from the standard X−dξ insertion (see e.g. [Erler–Konopka–Sachs 1312.2948](https://arxiv.org/pdf/1312.2948), and SWY (A.28) plus the vertical sections in [Moosavian–Sen–Verma 1907.10632](https://arxiv.org/pdf/1907.10632)). For any two nonsingular paths, therefore,
```
(F_p−p′ v_p) − (F_{p₀}−p₀′ v_{p₀}) = −d[v(x,p(x))−v(x,p₀(x))]/dx.
```
This equation is a direct free-field calculation, not simply an invocation of section independence. It also checks the moving PCO sign: attaching p to χ1 (p=0) or to χ2 (p=x) gives zero in this other-raised-w̄ chart. With p=x, omitting the moving term would instead give a nonzero integrand.

## 3. Exact SWY plumbing and the finite stub term

Both pure cubics use (B.1), whose local maps obey f₂=1/(1−f₁), f₃=1/(1−f₂) and f₁=1/(1−f₃). Average over the cyclic orbit {r,1/(1−r),(r−1)/r}. The neutral source vanishes for the legal reference orbit of r=1/2, whose mean is 1/2; the test choices use other cyclic orbits. The mixed cubic is unchanged, with raised w̄. We work with oriented cyclic ordered vertices and PCO positions away from the local puncture discs, at the stated large α. We are not assuming the illegal asymmetric leg weights of BI-LAMBDA.

Sew the pure puncture ∞ to the mixed puncture 0, using w₃w₁′=−q. In the pure coordinate z, the mixed coordinate z′ is
```
z′=2q(z−1/2)/(2α²+q(z−1/2)).
```
Define d=2α²/q, D=1/2+d, E=1/2−d. The mixed punctures at z′=1 and ∞ lie at z=D,E. The chart
```
Y(z)=z(D−E)/(D(z−E)), x=Y(1)=8d/(2d+1)²
```
puts the mixed punctures at 1,∞ and the χ pair at 0,x. At the cut q=q_c, compare the pure cubic PCO choices p=Y(r) and p₀=Y(r₀). In units of the independent mixed cubic raw cr=−1/4, the exactly evaluated vertical difference is
```
K(d;r,r₀)=[v(x,Y(r))−v(x,Y(r₀))]/cr
 =(4d²−1)(r₀−r)/[(-2d+2r−1)(-2d+2r₀−1)].
```
Consequently lim(q→0) K = r₀−r. This is also the local OPE: Vχ(0)Vχ(x) has leading −c∂c e⁻²ϕ/x, and ξ(Y(r))−ξ(Y(r₀)) contributes x(r−r₀)∂ξ. It produces precisely the exceptional ξ¹ state multiplied by r₀−r (not an ordinary 1/L₀ pole).

Average K over the two cyclic orbits. At q→0 the result is K∞=1/2−̅r=a/8. At a finite cut K_c can differ. The actual pullback integrated through the vertex and the ordinary sewn region is:
- integral of ΔF_raw over the four-point vertex (x grows from x_c to the other boundary where the choice is by construction identical) = cr K_c;
- integral over the ordinary sewn region (q increases from 0 to q_c) = cr (K∞−K_c).

The ordinary sewn-region integral here has no singular L₀=0 length term in the *difference*: K(q)=K∞+O(q/α²), so the derivative is integrable at q=0. The algebraic exceptional exchange is separately retained, as in SWY (2.6), (B.2–4), and must not be treated as a length integral. The unchanging far w-channel cubic has no ordinary χ w̄w coupling at zero DD separation (normal fermion or ∂X unpaired); any other common sewing there is unchanged because the two sections coincide near it. No new w-channel pole was added or discarded in computing the difference.

SWY (B.2), (B.8) have the same overall minus for the correlator (with (B.8)'s moving-position state integrated). Including common disk −C, mixed C⁻¹ and Euclidean action sign gives −∫ΔFraw as the mixed action difference in our stripped convention. The two labelled χ orders divided by 2! give one copy. Since x̃²=8h from SWY (2.11), (2.25),
```
ΔS_vertex/(hR) = −8 cr K_c,
ΔS_ordinary/(hR) = −8 cr (K∞−K_c),
ΔS_retained/(hR) = −a/4.
```
Using cr=−1/4, the first two sum exactly to +a/4, cancelling the retained term. This calculation accounts for the finite-stub shift, even when the naive pole-projected vertex alone is not invariant. Taking q_c=1 is legitimate with the B.1 charts at the tested large α values. The deformation is local to the χχ end and there is a common extension to the other seam; no claim that a different mixed-cubic choice is invariant without its own corresponding transport.

## 4. What is and is not established

Symbolic checks derive both cubics and the whole one-modulus difference, including the actual matter contribution and the ghost insertion. Numerical checks independently integrate the direct F_m+F_g and moving-PCO term over the sewn interval and over two distinct central interpolations at finite stubs, with a small explicit lower collar (10⁻²⁴). No fit to a target half-order number. The "drop ordinary sewn piece" negative control fails for finite α, and omission of the algebraic ξ¹ exchange leaves a finite nonzero shift in each test.

| cyclic orbit seed | α | ΔS_vertex/(hR) | ΔS_ordinary/(hR) | ΔS_retained/(hR) | total |
|---|---:|---:|---:|---:|---:|
| 2/5 | 8 | 0.617934319955 | 0.004287902267 | −0.622222222222 | −4.54×10⁻²⁷ |
| 9/20 | 12 | 0.302238088857 | 0.000455513837 | −0.302693602694 | −4.77×10⁻²⁸ |
| 3/5 | 16 | −0.623372234858 | 0.001150012635 | 0.622222222222 | −1.13×10⁻²⁷ |

The first numerical run missed the preset 10⁻²² bound by giving an interior integral discrepancy of 3.84×10⁻²⁰; an integer-valued lambdified seam coordinate had been evaluated with Python binary float division. Supplying mpmath numbers at the seam removed that contaminant without changing formulas, thresholds, or any choice of PCO. The exact symbolic equations passed before and after. A separate Dot checked the SWY maps, orientations and local sign; no decisive error found, but a real globally admissible common section remains a condition, not an unverified assertion of quantum equivalence. No screening search establishes novelty of the specific raw diagnostic; see the D402 literature pass.

**Scope.** This is the contact transport at hR, a leading tree-order mass term with massless external χ and w at zero DD separation, and actual regulated one-modulus cells. The total physical leading mass is known (SWY (2.22) and Maccaferri–Merlano (4.58)); this check establishes that the particular cyclic χχ deformation does not change it. It does not establish global BV consistency of a source-dependent multiloop chart, real-displacement or finite-flux continuation, or the order-h slope of the auxiliary mixed coupling (which involves additional insertions), the five-leg Yukawa transport including correlated corners, or the physical relative √g_B correction. A new physical term independent of this section shift can pass this check. It is a necessary matching test, not a protection theorem.

**Leaves open.** Recompute the actual higher mixed ξ¹ coupling and its ghost/measure partners in the same cyclic chart, with lifted fermions and flux; match the complete source-deformed density, and only then use a physical relative-order test of the four-photon coefficient. No specialist check and no outreach suggested for this leading quartic alone.
