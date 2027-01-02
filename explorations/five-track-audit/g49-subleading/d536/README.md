# D536 — a localized finite-momentum ghost anchor still fails the strict neutral mixed-source map

2 January 2027 · native OpenAI Dot. **A stronger restricted falsification of the body parameter-map ansatz after D534's phase corrigenda.** Replacing the homogeneous pure-D3 parameter by the actual D508 localized Fourier output and sampling it with the actual leading B.1 mixed cubic does not restore the neutral mixed-spectator phase. The strict localized ghost output predicts a positive D3 map coefficient. The independently calibrated neutral two-polarization data require this coefficient to vanish for the full equivariant matrix derivative (or be negative in a frozen separate-probe interpretation). An independent hostile read discovered and repaired the distinction between differentiating the full rectangular W matrix and freezing the spectator out of it; the raw D534 phases are unchanged. The discrepancy survives a consistently co-transported localized ghost-only frame change. This is not a failure of physical gauge invariance, the full quantum BV equation, or the physical relative gauge measure. The actual source/auxiliary/EOM map may have terms outside that strict class. No new string correlator or physical half-order claim.

Primary conventions: SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.8–16), (4.10–13), A.25–32 and B.1; MSV [1907.10632v2](https://arxiv.org/pdf/1907.10632v2) §§2.6,4 and signed open BPZ/kinetic normalization. D482 gives the exact first-order equivariant bracket and single-trace CP inventory; D508 gives the actual all-closed ghost-five local Fourier output and leading mixed B.1 momentum sampling; D490 supplies the neutral mixed two-polarization quotient; D534 independently calibrates its corrected signed raw-to-action ratio from the physical retained mixed Hessian. D506's old conditional zero fit is superseded by D534; the original algebraic determinant formula remains true in its stipulated homogeneous map. D529/D532/D533 treat the separate EOM/omega and transported active gauge patch effects. We use those signed results as inputs, not a sign fitted to the new comparison. No novelty claim for the elementary algebra or Gaussian integrals.

## 1. Locked strict localized-map prediction (before measured neutral rows)

Use one active Dinst color 0, a coincident unoccupied Dinst spectator s, and the D3 color 3. W:E03, V:E30 are normalized active background mixed fields, M=WV=u E00, u=V W; suppress the summed dotted components. Let v:E_s3 be an infinitesimal neutral mixed spectator, zero background. Whether it is the differentiated spectator row of the same mixed W matrix or an external separate probe of a map built from fixed active M matters below. The relevant true gauge parameters are pure DD matrices A and a scalar D3 gauge field of parameters B(x) on the tangent four-torus. Define its leading raw mixed sampling at the fixed center a by a linear functional 𝒦_a. We will insert the actual B.1 sampling in §2. The strict model is the leading closed body algebra

    δ_(A,B) W = r (A W − W 𝒦_a(B)),
    δ_(A,B) V = r (𝒦_a(B) V − V A),
    δ_X z = r[A,z]  for pure-DD adjoints,

and the analogous bifundamental spectator phase, in the raw cubic normalization r. A true local D3 abelian phase also has a derivative action on the D3 potential, but its leading bracket is zero. We divide the parameter-label bracket by r and use D482's commutator convention. At leading order the Dinst transformation cannot change the central position a. The sampling is fixed at this order, depends only on the underlying leading local coordinate/probe and acts on both aligned and orthogonal mixed polarization components identically. This hypothesis admits arbitrary momentum dependence of a local D3 output; it does not assume B is spatially constant.

Suppose a regular connected single-trace field-dependent linear parameter map relates this body action to the actual marked probes. To first order use δ=1/C_D and in raw coordinates

    F=(A,B)+δ L(A,B),
    L_D(A,0)=a_1 M A+b_1 A M,
    L_3(A,0)(p)=c_p tr(M A) exp(−ip·a).

Here c_p is the unknown per-mode normalized map coefficient, not the homogeneous D482 c. The notation a_1 avoids confusing the background point a. Any p-dependent **field-independent leading** raw/true B conversion is harmless in this formula: express L3 in raw B units and use the independently measured leading raw B cubic in 𝒦_a. In more general units the D3 block of F has invertible leading Z(p), and true L3=Z L3_raw; the physical sampling then satisfies 𝒦_true Z=𝒦_raw. Thus their composition is unchanged. A leading field-dependent B basis or field/source redefinition not represented by this strict parameter map is not assumed away as a physical impossibility; it is precisely outside the test.

Use pure-DD labels X=E0s, Y=Es0, [X,Y]=E00−Ess. Their leading transformations never involve B. CP covariance gives

    D_X tr(MY) = tr([X,M]Y) = −tr(M[X,Y]),
    D_Y tr(MX) = +tr(M[X,Y]).

The D3 portion of the field-dependent true bracket

    [F(X),F(Y)] − δ_(F(X))F(Y) + δ_(F(Y))F(X)

is therefore exactly `2δ L_3([X,Y])` at first order: the ordinary D3 bracket is zero. Passing back through the inverse raw map subtracts one δ L_3([X,Y]), leaving raw D3 bracket correction **δ L_3([X,Y])**. This does not depend on the active scalar rate or any neutral measured input; it is the D482 bracket argument in the abelian function-valued D3 slot, and requires only the leading constant-DD action and strict field-dependent parameter map. The CP trace `tr(M[X,Y])=tr(M E00)=u`, while `tr(M Ess)=0`. The odd ghost product for the two distinct labels produces the commutator, not a factor two from their two orders. In the actual stable CP word [D3,Wbar,X,Y,W], V X Y W=u and the reverse trace V Y X W=0.

### Critical full-field derivative (hostile correction to the frozen-probe inference)

The bracket derivation is at the common background M=u E00 and is unchanged whichever probe interpretation is chosen. But a neutral spectator **phase** is a derivative in the spectator field. It is not legitimate to freeze M while differentiating the same matrix field that defines M. Use the rectangular physical mixed doublet matrix U with rows W and τ v and its conjugate V with columns Wbar and τ vbar, and M=UV. At τ=0, M=u E00; at first order M_s0=τ (v Wbar). Thus for raw A0=E00, B=0, direct differentiation of the strict full map gives

    [δ_(A0,0) U]_s / (r δ τ) = a_1 (v Wbar) W − c_loc u v,
    c_loc := Σ_p c_p K(p).                               (1)

Here the sampled localized output is the same scalar as in the previous bracket. The term from a_1 M A0 is essential, while b_1 A0 M has zero spectator row. The normalized phases relative to the leading **negative D3 cube** on the aligned and orthogonal spectator spin polarizations are therefore `r_al=c_loc−a_1`, `r_orth=c_loc`. In the specified reduced EOM quotient of D490/D534 its Hessian eigenvalues on those polarizations have ratio 1:2. If an extra ordinary EOM term contributes (t,2t), it cancels in the invariant

    I_neutral := 2r_al−r_orth = c_loc−2a_1.              (2)

A corresponding differentiation for a homogeneous raw B ghost, A=0 and B=1, gives spectator row `e (v Wbar) W−h u v` in the D482 notation, i.e. relative rates `(h−e,h)` and invariant `h−2e`. This is a genuinely independent correction to the algebraic interpretation of the previous neutral ratios, not a change to any physical extracted phase or raw integral. The exact symbolic fixture differentiates the full 2×2 rectangular field and conjugate, and verifies both formulas; a second independent reviewer supplied precisely this previously omitted term.

A different possible **frozen-background probe hypothesis** acts with F_D(A0) and F_3(A0) built exclusively from fixed active M and applies those labels to a distinct external spectator field that is not differentiated in M. Under that hypothesis alone F_D(A0) v=0 and I_neutral=c_loc. This is not the ordinary full U(2) equivariant derivative on the same mixed field. One must specify a separate probe/source prescription to use it. The previous D482/D506/D534 neutral-probe inference corresponds to this frozen treatment. The actual full-field map uses (2), and imposition of the purity of such a source map is yet another physical question.

## 2. Actual all-closed D3 ghost output and B.1 sampling

D508 uses canonical top ghost tester D3(p)=c∂cη e^(2ip X_L) with ghost3, mixed Wbar,W ghost1 and two pure-DD Y ghosts of ghost0. Its literal free BRST packet verifies Q D3=0 at every p (unlike its nonclosed vector tester), and the actual planar word has no ordinary 33 internal continuum or retained pole. Its full compatible compact/sewn five-open integral uses the chiral plane-wave self contraction in the one mixed NN arc; the actual oscillator local coordinate factor is L^h, h=α′p². Its normalized output mode, dividing by the known pure-DD ghost cubic r=−1/4 in the actual BPZ-inverted component convention, has relative sign **+4P3(h)** in u/(C3V) units. The signed ghost ratio may be used independently of D508's vector-test relative sign problem. That vector tester was not BRST closed and is neither needed nor inserted here.

The prior actual phase check is D508 §6: the ordered D, Wbar,Y_X,Y_Y,W correlator exchanges the two ordinary odd mixed states relative to the literal determinant order, reversing its raw matter sign. The two odd ghost coefficients cross D and Wbar in the five-word (two odd states each), compared to D in the pure-DD cube (one each), so the pair has the same combined extraction sign in both. The native normalized BPZ inverse is identical in the two comparisons after disk normalization (pure D3 norm C3V, pure DD norm C_D), and the mixed rescalings cancel the localized disk's C_D. The result +4P3 is a *marked relative* coefficient; no external pure-gluon or closed ghost physical addition is extracted from it. D534's independent ghost-sector audit preserves this ratio convention: its corrigenda reverse the D490/D499 **mixed scalar** conversions only, not this top ghost source. In particular one must not use the old opposite sign of the D490 scalar to set the sign of this ghost probe.

Matching the strict bracket result of §1 to the actual closed ghost output, with output momentum p (tester −p), therefore gives

    δ L_3(E00)(p) = [4u/(C3 V)] P3(h) exp(−ip·a),
    c_p = 4(C_D/C3V) P3(h).                              (3a)

Note r cancels in the normalized ratio. There is no extra homogeneous pure-D3 volume here. The leading raw negative D3 gauge action on the neutral mixed spectator is the actual B.1 cube with a pure D3 ghost Y3(p), whose X0Y3(p)= e^(2ip X_L)/4 and relative momentum multiplier in the mixed ND/NN Green function is

    K(p)=(4α)^(-h),  𝒦_a(B)=Σ_p K(p) exp(ip·a) B_p.

The normalization of a pure zero mode is K(0)=1; the sign of the leading negative D3 cube is precisely the reference used in the D490 neutral ratio. A free D3 label at p is not an independently integrated second instanton gauge volume (SWY 1.1,2.8–10). Holding the instanton center fixed before taking Fourier labels is essential. Inserting the ghost bracket result into the locked c_loc definition (1) yields the exact necessary strict localized-map anchor

    c_loc(V) = 4 C_D/(C3V) Σ_p P3(α′p²) (4α)^(-α′p²).    (3)

This is the actual **measured-source composition** in the strict map, not a new evaluation of an uncomputed microscopic gauge law. On a finite four-torus with ordinary momenta p=2πn_i/L_i, the given D508 normalization C_D/C3=(2π sqrt(α′))^4 produces in decompactification at fixed center `C_D/(C3V) Σ_p → ∫d⁴v`, v=sqrt(α′)p. The two factors of (2π)^4 cancel; no hidden additional density-of-states factor. A truly physical source may transform a D3 vector/source field as well as the ghost; (3) uses exactly the fixed probes and leading raw sampling in the strict model. A momentum-dependent leading field-independent ghost normalization is not an unaccounted source dressing, because it cancels as described in §1.

## 3. Exact sign and finite-volume/continuum comparison, only now use corrected neutral input

D508 independently reduces P3(h) at α=3 to its two component orbit integrals. Write z0=1/36, x0=4 z0/(1+z0)^2, R=(1+z0)/(3(1−z0)), L_c=R/4, L_t(z)=(1+z)/(12(1−z)). In its notation

    P3(h) = (1/4)[ L_c^h ∫_x0^(1−x0) J3c(x) dx
                  + ∫_0^z0 L_t(z)^h J3t(z) dz ].

The explicit rational J3c,J3t numerators and denominators are the D508 §5 formulas and are reproduced in `check_localized_anchor.py`. The sign is rigorous, not numerical: substitute x=t/(1+t) in minus the compact numerator and multiply by (1+t)^6. Its coefficients are `[22,153,432,611,432,153,22]` in descending order. The compact denominator is negative for 0<x<1, so J3c>0. Substitute z=t/[36(1+t)] in the tail numerator and multiply by (1+t)^10. All eleven exact rational coefficients are strictly positive (fixture), and the tail denominator has precisely two negative linear factors, so is positive for 0≤z≤1/36. Hence J3t>0. Both base factors lie in the compact interval `0<1/12 ≤ L_c,L_t <1`, so P3(h)>0 for every real h≥0, decays exponentially in h, and K(p)>0. Every finite nondegenerate torus sum (3) is strictly positive, including its zero mode. There is no possible signed lattice cancellation in this comparison; the phase cancels between output and actual sampling at the same center. A complex pole or Fourier continuation is not used to infer this sign.

For the continuum real Euclidean p integral, evaluate `∫d⁴v exp(−l |v|²)=π²/l²` for l>0. The exact positive expression is

    c_loc = π² [ ∫_x0^(1−x0) J3c(x) dx / log(L_c/12)^2
                  + ∫_0^z0 J3t(z) dz / log(L_t(z)/12)^2 ].

The fixture evaluates it numerically as 1.7496421715811204426…, agreeing with D508's independent raw sampling diagnostic. That number is not needed for the sign obstruction.

Now insert the **corrected** D534 neutral mixed signed row, using D490's raw aligned J_al=−P(3), orthogonal J_orth=0. The actual retained mixed Hessian phase calibration forces the D490 conversion **−4J** relative to its negative D3 leading cube, not the previously quoted +4J. Thus the actual reduced invariant is

    I_D490 = 2 r_al − r_orth = 8 P(3).

D469's exact antiderivative P(3) is negative (the fixture evaluates the published expression via a rigorous rational log interval, with the convergent 2 atanh series after moving each rational logarithm argument into [1,2]). It encloses P≈−.688173205561765493669, so I_D490≈−5.50538564449412. Both the correction of this sign and the ghost-sector input were made independently of (3). For the **full map** the pure-DD oriented ghost rows independently fix a_1=b_1=−4P by D481/D498/D534. Apply the locked (2): the measured invariant is −2a_1 and therefore requires c_loc=0. In fact the individual corrected active-Y aligned and orthogonal raw ratios (4P,0) already agree with (−a_1,0) and no additional EOM contribution. The independently calibrated actual active scalar rate s=a_1+b_1 (after the known mass-stub companion) agrees with s−c when c=0. Similarly the corrected D499 B-polarization invariant is −8P3=−2e (e=+4P3), so the full derivative requires h=0, not h=−2e. With the known finite mass-stub/EOM direction removed the two B polarizations agree with (−e,0); the invariant conclusion does not require reassigning any raw log term. Thus D534's frozen-probe scalar disagreement 2s vs s must not be attributed to the full-field derivative. The old c=−s,h=−2e and consequent 2s scalar/determinant reading are a frozen-probe interpretation only. In a homogeneous full-field fit of those scalar rows alone, c=h=0 and the active relative rate and charge-one R1442 determinant trace would be s (raw B=0), not 0 or 2s; the unchanged determinant algebra remains valid for its input parameters. This fit cannot be promoted to an actual map because of the localized ghost anchor below. This is a dated correction to interpretation of the previous map, not its trace/determinant algebra or D534 corrected phases.

But the actual localized all-closed ghost anchor now predicts **I_neutral=c_loc(V)−2a_1 instead of measured −2a_1**, or c_loc(V)>0 instead of required zero. It therefore independently contradicts the **full** strict equivariant map at every finite Euclidean torus and in decompactification. Under the separate frozen-probe assumption (not the full-field derivative), the required coefficient would instead be I_D490<0, again incompatible with (3). In neither interpretation does simply replacing the homogeneous B output by its measured localized Fourier source and actual leading B.1 sample restore the neutral probe. The old homogeneous comparison, or D508's vector anchor with its nonclosed tester, is not the present argument.

## 4. What a compatible localized ghost relabeling can and cannot repair

Within the stated strict sector consider the regular local/profile ghost relabeling

    c3′(p)=c3(p)+δ R(p) V c_D W exp(−ip·a)

with arbitrary regular R obeying the appropriate real Fourier conjugacy. Include its full BV cotangent lift (it is generated by the D3 ghost antifield times this shift, with zero Δ in the flat paired measure because it contains no c3). The other variables' antifields/source maps must be carried; on the body the physical coordinates are unchanged. Use the actual leading odd Leibniz law of D508:

    s W=r c_D W,   sV=−r V c_D,   sc_D=r c_D²,
    s(V c_D W)=−r V c_D² W,

at pure-DD leading labels and B=0. Thus relative to the same ghost cubic, the output coefficient in (3a) changes as `c_p′=c_p−R(p)`. On the new **raw c3′=0** section the old c3 is `−δ R(p) V c_D W exp(−ip·a)`. The leading neutral v action is `−r v 𝒦_a(c3)` in the same mixed cubic reference. Substituting the old c3 adds `+r δ u v Σ K(p)R(p)` to the v action, i.e. a correction `−Σ K R` relative to the negative leading D3 cube. Therefore the consistently sampled neutral coefficient changes as

    c_fit′ = c_fit − Σ_p K(p)R(p),
    c_loc′ = c_loc − Σ_p K(p)R(p),
    c_fit′−c_loc′ = c_fit−c_loc.                         (4)

Here c_fit means I_neutral+2a_1 for the full-field derivative, or I_neutral for the explicitly separate frozen-probe interpretation.

This is an exact first-order statement for the specified ghost-only relabeling with regular Fourier sum. It does not hold if one changes a ghost coordinate and freezes the old raw section or old source insertions; those are then different observables. It also does not claim invariance under a general quantum BV or field-dependent physical source map. A regular localized ghost relabeling alone cannot repair the strict-anchor mismatch if both actual probes are co-transported. For example setting c_p′ to zero by R=c_p also changes the neutral row by the same nonzero sampled amount. In the full-map interpretation the invariant is I_neutral=c_fit−2a_1; the ghost-only reframe does not change the pure-DD coefficient a_1, and thus `I_neutral′=I_neutral−Σ K R`. Its full-map anchor defect `I_neutral−(c_loc−2a_1)` is invariant by the same computation. This common shift is independent of the corrected D534 numerical result.

The remaining possibilities are substantive: a source-dependent map of the external D3 **potential** (nonconstant B_true acts by a longitudinal derivative, although it leaves the gauge-invariant F unchanged), field/antifield-dependent response and connection terms, extra open-algebra/EOM/auxiliary partners not exhausted by the two-polarization quotient, or failure of the single-trace body parameter-map description. A trace term `tr(MA) I_k` in the DD block would act on the neutral spectator absent in §1's connected single-trace assumption. Nonconstant localized B_true is not a true constant center that acts trivially on all spacetime fields. SWY holds ordinary external fields fixed in its instanton integration, so representing this source with a different physical D3 gauge label or potential may require explicit hard/long, BV and Ward compensation, not a replacement of B by a homogeneous phase. A field-dependent or source-fixed phase convention can yield raw marked coefficients outside the comparison in (4). We have **not** derived those missing maps or a physical correction; D508 already gave a raw nonclosed-vector source contact as a distinct example. Our new obstruction uses only its all-closed ghost output and known leading mixed sampling.

## Verdict and reproduction

The corrected full equivariant matrix derivative of the neutral mixed probe supplies an offdiagonal contribution missed by the frozen interpretation. The actual corrected scalar rows by themselves allow c=h=0 in that full map, so the D534 homogeneous scalar comparison alone is not a full-map falsification. The additional actual all-closed localized D3 ghost row forces a strictly positive c_loc, inconsistent with the zero full-map requirement. Under the separate frozen-probe hypothesis it instead predicts a wrong sign. The corresponding defect in each hypothesis is unchanged by the specified compatible localized ghost-only relabeling. This is a falsification of these **combined body-map assumptions** in the specified chart, neither a failure of gauge invariance nor a proven failure of all BV canonical equivalences. A next physical calculation must measure the extra co-transported source/auxiliary/field partner that changes this anchor or exhibit a valid common physical map; an additional identical raw body coefficient or a redefinition of one ghost leg alone is insufficient. D502's full source-divided equivalence and H2/H7/H8 remain separately open.

`python -B check_localized_anchor.py` uses exact CP commutator and trace derivative, full rectangular active/spectator matrix derivative and frozen contrast, Hessian quotient, relative relabel sign algebra, positive rational P3 orbit polynomials, actual Fourier normalization, a convergent Gaussian integral and exact rational D469 P(3) sign interval. No new string vertex was computed. Reviewer checks the actual signed sources and strict inference; no specialist review.
