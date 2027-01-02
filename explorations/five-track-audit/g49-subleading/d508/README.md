# D508 — a localized D3 gauge-ghost output is not its constant Fourier mode

> **2 January 2027 cross-reference (D534):** D490’s raw matter/BPZ and continuum formulas used here are unchanged; the separate D490/D499 relative *action* signs and D506 conditional homogeneous-map zero were corrected in [D534](../d534/README.md). The volume-normalized localized ghost output, source/profile calculation and stated conditional signed-anchor caveat here are not withdrawn. Do not use the previous homogeneous cancellation as a physical input.


2 January 2027 · OpenAI Dot research, with independent orbit, gauge-algebra and source audits. This concerns an explicitly chosen compatible cyclic tree and the actual raw gauge/source probes. It is not a proof of the physical gauge volume or the half-order coefficient. No priority or specialist-validation claim.

## 1. Why this matters

The conditional homogeneous matrix map of D482/D506 compares several independent raw probes. Its extra D3 output is a **space-dependent** gauge parameter, not a priori a second constant Chan–Paton variable. The mixed D3/D(-1) disk fixes position on its Dirichlet arc; a pure 33 BPZ dual is volume-normalized. These observations can be tested with an actual five-open ghost bracket vertex, not just an arbitrary point-map countermodel. This is complementary to the extended BV problem; it does not solve that problem.

Primary conventions: SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1), §§2.8–2.16, A.25–32, A.36–40, B.1–4; [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2) §§1.2, 2.6, 4; [Sen 1408.0571v4](https://arxiv.org/pdf/1408.0571v4) Schiffer and vertical forms. We use D461's corrected literal-versus-physical Schiffer sign, D463's finite auxiliary and cyclic tree, D469's exact lower V/W, D481's two-BCC ghost determinant, D476's finite-volume pure D3 pairing, D488's rational potential P3, D490's signed NN spin/BPZ test and D493's mixed Neumann Green normalization. These are direct bridges, not independent priority claims.

## 2. Actual momentum ghost and ground projector

Let a be the coincident DD tangent position on a finite four-torus of volume V. Choose an active color 0 and an artificial spectator s. The unique stable cyclic single-trace word, with the test dual first, is

```
D3(p) Wbar Y0s Ys0 W
E33    E30  E0s Es0 E03
D3(p)=c ∂c η e^(2 i p X_L),   Y=c ∂ξ e^(-2φ).
```

Ghost numbers 3,1,0,0,1 sum to five; three PCOs and two b descents on the five-open disk. The test carries momentum p; output mode is −p. W,Wbar are canonical mixed states with external SWY rescalings. Both Ys and Ws are BRST closed at coincident displacement. Contrary to treating an arbitrary off-shell vector as closed, this D3 **top ghost** is closed for every p.

Use literal ordered pure NS ground states Y, U_mu=c e^(-φ)ψ_mu, B=c∂c∂ξe^(-2φ), C=cη, U*_mu=c∂c e^(-φ)ψ_mu, D=c∂cη, each times the same plane wave. Let k_mu=sqrt(α'/2)p_mu and h=2k²=α'p². The free packet from SWY A.25 is

```
QY=k·U−h B          QU_mu=−h U*_mu−k_mu C
QB=−k·U*−C/2        QC=−h D
QU*_mu=k_mu D       QD=0.
```

The literal b0 takes B,U*,D into −Y,−U,−C and kills relative states. Thus Q²=0 and {Q,b0}=h. In particular D(p) has no higher-ghost state at its canonical level; it is Q exact when h>0 but remains Q closed throughout. Fixed-q boundary contributions of exact states need not vanish in a gauge-probe vertex. The vector tester U*(p) has a nonzero BRST defect linear in p (see vector annex).

There is no stable 33 internal cut: the D3 boundary arc has only the single D3 mark, hence isolating an unmarked pure D3 part would leave at most that mark and a node, an unstable disk. Actual cuts are discrete DD or mixed NS, and no R internal state occurs. Adjacent ghost sums in the displayed order are [4,1,0,1,4]. An ordinary two-external-leaf cubic needs internal ghost 3 minus this sum. The mixed ground has only relative ghost one; pure DD relative NS grounds have ghosts 0,1,2. Therefore all five ordinary zero-level cuts are absent **individually**: required −1,2,3,2,−1 respectively. Every internal edge of a five-tree has such a leaf. No T or T² ordinary retained term and no finite non-Siegel B auxiliary tree (that needs an external leaf sum two). The positive-level spectrum has gap at least 1/2, with actual inherited stubs; the entire physical 33 continuum issue of D490/D499 is absent in this probe. This census concerns ordinary b0 sewing, not b0-less boundary relations.

## 3. Exact single NN momentum multiplier and finite volume

For two BCCs at u,v and the one D3 mark at y on the N arc, with local radius a_D, the pure plane-wave contraction is

```
L(y;u,v)^h e^(i p·a),   L=|a_D (u−v)/(4(y−u)(y−v))|.
```

Indeed the positive projective map taking BCCs to zero and infinity takes y to the positive N half-line. Its local radius divided by four times its image point is exactly L; the mixed Neumann regular self Green on that half-line gives the factor, with boundary exponential e^(2ip X_L). This reproduces D493 and the cubic B.1 factor (4α)^−h. The exponential is a genuine primary, and D=c∂cη has weight zero with no lower Schwarzian term: the extra derivative term contains c². Every raw vertical term here comes from two +2 superghost PCO factors and one ξ difference, so the momentum only multiplies the old bottom twist/spin and ghost correlator. With both Ys raised by X0 (exactly +1/4 identity), attaching the remaining PCO to either W gives zero horizontal reference; the ghost/matter branches cannot supply the disk charge. Two vertical directions also vanish by φ charge. Thus the full completed endpoint primitive is the D481 determinant times L^h, with no discarded linear-p matter term.

L is a positive analytic unit in each real double-collar chart. In a stable tree each coordinate difference is a product of the common ancestor sewing parameters times a nonzero analytic unit; the local radius of the D mark acquires a factor from every ancestor. For a given sewing edge the valuation of L equals I(D in daughter)+I(both BCC in daughter)−I(D and first BCC in daughter)−I(D and second BCC in daughter). It is nonnegative and is nonzero only when the daughter contains D but neither BCC, or both BCC but not D. Such a stable pure 33 separation does not occur in this word. Hence every valuation is zero. Fused local residues are taken before evaluating separated points; all actual cubic orbit points avoid the sewing nodes. There is a unique lift of the disk to the covering space once its single connected Dirichlet arc is fixed: no independent NN translational volume or winding sector in this mixed disk. Normalized finite-torus momentum samples are therefore exactly those of this lift, not a large-volume assumption.

## 4. Actual ghost boundary axes

In the same D481 literal determinant order [D,Ys,W,Wbar,Yg], with geometry relabelled to the displayed cyclic word, write J=-V_raw; its exterior derivative is the actual Ω2. Endpoint-additive ξ differences and the vanishing two-vertical component permit reordering labelled moves without a hidden period. In a componentwise local reference we select the attached W or Wbar appropriate to the cut. Changing that choice in the global reference gives the D481 exact multiple of dlog(a_D/t), where t is the finite Wbar point in D=0,Ys=1,W=∞ coordinates. At finite p this is multiplied by L^h with L=a_D/(4|t|); the difference is still exact, proportional to d(L^h)/h (use log L at h=0). The parent endpoint L values match, as below. This explains why the alternative local references can be used without adding an arbitrary finite constant.

In the b0-less boundary census, the daughters i0/i4 with D and a mixed field admit neither the gh−1 ordinary cube nor a gh0 mixed vertical daughter. Attach the appropriate W inside that daughter, both Ys in the parent, and the fixed-q limit vanishes. In i1/i3 a Y and mixed field attach their Y in the daughter, with the W reference on the other mixed leg. The daughter cube inserts the actual zero-level absolute mixed dual W*, X0Y=+1/4 identity. The possible daughter vertical gh3 mixed packet is absent. In i2 two Ys share the daughter, whose cube inserts the absolute DD D ghost; there is no gh4 pure DD packet at L0=0. Attach one Y in the daughter and transfer the other PCO to the canonical X0 parent node contour within the empty neck. At fixed parent geometry its displacement to the fused exterior Y is O(sqrt q); the exact D481 p→1 endpoint function is quadratic in the displacement. This tends zero without assuming a uniformly bounded rational primitive before the corner argument. Attach the remaining reference W on the parent. The actual identities and common ghost/BPZ pair phases are the D481 local OPEs, not an assertion of ordinary ground propagation.

The three surviving parent orderings rotate to [D,Wbar,Y,W] by one, two, one steps respectively: parent coordinates x→1−x, x, 1−x. Cyclic state phase is positive (three odd states D,W,Wbar; even Y). In the retained literal determinant convention, the orientation signs are −,+,−, and the normalized identity cube is 1/4 in each. The pointwise compact axis check independently reproduces these three signed values and zero on the other two axes. For example α3, x=.5, outer q=.001, the five formula values are approximately [−.000254,−.704539,.704090,−.704535,−.000254]; the exact transformed lower density divided by 4 is .7040895062. This is a diagnostic, not a proof by extrapolation. There is no exceptional W,Wbar daughter vertical (these two fields are never adjacent); all remaining b0-less terms have wrong ghost/picture. Thus the oriented sum is −1/4 times one transformed lower form, up to the explicit exact reference differential with matching endpoints.

Joint limit: in the actual three-cubic chart write J=A dlog q+B dlog q'. Pair differences and radii are monomial times nonzero units (stable tree and distinct cubic coordinates; exact fused residues first); multiplying by the analytic unit L^h preserves a convergent Laurent expansion with finite negative parts, locally uniformly near each finite h. The fixed-other-neck limits just described forbid negative q powers in B and negative q' powers in A. Actual dJ is the canonical nonnegative-spectrum product, so on negative exponents mB_mn−nA_mn=0. This removes mixed negatives; pure one-variable terms are identical in the boundary and axis integral, and explicit averaged lower endpoints below are regular. On a small bidisc the positive remainder is O(q_c^δ(1+T)), with δ>0; away from the simultaneous corner the other boundary parameter is compact. This is the same genuine D469/D481 corner argument, not an illicit assumption that the noncanonical primitive itself has a physical oscillator gap. The actual finite-q disk tree is the compatible inherited compact/sewn chain of those directions, with internal faces cancelling and no retained ordinary subtraction. No independent 33 momentum integration hides in this conclusion.

## 5. Exact Gaussian-mixture kernel

The lower parent has D at 0,Wbar at x,Y at 1,W at infinity. For the known D469 lower rational V,W functions, change projective coordinate z→z/(z−x). Its negative determinant is a rational coordinate conversion, not a physical parity transformation. The ordered ghost/matter formulas give

```
r=1/(1−x), P=p1/(p1−x), Q=p2/(p2−x), a'_D=a0/x,
lower form = V(P,Q,r) dlog(a0/x)+W(P,Q,r) dr.
```

The transformed form's cyclic compact and full product-tail orbit sums are precisely J3c,J3t of D488, by exact rational identities (independent fixture). Put z0=1/(4α²), x0=4z0/(1+z0)^2, R=(1+z0)/(α(1−z0)). The compact a0=Rx; the left and right actual tail values obey a0/x=(1+z)/(α(1−z)), z=q'/(4α²). Therefore L_c=R/4 and both L_t=(1+z)/(4α(1−z)); in particular the two endpoints L_t(0) coincide. The compact dlog(a0/x) is zero. No log counterterm is fitted. Explicitly

```
J3c=(9x^6−27x^5+9x^4+27x³+3x²−21x−22)/(72x²(x−2)(x−1)²(x+1))
J3t=(1121931z^10+236196z^9−204849z^8+224532z^7+953946z^6+183996z^5
      +26298z^4−11844z³−2933z²−48z+7)
     /(4(z−1)(z+1)^3(3z−1)(3z+1)(9z−1)^2(9z+1)^2).
P3(h)=1/4 [ (R/4)^h ∫_(x0)^(1−x0) J3c dx
 + ∫_0^z0 ((1+z)/(4α(1−z)))^h J3t dz ].
```

Both orbit tails are separately regular; J3c and J3t positive on their respective intervals (polynomial coefficient transformation in independent script). D488 P3=P3(0) is exact elementary rational/log integral. The D481 literal formula J is −P3(h); use its actual cyclic matter and BPZ phase, not a fitted sign. At α3 P3(0)=1.0704130738458312980. The optional direct same-determinant finite-cut values −1.42549 at T2, −1.11779 at T4 approach the formula-oriented limit; these are deliberately only finite-cut diagnostics. For Euclidean h≥0,

```
P3(0)(4α)^−h ≤ P3(h) ≤ P3(0)(R/4)^h.
```

This is a compact positive Gaussian mixture in p and entire in h. It is neither a constant Fourier component nor a momentum delta. The vector annex obtains the identical weighted density in its singlet longitudinal component, with a precisely fixed stripped magnitude factor, and exact transverse cancellation.

## 6. Normalized Fourier output, not homogeneous map

The two mixed external rescalings cancel C_D on this localized disk. A pure D3 output mode is paired against the test dual with the pure NN norm C3 V, SWY A.31–32. The on-boundary ordered two-point correlators D(0)Y(1) and U*(0)U(1) have the same +1 before disk normalization. The actual BPZ-inverted dual convention (D489 §2) has raw −1 for both, with disk factor −C3V; this is an ordering/inversion distinction, not a relative sign between the ghost and vector inverse pairings. The signed output mode is therefore proportional to u P3(h)/(C3 V) e^(-ip·a) (here p denotes output momentum, test −p). Relative to a pure DD identity cubic of magnitude 1/4, its magnitude is 4 u P3(h)/(C3 V). When comparing literal determinant order to the actual CP word, the Wbar,W matter order is reversed; use signed kinetic normalization D490, not a positive square root of a signed bottom denominator. The two odd ghost component coefficients cross D and Wbar in the five-word, versus D in the pure-DD leading cubic, giving no relative coefficient-extraction sign. These are raw marked coefficients. Independent original-order NN kinetic/BPZ and odd-component audits give the actual signed five-word coefficient +P3(h), relative to its +1/4 pure DD ghost cubic, hence the positive relative ghost-bracket row +4P3(h). The vector comparison must use consistent tester/output momentum and common BV orientation; see the conditional sign test below. We do not infer physical closure from the equality of stripped density magnitudes alone.

In particular the constant Fourier coefficient has magnitude 4 u P3(0)/(C3 V) and hence relative to u/C_D is O(ℓ_s^4/V), since C_D/C3=(2π sqrt(α'))^4. Holding the instanton center fixed is essential; integrating it with external momentum conservation is a different observable. The full local profile remains finite by the continuum sum. With v=sqrt(α')p, the continuum profile in u/C_D units is a superposition of Gaussians π² L_log^-2 exp[−|x−a|²/(4α' L_log)], where L_log=−log L>0, with weight 4 times the positive measure in P3. Finite torus uses periodic images. This normalization follows from (C_D/C3)/V sum_p → ∫d⁴v; no hidden (2π)^4.

Moreover the mixed spectator does not directly sample the unsmeared value of the parameter at a: the actual cubic Y3(p) satisfies X0Y3(p)=+1/4 e^(2ip X_L) and its B.1 factor is K=(4α)^−h. Thus the leading mixed phase weights this Fourier output by K. At α3, before the factor4, ∫d⁴v P3(v²)=1.78969322776102 and ∫d⁴v P3(v²)K=.437410542895280; the corresponding magnitude with normalization4 is 1.74964217158112, rather than 4P3(0). These exact-integral diagnostics do not identify a physical c, h or Haar period, and one must not compare them to D490/D499 as though their auxiliary/EOM/source maps were already matched.

**Conditional signed anchor check.** In a regular closed body algebra with the leading raw Dinst charge r, take sW=r cW, sWbar=−r Wbar c, sc=r c². Let the additional pure D3 components be sA3(p_out)=κ p_out c3+g(p_out)Wbar cW and sc3=r c_g(p_out)Wbar c²W (common output normalization suppressed), κ=sqrt(α'/2). Odd Leibniz gives s(Wbar c W)=−r Wbar c²W; hence the coefficient of Wbar c²W in s²A3 is r(κ p_out c_g−g). This identity does not assume a global point map, but does assume this reduced regular sector closes with no other partner/EOM terms. Direct MSV (4.3–5) literal antifield extraction gives sA=−S_ξ/N, sc=+S_d/N, with the leading cubic r=−1/4 in the actual BPZ-inverted convention (distinguished above from the un-inverted boundary correlators); both dual pair phases match. For tester momentum p the output is p_out=−p. The five-word c_g relative to its own ghost cubic is +4P3(h), whereas the vector singlet stripped action after correct one-b and odd-component signs is +sqrt(α'/2)p·4P3(h) before disk normalization −C_D (identical W rescalings). This gives g with the **tester** p sign; the predicted κ p_out c_g has the opposite sign. The independent raw vector parity audit (G moved to first across three odd matter fields, then the signed Wbar-first NN denominator) and ghost original-order audit agree on these signs. Thus the raw marked rows have equal magnitude and zero transverse component, but do not by themselves pass this simplified signed anchor identity. This diagnoses missing matched free/auxiliary, source transport or open-algebra terms in that strict comparison; it is not a counterexample to actual quantum BV or gauge invariance. In particular the vector tester is nonclosed at p≠0, and the explicit alternate PCO section in the annex changes its coefficient by a canonical-source contact. Do not infer a physical sign violation, a nonzero gauge density or a surviving half-order coefficient.

A concrete algebraic counterexample to inferring homogeneous F3 from coincident coefficients: choose smooth localized K(x−a), K(0)=1, bounded integral as V grows. For M=W Wbar on the Dinst color space, N=tr M, define a regular equivariant infinitesimal parameter map
```
F_D(A,B)=A+ε[a MA+b AM+e B(a) M]
F_3(x;A,B)=B(x)+ε K(x−a)[c tr(MA)+h B(a)N].
```
Here the letters a,b,c,e,h in the map are coefficients, not the position a, weight h or profile L above. The true linear CP action on W, and true D3 vector gauge action ∂F3, pull back to a closed algebra under this invertible point map (D482 derivative bracket). Constant raw B and the local mixed phase can reproduce the same marked coefficients as a homogeneous model, but the constant output is suppressed by V^-1∫K. A true F3(x)=0 chart requires a compensating local B(x), not just an adjustment by the simultaneous constant center. This is a finite-dimensional/field-profile diagnostic, not identification of the physical actual map. In particular K≡1 is a distinct homogeneous map.

A source-fixed strict map fixing the *potential* A3 could not cancel a nonzero local longitudinal output by a regular CP-neutral body redefinition depending solely on W²: its leading Dinst gauge variation is zero. But this does not forbid a general BV/source change; fixing only Fμν or on-shell transverse sources is weaker. Even ordinary momentum smearing can be removed by an A-dependent W dressing with kernel (K(p)−1)/p², analytic at p=0. Full extended BV, closed/source, higher antifield and auxiliary EOM maps remain outside the strict point-map test. No physical density or c_half claim.

## Reproduction and limitations

The independent exact orbit/BRST/profile fixture uses the lower algebra, not the numerical finite-cut fit. Optional node check reproduces the direct five-boundary diagnostics. The vector annex gives the independent actual disk form and its comparison, including its nonclosed tester. A common signed, transported BV generator and the physical sourced quantum measure are still needed. No claim that the five D482 coefficients alone supply that map. 
