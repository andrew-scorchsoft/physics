# D391 — physical Page-coordinate Ward and the exact remaining flux test

1 January 2027. Independent complementary attack on D389 while D390 studies the actual marked disk/fibre. **No complete physical charge-one half-order result and no specialist review.** The charge ledger is known topological physics; the reduction and flux counterexamples below are checks of its application to this target, not a claim of a new general Page-charge theorem.

Prior internal searches for "Page charge axion shift Ward source" and "D3 theta Maxwell Chern Simons axion" yielded no tool matches. The directly relevant existing results are [D388 CONSTANT-AXION-LEDGER](../d388/CONSTANT-AXION-LEDGER.md), [D389 RR-DUALIZATION](../d389/RR-DUALIZATION.md), [D389 TAILS](../d389/TAILS.md), and [D379 BOUNDARY](../d379/BOUNDARY.md). The key complement is to fix the Page chart, rather than assuming the bare brane-source current equals the propagating soft source.

## 1. Explicit Page potentials and local shift, including Chern–Simons

Use the **single consistent** conventions of Sato and Tsuchiya, [hep-th/0211074](https://arxiv.org/pdf/hep-th/0211074), equations (2.1–3), (4.2) and section 6, with B the NS two-form, x=C0, H=dB, f=2πα′F with F the ordinary U(1) curvature. Their RR curvatures are F1=dx, G3=dC2+xH, G5=dC4+C2∧H, with self-duality imposed on G5. Their D3 WZ four-form is C4+C2(B+f)+x(B+f)²/2. These signs are not those of every IIB convention.

In a globally trivial B patch define the Page-coordinate potentials

    P2=C2+xB,
    P4=C4+B C2+x B²/2.

Inverting and differentiating gives exactly

    C2=P2−xB,
    C4=P4−B P2+x B²/2,
    G3=dP2−B dx,
    G5=dP4−B dP2+B² dx/2.

Equivalently the RR polyform is e^(−B)dP in this convention. No dependence on the undifferentiated x remains in these field strengths. In particular dG3+H F1=0, dG5+H G3=0 away from sources and the self-duality condition is preserved. The WZ polynomial becomes

    C4+C2(B+f)+x(B+f)²/2 = P4+P2 f+x f²/2.

Thus shifting x at fixed P2,P4,B,f, and Einstein metric is the correct Page-coordinate shift, not shifting the old RR C2,C4 independently. No B-dependent direct axion charge remains in the D3 WZ term. For the full pseudoaction there is also the ten-form C4 H dC2 in (2.1), with common gravitational prefactor suppressed. Its local decomposition, using A=P4−BP2, is

    C4 H dC2 = A H dP2 + dx (A H B−B³ dP2/6)
                  + d[x B³ dP2/6 + x² B³ H/4].

The signs use the odd-degree product H dx=−dx H and H²=0. This gives the explicit *derivative* axion-current contribution from the Chern–Simons term, with the full boundary primitive. For a spacetime-dependent test shift λ, δG3=−B dλ and δG5=B² dλ/2, and the local variation of the Chern–Simons density is the corresponding dλ current plus the change of the displayed exact term. The constant shift in the original potentials, C2→C2−λB, C4→C4+λB²/2, changes that density only by a total derivative. The exact algebra script verifies all field strengths, Bianchi identities, WZ relation, Chern–Simons decomposition and local variation, including a degree-zero variable λ.

This is a useful independent check of the perturbative constant-shift premise in D379; it does not prove the interacting open-closed SFT field map, measure, or exceptional cycle. In particular the Page-coordinate change of variables is local and triangular in the fields, with ordinary classical Jacobian one, but determinants of gauge fixing and chiral anomalies are not thereby computed on the full string cycle.

## 2. Page charge including smooth D3 flux and induced curvature

The number conjugate to a constant x in this patch is the Page charge, not the RR brane-source charge. Marolf [hep-th/0006117](https://arxiv.org/pdf/hep-th/0006117), sections 2–4, distinguishes localized/conserved/quantized Page charge from delocalized Maxwell and gauge-invariant brane-source charges; global large gauge transformations can change the Page basis. Lin [hep-th/0105106v2](https://arxiv.org/pdf/hep-th/0105106v2), (20), (22)–(28), explicitly shows that the D3-induced D(−1) Page density contains the subtraction

    (B+f)²/2 − B(B+f) + B²/2 = f²/2.

This charge algebra is independent of the signs chosen for the RR field strengths above; reading Lin's full equations alone is not our choice of pseudoaction convention. Our separate exact Page-coordinate computation provides a consistency check on the charge subtraction.

Including the normalized curvature characteristic class from Cheung and Yin [hep-th/9710206](https://arxiv.org/pdf/hep-th/9710206), (3.11) and (5.2), the relative Euclidean WZ weight of an ordinary point D(−1) sector and a D3 is

    exp{2π i x [ k_explicit + ∫_D3 (F∧F)/(8π²)
                               + ∫_D3 (p1(N)−p1(T))/48 ]}.

Here the normal/tangent Pontryagin classes use the usual normalized curvature, and the phase is aligned with SWY's exp(2πikτ). The gauge coefficient follows also from μ3=(2π)^−3 α′^−2, μ_−1=2π and f=2πα′F. It is essential not to count an explicit D(−1) again if it has been described instead as dissolved singular D3 charge. For example on a closed unit T⁴ with c1=F/(2π)=m dx1∧dx2+n dx3∧dx4, the flux term is mn, not zero. This is an independent compact winding/flux countercheck. In the physical noncompact B=0 one-D3 problem the perturbative U(1) connection is smooth and topologically trivial; [Green–Gutperle hep-th/0002011](https://arxiv.org/pdf/hep-th/0002011) §3.1 explicitly distinguishes the pointlike string instanton from absent smooth abelian Higgs-branch instantons.

With compact-support wavepackets in this topologically trivial connected component, F=dA and F∧F=d(A∧F). The tangent and normal connections are perturbations of globally trivial framed bundles, and tr(R∧R)=d CS3(ω). Both integrated extra charges vanish, without setting their local densities to zero. The D3 displacement of a smooth graph in the flat ambient space does not change these trivial bundles. At finite wave momentum their descents are genuine derivative couplings; the Maxwell one creates the well-known soft external helicity factors even when ∫F∧F=0. Singular gauge bundles, nontrivial B gerbes, D7 monodromy/axion winding, magnetically charged endpoints and a nontrivial spacetime/framing anomaly require additional terms and are not present in this flat SWY scattering setup. This is a fixed Page patch, not a global gauge-invariant local charge decomposition.

In particular the level of the undifferentiated constant x source cannot receive a smooth weak-coupling correction proportional to √g_B within the **same** charge sector and Page convention: changing continuous y cannot smoothly change the discrete charge. This constrains that source, not the neutral coefficient of the charged amplitude, which can still fluctuate with y. The statement assumes charge sector and RR normalization are the actual ones; compact periodicity x→x+1 alone allows arbitrary periodic functions, not the soft Ward. For example exp(2πikx)[1+ε cos(2πx)] is periodic but its extra components carry k±1 Fourier charges, so interpreting all of it as a single fixed Page charge would be wrong.

## 3. Exact charge-normalized direct source and what one must bound

In MSV [1907.10632v2](https://arxiv.org/pdf/1907.10632v2), (1.13), section 1 item 2, the only special term in the doubled closed auxiliary field is the linear disk functional; the ordinary vertices couple the physical RR field strengths. In [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1), (2.27), (3.2), the charge-one integral has an explicit exp(2πiτ) sector weight and all D(-1) boundaries share the centre. [Agmon et al. 2205.00609v1](https://arxiv.org/pdf/2205.00609v1) calibrate the pure axion disk relative to the dilaton by the translated one-point disk (2.36–42), so that a coordinate x mark of charge k is 2πik. Their Appendix C explains why a field-dependent measure/collective-coordinate map must still be retained. The gauge-fixed integrand need not be a positive measure.

Combine those source facts with D389's exact nonzero-mode scalar-sector amputation in *one physical chart*. The special **bare** source at fixed centre X is proportional to 2πik exp(iq·X); the real axion tangent A=y∂x adds the factor y. Differentiating all ordinary Γ terms after D389 dualization instead gives a momentum times a current. In schematic coordinate normalization the physical single mark is then

    M_x(q)=2πik W(q)+ i q_μ J^μ(q) + L_ext(q),

where W(q) is the translated special bare source integral with the other hard marks and their recoil; J contains the regular derivative and topological descent terms including any interior virtual-source dependence; L_ext is the external pole/connection response in that same physical chart. In a closed vacuum-normalized generating functional the charge factor acts on Z_k/Z_0 at order Q_k, not on log Z_k as an amplitude. No assertion is made that L_ext can be deleted from individual cutoff graphs.

Independent check of the Maxwell part: [Berean-Dutcher, Castet and Parra-Martinez 2612.02614v1](https://arxiv.org/pdf/2612.02614v1) §3.1, (3.1–8), derive a finite helicity-weighted external soft axion factor even though the integrated Abelian density is a total derivative. Their current form explicitly separates the higher-derivative current and bilinear Chern–Simons current. The source's pure axion-Maxwell result has a helicity sum, zero for the SWY −−++ photon sector in a common duality frame. It does not establish the D3 mixed-bulk source. The curved WZ descendant is likewise not a separately vanishing local vertex, but starts at two connection/curvature fields about the flat trivial vacuum. Any massless continuum contribution at this degree must respect the D379 neutral/zero-excess census; no curvature-induced extra **constant Page charge** is available in this sector.

The direct bare source integral has a simple sharp sufficient criterion. For a complex finite signed hard marked measure μ_R (including the common cutoff), suppose sup_R ||μ_R||_TV≤M and for every ε>0 some finite C has sup_R∫_|X_N|>C|dμ_R|<ε. For a real normal wave q_N, after tangential momentum conservation and recoil have been matched,

    |∫(e^(iq_N·X_N)−1)dμ_R| ≤ |q_N| C M + 2ε.

Therefore uniform tightness alone, rather than a second or higher spatial moment, is enough for the direct translated charge mark to tend to the constant charge. For an absolutely integrable single measure this is just dominated convergence. The leading SWY radial density satisfies the stronger bound r⁵∫du u¹⁹ exp(−a u⁴−r²u²)≤Γ(10)/(2r¹⁵), so its direct normal source is certainly continuous. D389's regular marked grades also have moment bounds, but neither supplies a total variation estimate for arbitrary limiting exceptional sources. A physical hard measure or source transport outside that class must still meet this weak tightness test. Taking the q→0 limit of a finite-regulator measure and then removing the regulator is not a substitute. **Additional hostile check:** the displayed estimate controls a pure translated phase against a q-independent matched measure, not the response of a q-dependent hard recoil measure. For μ_{R,q}, decompose the difference into the phase difference against μ_{R,0} and the integral against μ_{R,q}−μ_{R,0}. Uniform total-variation continuity of the latter suffices, or weak continuity uniformly against the phase with the same tail control. Tightness and bounded total variation alone do not imply even continuity of its total mass. The compact-support family μ_{R,q}=[1+a(1−exp(−R²|q|²))] f(X)dX with unit mass f is uniformly tight and bounded, yet its hard mass changes by a if R→∞ first. Thus explicit source/recoil transport continuity is still required; no physical claim follows from the phase estimate alone.

## 4. A more direct diagnostic: residual boundary flux (independent mathematical counterexample)

After subtraction of known external-pole contacts, the Page-coordinate real source defect can alternatively be sought as an escaped polarization flux. In a Euclidean normal-momentum channel with real q (or in all ten coordinates for compact wavepackets), if the remaining current J has an L¹ divergence, Fourier transformation and dominated convergence give

    lim_(q→0) ∫ e^(iq·z) div J(z) dz = ∫ div J dz
                                    = lim_(R→∞) ∫_(S_R) J·n dS.

The first equality uses integrability of the actual divergence, the second is the divergence theorem on truncated balls. At every finite cutoff a compactly supported neutral current has zero total charge, yet these limits need not persist under cutoff removal. The normal-flux version controls the normal derivative contribution only; regularity of tangent response and matched recoil is separately needed. Sufficient conditions for zero residual include an absolutely integrable current, or the explicit large-radius flux bound O(R^−δ), δ>0, with a dominated divergence. In six normal dimensions a smooth residual current decaying faster than R^−5 has zero flux through a normal sphere; in all ten dimensions the corresponding threshold is R^−9. This is a sharper target than simply checking that all ordinary finite-q vertices contain dx.

Concrete neutral counterexample (not an actual string contribution): choose a smooth-enough positive radial density f supported on 1<r<2 in R⁶ with unit mass, radial CDF M(r)=(r−1)²(3−2(r−1)) on that shell and M=0,1 inside/outside. Let f_L(z)=L^−6 f(z/L), so both have unit integral. The explicit current

    J_L(z) = a [M(r)−M(r/L)] z/(Ω_5 r^6),       r=|z|

has div J_L=a(f−f_L), is supported in r<2L, and has total charge exactly zero for every finite L. Its outward flux is exactly a on the whole annulus 2<r<L. As L→∞ the outer cancelling shell escapes to infinity and the limiting divergence is a f, with nonzero flux a. One obtains the same order-of-limits obstruction in Fourier space using unit Gaussian f, where the neutral derivative-source Fourier mark is exactly

    a [exp(−q²/4)−exp(−L² q²/4)].

Soft-first is zero; L→∞ before softening gives a. It respects the integrated shift ledger at each finite cutoff; no need to assume an explicit inverse q² vertex or a changed integer charge. Such an escaped compensated current could manifest as an unmatched physical derivative-current defect. This is not evidence that the actual SWY regulated source has this tail. It specifies the flux or tightness bound an independent physical calculation can target.

Standard asymptotically localized weak-field configurations provide a plausibility check: in six normal dimensions a free massless field sourced by a finite brane density decays as r^−4 and its derivative as r^−5. Nonlinear current terms involving a product of a decaying ordinary field and a derivative then fall at least as r^−9, giving zero normal flux. These estimates presume the connected, pole-subtracted physical source really is localized in that sense (and the linear kinetic current used for external LSZ is excluded). They cannot be applied directly to unbounded collective distributions, complexified wave momenta, unmatched projector/collar data, or a whole infinite D3 background without subtracting its neutral connected pieces. They therefore do not establish the needed uniformity in the actual string calculation.

## 5. Decision and use

The local Page-coordinate algebra makes the leading bulk/WZ shift and the absence of a new smooth **constant** D3 charge defect independent of the D390 gluing computation. For the real axion step at fixed y, the remaining issue is the **physical** matched derivative-current/exceptional sector after Page-coordinate transport, the known soft external factors, and the translated direct source. A sufficient route is to show no escaped compensated flux through the common cutoff and tightness for its direct source, rather than proving every separate derivative insertion vanishes.

D388 already gave the exact constant auxiliary shift and D389 the massless scalar nonzero-mode split; this result neither replaces nor circularly assumes the missing full marked family. The full E and c_half remain undetermined. No genuine physical nonzero defect is claimed. The first scalar Ward depends on the just-described physical source maps, and the real-dilaton double-minus-single part of D389 still needs its separate absolute calculation.

Primary PDFs consulted: Sato–Tsuchiya, Marolf, Lin, Cheung–Yin, Green–Gutperle, MSV, SWY, Agmon, Berean-Dutcher et al. Searched arXiv and indexed results under Page-vs-Maxwell charge, RR potential shift, curvature inflow, brane soft axion, and axion-Maxwell anomalous Ward. The topological charge relation and field redefinitions are standard and not claimed novel; this pass did not establish novelty for the sufficient tightness/flux diagnostic in this particular D3 instanton source problem. No external contact, repository publication or specialist review.

Reproduction: `python check_page_ward.py` checks the exact graded exterior algebra (including the full Chern–Simons boundary), Abelian charge cancellation/compact flux normalization, normalized smooth shell, the Gaussian escaped-compensator order of limits, and the independent direct leading radial bound.
