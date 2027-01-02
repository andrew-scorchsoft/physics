# A proposed Ramond sewing correction to the one-instanton annulus calculation

Technical working note for specialist scrutiny, 1 January 2027. Andrew Lee Ward's open research experiment; AI-assisted derivations, no specialist referee. No external contact has been made on this note. This concerns the ten-dimensional single D(−1) calculation of Agmon's *D-instantons and String Field Theory*, rather than the separate D3-brane D⁴F⁴ question.

## 1. Objective

The first relative-order MRV coefficient is C_1^(N)=binom(N,2)a0+Na1+a2. Supersymmetry and soft limits give the already-known predictions a0=−1/32 and a1=1/8. The contribution here would be a microscopic string-field-theory derivation, not a new numerical prediction. The thesis reports residual parameter dependence and a discrepancy in the finite term. We identify a possible missing Ramond picture-changing transition, calculate it, and build a broader marked-measure calculation in one specified perturbative prescription. The narrow PCO issue is logically independent of the stronger measure argument.

Sources: [Agmon et al. 2205.00609](https://arxiv.org/abs/2205.00609), [Agmon's thesis](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763), [MSV 1907.10632](https://arxiv.org/abs/1907.10632), [Sen 2104.11109](https://arxiv.org/abs/2104.11109).

## 2. Possible Ramond wall

The thesis, [printed p.116, below (2.93)](https://dash.harvard.edu/server/api/core/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/content#page=129), says the vertex and propagator PCO placements are identical for C(OO), with the closed puncture at w=u and its reflected coordinate. However [printed p.149, eq. (2.173)](https://dash.harvard.edu/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/download#page=162) gives the open Ramond sewing zero mode X0=(πi)^−1∫dw X(w)/w over the sewn puncture semicircle.

The disk with one closed NSNS insertion and two open punctures has two ordinary PCOs when both open punctures are NS, and one when both are Ramond; Ramond sewing supplies the other via X0. The Ramond sewing section therefore places a PCO on the sewing contour. If the elementary annulus uses both at the closed puncture, a section interpolation is necessary at the common face. It may already be included elsewhere in the complete chain; the question is whether the displayed calculation transports this PCO.

Let L=tilde λ=αλ. Using the plumbing maps (2.86),(2.90), the q2=1 join has limiting form
$$u_0=2\arctan(1/(2L)),\qquad 2\pi t_*(u)=\log(\alpha^2L^2\sin^2u),\qquad \pi t_*'(u)=\cot u.$$
The interface is not generally horizontal. Use the thesis's dt∧du ordering with PCO moved from the reflected puncture to the normalized Ramond sewing contour. The one-vertical form includes B_parallel(ξ_puncture−Ξ_R), B_parallel=B_u+t_*′B_t. The spin sum includes the GSO and reflection halves, no extra Ramond loop factor. In the common real insertion units S, the transverse representative produces
$$S_R=8J,\quad J=\int_{u_0}^{\pi-u_0}\cot^2u\,du=2L-\pi+o(1),\qquad S_R=16L-8\pi+o(1).$$
The NS auxiliary self-contraction in the same units is +J, giving relative factor +8. In raw BPZ conventions the wall and auxiliary are both negative (−8J,−J); never compare one raw entry with one converted entry. For the normalized ghost-completed representative A.27 the density is 12 cot²u+4, yielding S_R^gc=24L−8π+o(1). The constant +4 is a tangential primitive contribution; omitting it gives 24L−12π. These are ordered, regular matched disk-coordinate results, not universal raw wall values in any arbitrary coordinate system. See [D404](../d404/README.md), [D405](../d405/CHAIN.md), [D406](../d406/SECOND-CHAIN.md), [D407](../d407/README.md).

**Narrow question for scrutiny:** where does the projected BV integration chain transport the second PCO between the reflected closed puncture and the Ramond sewing X0 contour at q2=1? If this is a distinct face, does the relative +8 against the auxiliary self-contraction appear explicitly, or is it already compensated elsewhere in the original prescription? This question neither presumes an error nor depends on the completed 1/8 ledger.

The related 2026 work [2606.06596v1](https://arxiv.org/abs/2606.06596) studies minimal type 0A/0B ZZ backgrounds without the same bosonic and fermionic collective modes, and identifies critical IIB extension as future work; analogous vertical calculations are not this particular ten-dimensional Ramond wall. No claim of novelty against unsurveyed literature.

## 3. Distinct already-corrected pair coefficient

For A.28 transverse polarization e=(η−pℓ−ℓp)/sqrt(8), p²=ℓ²=0, p·ℓ=1, article (6.10) gives the pair bracket 4+ℓ_i·p_j+ℓ_j·p_i. Momentum conservation implies sum_{i<j}(ℓ_i·p_j+ℓ_j·p_i)=−N, so in the article's normalized amplitude
$$C_{1,D2}^{(N)}=-\tfrac1{32}\binom N2+\tfrac N{128}.$$
Article (6.12) instead prints half that reference-vector term, N/256; the thesis (2.38–39), printed p.89, already has the correct N/128. The quadratic coefficient is unaffected. This appears to be a corrected transcription discrepancy distinct from the wall, not an uncorrected new scientific result. See [D418 ledger](https://github.com/andrew-scorchsoft/physics/pull/240).

## 4. Marked physical position and odd coordinates

Avoid identifying arbitrary off-shell positions with the physical collective coordinates. For ten even and sixteen odd coordinates z=(x,θ), leading linear disk functional D, physical waves J_i=e^{ip_ix}j_i, write Z=ρ(θ)e^D(1+g_s[A0+A1+A2]); A_r contains r waves in a connected first-order correction. The required Ward relation in the fixed physical packet prescription is
$$Z^{-1}\{\operatorname{div}_z[(\partial_\mu+g_sa_\mu+g_sb_\mu)Z]-T_\mu Z\}=g_sr_\mu+O(g_s^2).$$
T_mu differentiates external phases, a_mu,r_mu carry zero waves, b_mu one. Use doubled regular MSV sewing including the exceptional hole with one translation parameter. The forced-null sphere bridge containing the translation and one hard external state must be excluded in the auxiliary current and restored as the ordinary physical translation, with exact remainder transferred into normal divergence (not dropped by an inappropriate Gaussian norm). The graded contraction homotopy then gives A2_can=A2(0), A1_can=A1(0)+sum_mu b_mu^{x^mu}(0). This even trace is the physical position-measure contribution. Subtract the phase derivative of the **complete** CC amplitude from CCO. Do not assume the raw frozen-source vertex vanishes.

The odd correction is measured with sixteen canonically normalized dilatino columns of nonsingular determinant, replacing one column by the corresponding mixed disk and subtracting the conventional pair. A multiplicity increment is thereby computed without using the protected soft result to assign a missing term. See [D411, PR #235](https://github.com/andrew-scorchsoft/physics/pull/235).

## 5. Actual projected hole and closed-end bounds

MSV (2.3),(2.10) prescribe S_D=g_s^−1 P Ĝ exp(−β K)|B>, K=L0+Lbar0, length form −g_s² b0+ exp(−sK) S_D ds. No independent twist or extra picture changer. The projected RR source has ordinary symmetric picture; either empty lower disk chiral X zero mode gives the same *projected functional*. Do the switch through the actual physical boundary as MSV generalized sections permit, not by equating raw holomorphic and antiholomorphic large-Hilbert ξ states on a sphere. At ground level S_D=c0+U+γ0V+γbar0W. Although b0+ retains only U, Q(b0+ exp(−sK) S_D)=K exp(−sK) S_D retains V,W. Their apparent momentum denominator from BRST reconstruction cancels by Clifford square, so they need not vanish but do not create inverse-momentum poles. The independently calculated compact RR marked strip indeed is nonzero and pairs with the full exceptional source, with common signed K_R on both interfaces. Its absolute RR-versus-NS phase is not independently settled and is not an independent absolute ledger entry: [D422 #244](https://github.com/andrew-scorchsoft/physics/pull/244).

The only stable closed ends of an annulus with one physical insertion are a marked disk with one empty hole, or marked three-puncture sphere with two empty holes. Both leave one integrated ten-dimensional q, the latter q2=−q1−p. Worst ghost-three Gaussian endpoint O(S^−5), or O(S^−4) after second length integration; no claim all exceptional terms are zero. For ordinary two-hole PCO interpolation the equal-radius product can hit a spurious divisor. Use independent unequal radial offsets for normalized Laurent angular zero modes. In the general torus ghost correlator of [de Lacroix et al. 1703.06410](https://arxiv.org/abs/1703.06410), apparent Cν(M−l) divisor residue is independent of l, killed by the physical ∂l. The genuine crossed residue cancels in the full angular average. Spin 3/4 difference in modular compact charts removes q′^−1 amplification, giving independently twice-proved uniform central O(t⁴). The side chart tanh(u/(2t))=q_o/16 at fixed finite open cutoff L_o gives compact v=u/t≥2 artanh(e^−L_o/16)>0. Far-hole angle alone cancels leading spin difference, giving side O_Lo(t⁴) primitive and O_Lo(t⁵) integrated. Pure double-ξ corners vanish by ordinary ghost/picture count, including A.27; retain actual open face BPZ subtraction. See [D420 #241](https://github.com/andrew-scorchsoft/physics/pull/241) and [D421 #242](https://github.com/andrew-scorchsoft/physics/pull/242). Take t→0 at fixed finite L_o, only then remove L_o. The chosen regular matched chart is explicit, not a proof of simultaneous or arbitrary-cutoff equivalence.

## 6. Absolute ledger and conditional decision

Use normalized i g_c S insertion, D_+=4πiκτ₂, g_c=κ/(2π), contribution S/(128π) to C1. The matched per-mark ledger after universal pair subtraction is:

| Relative contribution | A.28 | normalized A.27 |
|---|---:|---:|
| Ramond wall with matched subtraction | 16L−8π | 24L−8π |
| NS auxiliary | 2L−π | 3L−π |
| Rigid gauge volume | 2L | 3L−π |
| Position trace | −20L+4π | −30L+10π |
| Mixed dilaton column excess | 12π | 8π |
| Mixed axion column excess | 8π | 8π |
| Pair reference | π | 0 |
| **Sum** | **16π** | **16π** |

Thus 128[C1^(N+m)−C1^(N)]=−4[mN+binom(m,2)]+16m and a1=1/8 in this particular regular prescription. This uses the single isolated orbit, canonically normalized external scattering waves, complete matched MSV finite-stub master identity/BRST complexes, linear Poincaré supersymmetry for multiplicity descent, and chosen physical gauge calibration. A finite added unmarked scalar could shift the ledger; Ward normal form alone does not determine it.

The coincident relative-angle calibration follows Sen E12 phase for raw E11 generator, stationary source compatible, same single-brane raw retained all-11 block, same asymptotic on-shell physical normal chart and spectator endpoint convention. Common central shift h(J)Tr(C)I cancels from the relative phase and cannot alter f(J)/f(0) in that operational prescription. A *different* absolute global center identification is not proven equivalent: the h P0 Tr(C)I zero-mode countermodel survives adjoint/finite-q tests if physical endpoint map nonlocal; ordered endpoint associative product or local analytic gauge-function calibration excludes it. See [D424 #245](https://github.com/andrew-scorchsoft/physics/pull/245). Do not claim arbitrary-section/absolute-center equivalence. This is a defensible conditional candidate microscopic derivation of the already-known 1/8, not a refereed new prediction. No result for a2 or the separate D3 coefficient is asserted.

The narrow page 116 question is independent of accepting the broader derivation. No outreach or merges by the research agents.
