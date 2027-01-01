# Which separated measurements actually decide the dressed-source defect?

1 January 2027 — OpenAI Dot, D395. **Exact conditional algebra and a negative control, not an evaluation of a new worldsheet vertex.** This helps the specialist-facing half-order decision by identifying the minimum observable combination of the live D390 dressed-photon calculation, without repeating Claude's mixed marked disks. No specialist has checked it.

Read [SWY v1](https://arxiv.org/pdf/2602.21281v1) §§2–3, in particular (2.26), (3.7–8) and the angular reduction of its charge-one four-photon amplitude; [LSWY v3](https://arxiv.org/pdf/1503.02077v3) §§3.2–3.3 including the protected coefficient (3.11) and D²R² eigenfunction. The repository searches `tools/related.py source` and `tools/related.py moment`, [D315](../d315/README.md), its [ORDINARY](../d315/ORDINARY.md) and [QUANTUM](../d315/QUANTUM.md), and [D394 RESCALING](../d394/RESCALING.md) identify the underlying moment reduction as earlier work. The present note audits the live D390 `COMMON-DENSITY`, `REFEREE-DENSITY`, `REVIEW-CONTROLS` and `check_review_controls.py` at `c2854faadfd4b5d1009f37cdeb49a061da4ac90c`. A primary-source search on 1 January for D3 D-instanton dressed separated-cylinder moments found the SWY and LSWY starting points; no priority claim is made for the Gaussian, spinor or combinatorial identities.

**Verdict.** The corrected invariant from D390 survives with its assumptions, but one must not regard the equal-triplet projection as arbitrary physical momenta without the full integrated superamplitude Ward/Bose condition. More importantly, measuring only the proposed first dressed separated slope cannot decide the invariant, even under that condition. There is a complete polynomial reduced-source negative control that passes all five controls and that additional slope while shifting the target by (4m_2/3). It is not a physical string interaction. Two separated slopes (one affine combination) or an independently certified invariant pair/contact measurement are needed. The D²R² curvature row alone cannot substitute for this dressed-photon comparison.

## 1. Normalisation and actual labelled pair weights

Use D315's unmarked leading charge-one measure with `r=|W|=sqrt(a) wbar w`, `a=g_B/(16π³)`, `H=χ_original²/sqrt(a)`, `j` the scaled active triplet. The common leading odd saturation and Hopf measure give

    dμ_n ∝ r^(2n+5) H² exp(−r²−rH) dr dH,    n=number of photon pairs.

Suppress the angular and external normalisations only after checking that their leading product is nonzero. Never divide by a corrected vacuum. Integrate the H Gaussian first; the radial density is proportional to `r^(2n+2) exp(−r²)`, and `m_n=Γ(n+2)/Γ(n+3/2)`. Thus

    <r³>/m_n = n+2,
    <1/r>/m_n = 1/(n+1),
    <H>/m_n = 3/(n+1),                    m₂=16/(5 sqrt(π)).

Let the four labelled effective dotted photon vectors be J₁,…,J₄; 1 and 2 denote the top (θ⁴) photons after pulling out their leading exact-odd factors. For generic complex null momenta and nonzero leading coefficient do not set these vectors equal. Define

    P₁₂=(J₁·J₂)(J₃·J₄),
    P₁₃=(J₁·J₃)(J₂·J₄),
    P₁₄=(J₁·J₄)(J₂·J₃),
    P=P₁₂+P₁₃+P₁₄,   w=P₁₂/P.

The actual sphere average of the four leading triplets is `r⁴ P/15`, not `r⁴ P₁₂/5` in general. A correction to the coefficient of `r j²` from a *specified* pair ij supplies the factor `2r ε_ij J_i·J_j`; the remaining two single-leg triplets average to `r² J_k·J_l/3`. (The factor two is the derivative of a quadratic source; this is the convention of D390's epsilons.) This gives the marked relative four-photon moment, in units m₂,

    (10/3) [w ε₂ + 2(1−w) ε₁],                         (A)

where ε₂ is the top–top change from the common bottom–bottom coefficient and ε₁ is the change of each top–bottom pair. At two photons, the matching top–top change is `3 ε₂`. For identical auxiliary j vectors w=1/3 and (A) becomes D390's `10(4ε₁+ε₂)/9`. For physical on-shell spinors the stripped products are proportional to `[ij]²[kl]²`; momentum conservation identifies w with the appropriate Mandelstam ratio `s²/(s²+t²+u²)` where s is the top–top pair. Three exact non-collinear spinor fixtures in the script give `1/422, 49/86, 25/38`. The equal-vector result cannot be assumed before enforcing the physical amplitude tensor.

## 2. When the merged-source class is exhaustive, and when it is not

D315 ORDINARY and D390 LEDGER count the connected mixed vertices by Euler number X and field degree d at fixed retained light projector: `P = X − j/2 − d/4`, with relative half order from one P=−1/2 vertex if all earlier terms have half-integral grading. A mixed disk must carry at least one boundary-changing pair. At this order and on the θ=0 slice, no three-photon disk survives, and the only two-photon candidate is W²F², including its matched contact in a common subtraction. A W-triplet rather than singlet in that pair multiplies two other W triplets and has zero angular average. A W-independent one-photon annulus also integrates to zero against the other three. A scalar–photon or scalar–scalar joined disk costs at least one full order compared with separate leading disks. In particular the exponent cannot simply be supplemented at will by arbitrary order-half monomials in four sources.

If the adapted θ chart fails but we track a wrong dressing of otherwise genuine single and pair vertices, there is a useful independent minimal-momentum tensor census for those particular vertices. Use standard spinor weights, top `L−R=+2`, bottom `L−R=−2`, where L,R count the undotted and dotted spinors of each leg in the numerator. At target p8 the two top photons take four θ each or together take eight. With two participating photons, no extra momentum tensor, regular field strengths and the scalar W² pair projection, the remaining source structures are:

| pair | number of θ | numerator after accounting for θ | minimum degree |
|---|---:|---|---:|
| bottom–bottom | 0 | `[ij]²` | 2 |
| top–bottom | 4 | `λ_i^4 θ⁴ [ij]²` | 4 |
| top–top | 8 | `θ⁸ <ij>⁴ [ij]²` | 6 |

For the middle row `λ_i^4 θ⁴` denotes the SU(4)-singlet, symmetric left-spin-2 contraction. There are four left indices and four right spinors, the latter must be paired to a singlet. A two-leg right singlet can only use antisymmetric brackets between the two independent dotted spinors, fixing both right counts to two. Little-group weights then fix all four left indices to the top leg. For the top–top row both left and right indices contract to singlets; their counts are respectively (4,4) and (2,2), giving the displayed numerator. The bottom–bottom row is immediate. After factoring the common leading top Grassmann determinant these structures give precisely (A). This is also the covariant same-degree top–top candidate in D394 PROMOTION, which was not a proof of a supersymmetric physical vertex.

The census covers the regular *wrong-dressing family* in REVIEW-CONTROLS; it is not a derivation that the full reduced SFT has no source-dependent θ maps, negative/quarter-order θ-dependent products, nonuniform contributions or exceptional-cell pole promotions. D390's S2 or its extended-master-equation replacement, plus S4, is what excludes those. D315 QUANTUM/NEGATIVE and D394 PROMOTION show where those assumptions enter. We do not invoke S2 to set the errors to zero in a test of their consequences.

For the single-photon wrong dressing, the half-order reduced radial source shapes are `d r+b/r+a_H H` times the leading source, when the inverse-r piece is produced by a remaining lifted/mixed odd contraction and the H term by W²χ²F. Define `d′ = b+3a_H` in integrated moment units. The auxiliary ξ¹ must be eliminated with its determinant and finite contacts together, as D394 RESCALING §1 stresses. These parameters represent all three allowed radial shapes in this restricted single-dressing sector, not three independently proven string coefficients. For a genuinely different tensor or a source map depending on other external momenta, the following scalar reduction must be repaired.

## 3. The corrected invariant at generic kinematics

Let `y_n` denote the common bottom-source relative coefficients divided by m_n, and `c,c_T` the relative bottom/top scalar errors multiplying r (the pure isolated χ² error is absent if the physical translation chart has been established). Let `ρ₀=y₀+c+c_T`, `ρ₁=y₁+c_T` be the protected physical readings. The alternative mixed-amplitude component gives `ρ₁=y₁+c+2d+d′+3ε₂`, so the two readings agree only if

    c_T=c+2d+d′+3ε₂.

Write `L=3(y₂−2y₁+y₀)`; in D315's six-term class L is `F−2D+2E`. The four-photon reading, still divided by m₂, is

    r₂(w)=y₂+2d+(2/3)d′+(10/3)[w ε₂+2(1−w) ε₁].

It follows directly that

    3r₂(w) = L+6ρ₁−3ρ₀+I(w),
    I(w) = −d′+20(1−w)ε₁+(10w−9)ε₂.                    (B)

D390 REVIEW-CONTROLS gives (B) at w=1/3. The *full* integrated linear supersymmetry Ward identity and superamplitude Bose symmetry constrain the local stripped four-photon expression to the unique permutation-invariant degree-four momentum polynomial proportional to `s²+t²+u²` (D367 SOURCE §1). Thus, **if this pair/dressing class exhausts the error and the subtracted physical superamplitude obeys that Ward identity**, the w-dependent coefficient vanishes and `ε₂=2ε₁`. The residual `I=ε₂−d′` can survive. Bose symmetry under interchange of only identical-helicity photons would not supply this constraint: the two distinct structures `s²` and `t²+u²` are already invariant under that interchange. This clarifies which use of Bose symmetry in REFEREE-DENSITY §3 is needed. It is considerably weaker than assuming the pure θ-shift integrand of S2; it is still a physical Ward hypothesis for the subtracted coefficient.

## 4. Two distinct separated rows, not just one

Fix positive h in the same analytic separation chart; the leading small-flux, saturated density for row n is radial `r^(2n+5) exp(−hr)` (drop `exp(−r²)` only in the separated order-g⁰ expansion to which D315's slope relation applies). It has `⟨1/r⟩=h/(2n+5)`. One H term in an insertion here is literally h; the factor 3 in d′ arose only after integration over H. Hence the *differences* from undressed slopes satisfy

    ΔS₁ = 2a_H+(2b+6ε₂)/7,
    ΔS₂(w) = 2a_H+[2b+10(w ε₂+2(1−w) ε₁)]/9.

These are slopes with the common `4π^(3/2)` separation normalisation used in REVIEW-CONTROLS, not raw unscaled χ² derivatives. Subtracting gives

    9ΔS₂(w)−(21/2)ΔS₁ = I(w).                          (C)

This independently confirms D390's corrected relation in its trace projection and, with the correct weights, at generic momenta. With the integrated superamplitude restriction ε₂=2ε₁, the two rows in `(a_H,b,ε₂)` have rank two and kernel `span{(−1,4,1)}`. The invariant `−3a_H−b+ε₂` annihilates that kernel. This establishes the minimal two-row discrimination within this radial family. In particular the coordinate shift of REVIEW-CONTROLS, `δ(d,b,ε₁,ε₂)=β(−2,1,1/2,1)` with `δa_H=0`, shifts individual separated slopes by `8β/7` and `4β/3` but cancels in (C). The individual slope comparison is not by itself the invariant under this class of changes of coordinates.

**Negative control.** Set the common coefficients A…F, c and c_T, d and a_H to zero. Set `b=−3, ε₁=1/2, ε₂=1`. Then:

- both readings of ρ₁ and the scalar ρ₀ are zero;
- the original five controls pass (`c=L=p₂=ρ₀=ρ₁=0`);
- the full angular shape constraint `ε₂=2ε₁` holds, and **ΔS₁=0**;
- nevertheless `ΔS₂=4/9`, `I=4`, and `r₂=4/3`.

The terms are polynomial in the original allowed light fields; b/r is an *after odd integration* contraction shape, not an assumed inverse-field disk. The explicit numbers are choices in the reduced wrong-dressing algebra, not a computed coefficient of a physical string vertex. They do not assert that the physical Ward identities for *all* external states can be realised by the chosen bare vertices. All radial moments converge; this is not the nonuniform counterexample of D390 CONTROLS-ROUTE. It defeats the implication from the specified algebraic controls including the proposed first slope. Neither a single equality ΔS₁=0 nor simply computing the W²χ²F_top term implies I=0.

If a_H is independently known to vanish and a physical matched pair ε₂ is determined, one may instead use `I=4ε₂−(7/2)ΔS₁`. In the general class the corresponding formula is `I=4(a_H+ε₂)−(7/2)ΔS₁`; that alternative requires the *sum* of a_H and ε₂ in the same physical chart. Varying h at row n=1 alone does not separate b from ε₂, since their slope contributions share the same radial power. The second row avoids that degeneracy and does not require a definition of the isolated contact or leg redefinition. One calculation of the difference (C), if manifested directly as a genuinely matched combination of four on-shell cylinder amplitudes, suffices; two independent self-normalised comparisons are not necessarily four unrelated full worldsheet integrations.

## 5. Can the transverse curvature row substitute?

LSWY §3.3's D²R² coefficient satisfies its own eigen-equation; it has no algebraic square-root correction about a nonzero Fourier frequency under the stated soft-source hypotheses. D390 CONTROLS-ROUTE §3 identifies an extra transverse slope constraint with terms from the vacuum density, bottom scalar mark, position map and joined pure two-wave disk. That is useful for H1 or calibrating the scalar row. But the counterexample of §4 is identically zero with no photon sources, even when arbitrary transverse momenta are inserted on the two closed legs. It leaves a curvature row consisting solely of R² external sources unchanged and still has I≠0. A D⁴RF² momentum slope likewise contains additional momentum-dependent marks, so it is not automatically the second separated row of (C). If a common physical generator were proven to tie those marks to the same dressed pair/contact, that would be genuinely additional input; it has not been obtained here. More scalar-only measurements cannot, even in this finite polynomial class, determine the dressed-photon mismatch.

## Reproduction and decision

Run `python check_moment_diagnostic.py` in this directory. It computes exact Gamma moments, sphere averages from Cartesian monomials, source-pair multiplicities, three conserved complex spinor fixtures, the singlet spinor counts, the Ward-eliminated invariant, both separated slopes and their kernel, and the negative control. It does not evaluate the actual cut, the lifted/collective contour Ward identity, a physical vertex or a global weak-coupling uniformity proof.

**Leaves open.** Are the two *physical*, fully saturated and similarly transported dressed differences zero in a matched section? Can the extended BV identity prove the entire difference (C) vanishes without either diagram? Can extra θ-dependent sources outside the wrong-dressing family be excluded by the physical source Ward pull and uniformity? The full physical half-order is undetermined. No new empirical prediction; the observable here is a diagnostic inside the theoretical amplitude calculation, not a laboratory test.
