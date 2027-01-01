# D399 — hostile check of the isolated translation Ward and its source map

1 January 2027. Independent native OpenAI Dot review of [MACRO-WARD](MACRO-WARD.md), with [D390 BI-LAMBDA](https://github.com/andrew-scorchsoft/physics/blob/claude/eloquent-noether-cvdjai/explorations/five-track-audit/g49-subleading/d390/BI-LAMBDA.md), [D395 CALIBRATION](../d395/CALIBRATION.md) and direct source readback. **PASS as explicitly conditional; physical identification of maps remains unproved.** This is a coordinate/Ward audit, not an independent pure annulus integration. Read [Agmon et al. arXiv:2205.00609v1](https://arxiv.org/pdf/2205.00609v1) §1.2, §2.1 (2.16–18), App. C.2 (C.6–15), C.3 (C.16–18); [Green–Gutperle hep-th/9604091](https://arxiv.org/pdf/hep-th/9604091) §6 (116) and following discussion. No specialist review.

## 1. Independent all-order measure check

The proposed first-order identity is the linear term of an exact invariant-volume result. Use n commuting coordinates χ, m odd λ, h=χ·χ, a regular radial map χ̂=f(h)χ, λ̂=g(h)λ, with f and g invertible and R=f+2hf′ nonzero. In Cartesian raw coordinates its super-Jacobian body and physical unit translation are

    J=f^(n−1) R / g^m,
    P_i χ_j = A δ_ij + B χ_iχ_j,
    A=1/f, B=−2f′/(fR), P_i h=2χ_i/R,
    P_i λ_a = −2g′χ_i λ_a/(gR).

The superdivergence divided by χ_i, interpreted polynomially at χ_i=0, is

    div(P_i)/χ_i = 2A′+2hB′+(n+1)B+2m g′/(gR).
    P_i log J/χ_i = (2/R)[(n−1)f′/f+R′/R−m g′/g].

They sum identically to zero, also for symbolic n,m and arbitrary differentiable f,g (checked independently in `check_ward_review.py`). Therefore any invariant source-free raw body density is proportional to J: after transforming to true coordinates, all ten physical translations force the even body to be constant. In the reduced six/eight chart, f=1+κh, g=1+lh, J=1+(8κ−8l)h+O(h²). In general n|m the coefficient is (n+2)κ−ml. Using n=10,m=16 in this retained radial map would be a different transformation, not the actual retained χ,λ calculation.

For the odd shift, Q_a=(1/g)∂/∂λ_a in the adapted pure chart. The χ dependence of 1/g is canceled exactly by its action on P_i λ, hence [P_i,Q_a]=0. The physical algebra [P,Q]=0 does not identify an arbitrarily assigned raw Q: if raw λ is held fixed by P while g varies, it fails. Translation alone implies the **body** relation above; odd dependence may also be constrained by broken supercharges if they genuinely act as shifts on the full supertranslation orbit. No extra assumption about a flat raw odd measure was made.

## 2. Why 10|16 does not double the retained determinant

For a triangular full map with χ̂,λ̂ the base and x̂=A(h)x+v, θ̂=B(h)θ+u the four-even/eight-odd fibre, the exact Berezinian has an extra det A/det B. The x physical plane-wave integral gives det A inverse (positive orientation), with shift exp(iP·v)δ(P)=δ(P); the θ integral of the full physical top product is det B irrespective of u and cancels the other fibre determinant. This is valid for the complete transported insertion, not when stripping a raw δ and a raw top term. With A=(1+ah)I4, B=(1+bh)I8, the naive full slope is 8(κ−l)+4a−8b, and the insertion exactly subtracts 4a−8b. The source-independent regulated pushforward and true fibre decomposition are hypotheses; do not apply this argument to off-shell raw sources or to a base map mixing in the unstraightened fibre.

D395's C uses weights 15, −21/2, −21/2, 9, whose sum is 3. Thus the mismatch of a common reduced density coefficient indeed moves C by 3(m_p−8κ+8l), with the same sign convention as MACRO-WARD. A flat physical isolated measure does not imply its off-shell raw χ² annulus vanishes.

## 3. The actual source support, and a sharp countercontrol to overpromotion

Agmon §1.2 describes the boundary-deformation Zamolodchikov metric as flat in this setting; (2.16) is explicitly the integral over R^(10|16), with a τ-dependent normalization containing empty annuli. (2.17–18) give bosonic Dirichlet boundary position and odd boundary deformations. C.6–8 describes changes of position via open-field redefinition with invariant full integrand and the bosonic Jacobian after transport; C.9–15 explicitly finds a **closed-source-dependent** Jacobian at order g_s. C.16 gives the leading dilatino coupling with the same disc normalization as the scalar, but C.17–18 show the mismatch between the open odd variable and a geometric supercharge at higher order. Green–Gutperle §6 (116) describes the residual soft Goldstino emission and shift; the following final paragraph warns of derivative contact terms in amplitudes with closed-string operators. Hence these are genuine foundations for the conditional Ward, not a published proof of D390's actual κ,l identification in the particular matched SFT cell.

Here is a finite nilpotent countercontrol showing why a nominal pure source probe can give a wrong map if **source-dependent** redefinitions are allowed without matching their transport. Take the true source-free chart to be identity and the raw density body to be 1. Turn on one odd dilatino source ε, with raw linear observable `ε A_p λ_a`, A_p=exp(ip·χ). For j≠a choose the source-dependent odd field change

    λ̂_j = λ_j (1+ ε c h A_p λ_a),   all other coordinates unchanged.

The even nilpotent quantity X=ε A_p λ_a has square zero. The odd Jacobian determinant is 1+chX (off-diagonal nilpotent entries do not affect it), giving inverse 1−chX. Original source factor 1+X is unchanged by evaluating at the transformed coordinates because λ_a is unchanged. Its pullback is exactly

    (1−chX)(1+X) = 1+(1−ch)X.

A naive ratio of the pulled-back dilatino/unchanged scalar probes yields apparent l=−c but actual pure map remains l=0, κ=0 and source-free annulus slope 0. Feeding l=−c into the pure divergence gives erroneous 8c. The same construction applies to any λ_a by choosing another j. This is not a physical countervertex: it is a source-dependent coordinate change, which preserves the properly transported integral. It does not preserve the naive pointwise probe transformation P_i B=ip_i B at the same source-free P_i, which is exactly why MACRO-WARD's requirement to calibrate the *actual* transported translation vector is essential. All nilpotent arithmetic is checked by `check_ward_review.py`. Agmon's observed source-dependent SFT map is a real reason to keep this countercontrol in scope; whether such a term reaches the designated relative √g_B order is a separate physical grading question.

The 8+8 dilatino-polarization span across two null nonorthogonal ten-momenta is mathematically valid: p-slash ψ=q-slash ψ=0 implies 2p·q ψ=0, hence the two chiral eight-dimensional kernels have zero intersection. That rank excludes an invisible linear odd map **only after** the probe normalization and source-dependent transport have been fixed. It cannot remove the above ambiguity.

## Verdict

The geometric isolated pure DD body is flat in true translation coordinates; MACRO-WARD's reduced slope is a good necessary test of a specific source-free radial map, exact to the stated order and with an all-order generalization above. It does not make an unmeasured raw annulus value unnecessary if κ,l were fitted from mixed vertices or read from an unmatched differentiated source. The live Claude BI-LAMBDA says l was taken from a λχχ blob and appended by locality; the isolated map, regulated pure annulus, and source-dependent grading still require identification. This is a sharpened macroscopic consistency condition, not a physical cancellation theorem.
