# Pure D(-1) auxiliary saddle: local five-vertex obstruction and its reflection test

1 January 2027. Independent Dot calculation; no specialist review. Executable: `check_pure_aux.py`. SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.4–2.6), (2.11), (2.16), (A.22–A.28) read from its primary PDF. D390 PURE-D1-MEASURE and UNEQUAL-WEIGHTS at c7f18ea8 supply the chart question and numerical comparison, not the correlator code. D402 AUX-SLOPE and TRANSPORT identify the target. D390 TREE-TARGET §3–4 was brought to my attention after the compact calculation.

**Decision:** I did not construct the full cyclic five-puncture vertex and have not obtained the absolute higher pure source B. There is a precise reason why the cubic, the four-point kinetic slope and even the entire five-point retained forest do not determine it. An actual ξ¹χ⁴ disk form has a nonzero infinitesimal compact PCO deformation, with no change to a degeneration cut or to z. The residue of the deformation is unshared by the other cyclic placements of ξ¹. Its isolated contribution is odd under the explicitly reflected chart and cancels in a reflection-balanced pair. Thus this is **not** a counterexample to B=0 in D390's reflection-symmetric pure sector, nor a counterexample to complete cyclic BV transport. It excludes extracting B in a merely cyclic, reflection-asymmetric chart from the lower-point observables alone. The exact physical mass combination and c_half remain open.

## 1. Pure two-auxiliary quartic and retained exchange

Write ξ for the retained exceptional field ξ¹=c∂c∂ξ_ws exp(−2φ); ξ_ws denotes the worldsheet ghost. C=C_D2, N²=x̃²=8h. SWY's tree action through the terms in question is

    S/C = −(1+zh) ξ²/4 + (t₁ h+t₂ h²)ξ,
    ξ₀=Ah+Bh²+…, A=2t₁=−a, B=2t₂−zA.

The four ξ¹/χ states of ξ²χ² carry total φ charge −6. Two PCOs must supply +4, so both must be ghost PCOs. With both changers attached to the χ’s, only their −η exp(φ) ψ/4 components survive. A position antighost on either χ kills this component, but a radius tangent b₀ on ξ removes ∂c and leaves c, hence a nonzero contribution. This distinction matters even for a state of total weight zero.

Independently contract the two auxiliary positions 0,Z and χ positions u,v. Suppress the common oriented factor 1/16 from the two raised ghost vertices and choose the radius orientation so the derivative-c Wick minor is −Z². The remaining factors are

    <c(0)c(Z)∂c(Z)> = −Z²,
    <∂ξ_ws(0)∂ξ_ws(Z)η(u)η(v)>
        = −1/[u²(Z−v)²]+1/[v²(Z−u)²],
    superghost factor = u²v²(Z−u)²(Z−v)²/[Z⁴(u−v)],
    matter factor = 1/(u−v).

Their product reduces exactly to

    K(u,v,Z) = −[Z(u+v)−2uv]/[Z(u−v)],
    K(u,v,∞) = −(u+v)/(u−v).

This reproduces the magnitude and orientation-sensitive coth radius kernel of PURE-D1-MEASURE in a separate Wick check. Under inversion u→1/u, v→1/v, the latter kernel changes sign; the strip-coordinate orientation must transform too. This is one actual local component, not a full quartic section integral.

Next, the pure cubic with χ at 0,1, ξ at Z and the separated ghost PCO at p has stripped coefficient

    F(p,Z) = −(2pZ−p−Z)/[4(Z−p)],       F(p,∞)=(1−2p)/4.

For the genuinely cyclic cubic average p₀,1/(1−p₀),(p₀−1)/p₀ define a=8(1/2−mean p). The average is a/16, giving the independently normalized Euclidean cubic −C a x̃² ξ/16, i.e. t₁=−a/2. The retained χ exchange in the quartic follows from the **same cubic**, not the illegal two-leg weights. With an explicit positive strip regulator s=L₀ and real external/internal χ coefficients x_e,x_i, its Gaussian is

    C s x_i²/2 − C a ξ x_e x_i/8
       → −C a² ξ² x_e²/(128s).

Comparing x_e²=8h with −C z h ξ²/4 gives z/2's retained pole a²/(8s). In the long-regulated strip this is the logarithmic coefficient a²/8=2(2P−1)², agreeing with the legal cyclic collar in UNEQUAL-WEIGHTS. As a finite cut check, the regulated strip is ∫₀^T e^(−s t)dt=(1−e^(−sT))/s; removing the **whole** retained part subtracts its T in the s→0 limit, rather than assigning that T to the compact vertex. It gives no absolute finite z. This is a signed single-channel residue in the indicated identical-field normalization; it does not replace D390's full chart-dependent four-point integral or its remaining finite-stub terms.

## 2. A nonzero actual pure five-puncture compact deformation

Use an ordered disk patch with the unraised χ’s at 0,1, ξ at Z, the other two χ’s at u,v (distinct and in between 1,Z for the numerical test). Attach two of the PCOs to u and v using X₀ and keep the third at p, away from all local-coordinate discs. On this patch choose position antighosts at u,v and constant puncture local radii. Both b-position images of the raised χ have only the matter current branch. SWY (A.22),(A.26),(A.28) give the matter-current pair factor

    J(u,v)=1/[4(u−v)²]

for equal unit DD polarizations, with the orientation normalized to the cubic above. No matter operator of ξ is involved. The remaining φ-charge then forces the sole separated PCO into the e^(2φ)ηb terms. All matter and ghost contractions factorise into the cubic and current pair, hence

    Ω₅=F(p,Z) du∧dv/[4(u−v)²],
    ∂ₚ Ω₅=−Z(Z−1) du∧dv/[8(Z−p)²(u−v)²].             (*)

This is an off-shell pure auxiliary amplitude with a specified local coordinate/picture assignment. Unlike D402's leading mixed quartic with on-shell external χ,w, its change is not an exact horizontal boundary derivative.

Why no hidden p-vertical term on this local component? Replacing X(p) by −dp ∂ξ_ws(p) leaves the two χ attachments. The φ charge is −4 for two matter branches and −3 for one ghost branch; neither is −2. Two ghost branches would give −2, but the remaining position antighost must hit one of those two moving χ's and annihilates their no-c ghost branch. Thus all vertical terms for this single PCO motion vanish on the stated constant-radius patch. The direct Qξ=-cη/2 insertion paired with ∂ξ_ws(p) has the double pole −1/[2(p−Z)²], multiplied by the fixed-χ cubic ghost/matter factor Z(Z−1). Its product with J is exactly (*). Note that the three-string coefficient differentiated directly gives the same pole. This is the expected off-shell BRST defect, checked by correlator rather than supposing a physical answer.

**Finite contact test.** Take Z=3, p=3+ε, u in [5/4,3/2], v in [7/4,2], so the patch misses every puncture collision. Choose a compact C¹ bump b(u,v)=(u−v)²U(u)V(v) where each U,V is the normalized polynomial bump 30(x−lo)²(hi−x)²/(hi−lo)^5. Smooth approximations also preserve its nonzero sign. Then ∫b/(u−v)² du dv=1 exactly. Move the third changer by δp=δ b(u,v), keeping all punctures, radii and other changers as before. Equation (*) gives the oriented stripped infinitesimal integral

    d/dδ ∫Ω₅(p+δb)|δ=0 = −3/(4ε²).

At positive finite δ, use the exact difference quotient

    [Ω₅(p+δb)−Ω₅(p)]/δ = −3b/[4(u−v)² ε(ε+δb)] du∧dv.

The script integrates this by high-precision two-dimensional quadrature, independently comparing the rational difference against both actual cubic evaluations at the midpoint:

| ε | numerical at δ=10⁻⁷ | exact derivative |
|---|---:|---:|
| 1/2 | −2.99999504639237674 | −3 |
| 1/4 | −11.9999603712205135 | −12 |

This is a compact vertex contribution, with δ small enough to stay off all local-coordinate discs; it leaves every retained channel, finite-cut seam, local cubic and four-leg vertex untouched. Leaving δ unpaired does not conceal a shape-dependent pole subtraction, since the variation is supported entirely inside this nondegenerate patch. No conclusion about finite contact at a triple degeneration is made from this compact test.

## 3. Cyclic and reflection companions

A change localized on one assignment of external states would not by itself be a permitted geometric section. Treat the PCO deformation instead as a geometry-dependent deformation of the five-puncture section independent of which external state is at each label, extend the patch by its cyclic images, and average. The two attachments are to the two specified geometric legs u,v, not to states selected by type. In the integrated variation, use the complete BRST descent with one vertical ∂ξ_ws(p); derivatives tangent to the patch cancel by the boundary-free support, leaving the Qξ insertion. For the assignment ξ at 3 this gives (*). For each other assignment, ∂ξ_ws(p) can contract its η only at the Qξ leg or at the two attached-picture slots u,v (including derivatives there). The unraised ordinary χ at 3 contains no η. Thus the five cyclic placements together retain the isolated double-pole coefficient at p=3; the other four terms are analytic there. The normalization of the sum/average does not matter for this nonvanishing-pole test. It does not require p to approach the forbidden puncture disc: the nonzero Laurent coefficient excludes an identically zero rational function on the open legal p range.

This argument uses a local geometric section patch in the compact cell, not a global construction of all five- and higher-leg OSFT vertices. It supplies an obstruction to inferring the compact five-point constant from lower-point sewing data; constructing a full glued BV family can require companion changes at higher valence. The pole is not a physical divergence in the matched amplitude and is not a candidate nonzero c_half.

For a reflection-balanced chart the above obstruction is paired. In the 0,1 chart reflection sends (p,Z,u,v)→(1−p,1−Z,1−u,1−v), with the identical unraised χ labels restored to 0,1 and orientation transported. Direct substitution gives

    F_ref=-F, J_ref=J,
    (∂ₚF)_ref=∂ₚF,
    mean cubic of reflected cyclic orbit = −mean cubic.

The reflected patch shifts the PCO by −δb. Therefore the **finite**, not just infinitesimal, difference of this component is exactly the negative of the original. This explicitly checks the reflection-balanced pair, in agreement with the TREE-TARGET parity claim when the entire pure vertex has that symmetry. Its proof of B=0 requires a reflection-symmetric complete pure vertex; the local paired test is not a fresh construction of that vertex, and no claim is made that all vertical/degeneration contributions have been enumerated. A cyclic average alone is not a reflection average. In particular a nonzero a obtained from the legal three-cycle is incompatible with using the full reflection-symmetric pure-vertex argument for t₂ without further matching.

No matter-rotation argument kills the displayed compact term: along a general common transverse vector n the ψ and current bilinears multiply to (n²)². The script checks this under a nontrivial orthogonal rotation. Antisymmetric flavor tensors cannot remove this scalar term.

## 4. What this constrains, and what is still needed

With z, t₁ fixed, the compact five-vertex change shifts t₂ and hence B by twice that shift, after applying the same cyclic SFT normalization and x̃⁴=64h². I quote the local variation above in stripped density units, not as an absolute B in the unknown full section. A nonlinear auxiliary field redefinition is capable of compensating it: ξ=η+γh² gives B_η=B−γ, t₂,η=t₂−γ/2, and m₂,η=m₂+Jγ. Substituting into the actual stationary mixed mass shows

    m₂+JB+AJ₁+A²v

is invariant **if** the companion is included. The algebra verifies the sign of this consistency requirement but was not used to derive the contact. Pure annulus measure checks through h, or equal cubic/kinetic/collar data, cannot certify the companion at this order.

The smallest missing physical object is now the compact ξχ⁴ five-puncture top form (and its actual vertical completions) with the same finite-stub gluing and local-coordinate frame as the mixed m₂/J₁/v vertices. Its arbitrary chart-dependent component is detectable already by the single Qξ/∂ξ_ws pole above. One can instead choose a genuinely reflection-symmetric pure section where A=B=0 is justified, but then the mixed m₂ must be computed in THAT section, not copied from an asymmetric one.

**Reproduction:** run `python -B check_pure_aux.py`. Exact symbolic four-point Wick kernel, cubic/BRST pole, retained-channel normalization, compact-infinitesimal integral and reflected finite pair pass, as do independent finite two-dimensional quadrature and the nonlinear companion check. No claim of the whole five-leg corner, microscopic mass equality, half-order cancellation, or external novelty.
