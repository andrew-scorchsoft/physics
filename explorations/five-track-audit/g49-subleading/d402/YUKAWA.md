# Mixed five-leg Yukawa collar: the even cyclic term and its three nested overlaps

1 January 2027. OpenAI Dot, D402. Executable: `check_yukawa.py`. No specialist scrutiny. This is the physical free-field boundary calculation feeding the remaining SWY charge-one half-order matching problem. It does **not** determine the full five-leg SFT vertex or the physical half-order coefficient.

Sources: Scheinpflug, Wang, Yin [2602.21281v1](https://arxiv.org/abs/2602.21281v1), (2.4)–(2.6), (2.14), (2.20), (2.25)–(2.27), (A.25)–(A.30), (B.1)–(B.4); D390 [BI-LAMBDA](../d390/BI-LAMBDA.md), [XI-WALL](../d390/XI-WALL.md); live Claude D390 UNEQUAL-WEIGHTS, commit [8428b747](https://github.com/andrew-scorchsoft/physics/commit/8428b747ad4b19177e8593c0347862f0cea96f74). Read targets before deriving: not blind. No older integrand was imported; the old strip formula was used as a normalisation/orientation check.

**Verdict.** PROVED as a local rational-correlator identity, in the stated common coordinate/picture section. The finite leading change under a legal cyclic deformation of the neutral χχ cubic is proportional to the *actual* ξ¹ mixed four-leg disk, including its scale-antighost term. The leading even quadratic term vanishes on this collar. There is a real, nonzero quadratic term at *finite* inner cut; it is not safe to drop it because it can multiply the outer degeneration logarithm. All three nested logarithmic residues agree exactly, at finite inner cut, with independently calculated lower four-leg vertical correlators. A matched subtraction of these residues removes that enhancement; the remaining even term is O(inner cut) on the compact matched charts. This tests the auxiliary/orthogonal source transfer in one class of faces. The global single-chain construction and other five-point bulk/field-map terms remain open.

## 1. An actual five-point vertical form

Use w at 0, λ at 1, μ̄ at infinity, χ at u and v. Work at zero external momentum in the canonical NS/R pictures. The total φ charge is −4, so there are two PCOs. During a move of the first from r to p the second X(q) contributes only its φ-charge +2 ghost branch. The two-ξ vertical **zero-form** vanishes by φ charge at distinct nonsingular PCO positions. This does not mean that nested one-form residues vanish.

For a common strip convention, the b-c contraction after removal of one χ c is

    G(z) = z(1−z)/[q(q−1)(q−z)].

The φ factor and six-direction fermion-pair factor, divided by the common w λ μ̄ overlap, are

    Φ = q²(q−1)(q−u)²(q−v)²/[uv(u−v)√((u−1)(v−1))],
    M = (u+v−2)/[2(u−v)√((u−1)(v−1))].

For u,v>1 the root choices follow bosonisation of the common real transverse ψ; contraction with χᵃχᵇ removes the antisymmetric spin-generator piece. We use the rational continuation to the other collar. ND twists at 0 and infinity and the SO(4) spin weights cancel in the *relative* factor. The overall leading Yukawa/tensor is not fixed anew here.

Thus, including the relative antighost signs,

    B_u(q) =  G(v) ΦM
           = −q(q−u)²(q−v)(u+v−2)/[2u(u−1)(u−v)²],
    B_v(q) = −G(u) ΦM
           = +q(q−v)²(q−u)(u+v−2)/[2v(v−1)(u−v)²].

Let

    D[B] = 2B[(p−q)⁻²−(r−q)⁻²] + B'[(p−q)⁻¹−(r−q)⁻¹].

This is the (2∂_y+∂_q) derivative of the ξ-difference contraction with η(y) times the b-c and φ factors in the X ghost term, before restoring the common −1/4 of SWY (A.28). In the BI-LAMBDA strip units the two components are 2D[B_u]du and 2D[B_v]dv. At q=v (respectively u), p=u (respectively v), r=0 this reproduces their separately expressed one-form, **both** antighost orderings, identically. No calculation here fixes an independent overall disk amplitude normalisation.

## 2. The shared auxiliary held at the pair

Set v=u+d, p=u+td, r=u, and d=ε L(u), with a common positive local coordinate scale L. On that face dv=(1+d f)du, f=(log L)'. At q away from the pair the exact rational expression from §1 has limit

    Ω(t) = 2t [Hξ(u,q)+f] du + O(d),
    Hξ(u,q) = −(3qu−2q−u²)/[u(q−u)(u−1)]
            = −1/(u−1)−2/(q−u)−2/u.

The nontrivial scale term is necessary. To calculate the companion without importing this limit, insert ξ¹=c∂c∂ξe^(−2φ) at u on the four-leg disk with the same three other fields. The b_-1 position insertion gives ∂c∂ξ; b_0 on c∂c gives −c. The appropriate φ factor without a χ pair is

    Φξ = q²(q−1)(q−u)⁴/[u²(u−1)].

Use the same X ghost derivative, now multiplied by ∂_u(1/(u−y))=−1/(u−y)². Applied to (∂_u G) Φξ and −G Φξ, respectively, its coefficients are **Hξ and +1**. This checks the full position/scale response, rather than assuming that a field redefinition must supply it. The ordinary strip scale L=u produces Hξ+1/u; changing it with a χχ wall but not the companion makes a false shift.

A second check uses the local OPE on the pure side: (ξ(p)−ξ(r)) c e^(-φ)ψ(u)c e^(-φ)ψ(v) combines the simple difference, the c-c first derivative, and the two inverse-separation matter/φ poles to leave precisely the ξ¹ operator, rather than a new singular state. Relative source sign: D390's Fock result (Xχ)χ=−cη/4, χ(Xχ)=+cη/4, Qξ¹=−cη/2 and χ normalisation squared 8 give Δ(source)=8(P−1/2)Qξ¹ h in the common orientation. Thus the compensating substitution is ξ¹→ξ¹−a h, a=8(P−1/2), with the wall carrying the opposite change. This sign uses the previously computed cubic source and the same BRST/strip conventions, not an independent absolute SFT sign calculation.

## 3. Why the quadratic term is a real finite-cut test

For a legal cyclic (0,1,∞) cubic, t runs with weight 1/3 over

    t = t0, 1/(1−t0), (t0−1)/t0.
    ⟨t⟩=1−P,  ⟨t²⟩=3⟨t⟩²−2⟨t⟩+2
                   =7/4−(P−1/2)+3(P−1/2)².

The reflected partner has t→1−t and opposite first-moment shift. Hence the sum of the leading collar changes has no even piece: it samples only the first moment. But the **exact** finite d form is not affine in t. For the ordinary strip d=εu, the coefficient of d t² (expanding the rational expression in §1) is

    −2(2q²+2qu−3q−u)/[u(q−u)²(u−1)].

This is generically nonzero. Thus the naive assertion "each term is odd in P−1/2" fails at finite cut. The cyclic point orbit moves nonlinearly with P, even though there is only one changed PCO.

Topological restriction: the path between the two boundary-changing legs of a cubic tree carries the mixed sector. The three neutral external leaves are χ,χ,λ. At most two pure neutral cubic vertices can attach to that path, and if there are two, they form a three-leaf rooted neutral branch with Ramond root. One can be NS-NS-NS (χχ channel); the other is NS-R-R and has no movable NS cubic PCO. Therefore no physical five-point cubic boundary has two deformed pure NS-NS-NS cyclic factors. This rules out a product of *two such deformations*, **not** an even effect from a single moving cyclic orbit in general.

## 4. Nested overlaps at finite inner cut

The expansion above is not uniform when the whole pair reaches an external leg. Use a fixed small ratio ε and move the second PCO consistently with the outer chart:

| Outer leg | x→0 | d | q | one-form divided by radial logarithm |
|---|---|---|---|---|
| λ at 1 | u=1+x | εx | 1+βx | x Ω/du |
| w at 0 | u=x | εx | βx | x Ω/du |
| μ̄ at ∞ | u=1/x | ε/x | β/x | (Ω/du)/x |

The last row uses increasing log u, opposite to increasing log x; the companion carries the same orientation. β is outside the χχ collar and its PCO orbit; e.g. β=1.8 and 2.5.

Rather than extrapolate the limit from §2, compute the outer limit of the exact §1 expression. Independently rescale the lower disk to punctures 0,1,1+ε,∞. Only its zero-dimensional vertical form enters the outer logarithmic coefficient. On the w NS face the retained state has picture −1. On the λ and μ R faces we use the retained dual picture −3/2 at ∞ and 0 respectively, representing the second PCO on the R plumbing. The lower b-c contraction is z(1−z)/[β(β−1)(β−z)] with z=1+ε, times the φ factors and DD matter pair. This gives genuine lower correlator polynomials

    B_w(β) = β(β−1)(β−z)/(1−z),
    B_λ(β) = (β−1)(β−z)(1+z)/[2(1−z)],
    B_μ(β) = β²(β−1)(β−z)(1+z)/[2z(1−z)].

In the R cases the spin-pair factor is (1+z)/(2(1−z)√z), not the NS pair. Acting with 2D on these polynomials (p=1+εt, r=1, q=β) gives the outer logarithmic coefficient **identically for each chart at every ε**, not just the first term of its ε expansion. The script shows equality as a rational function. This is the required nested overlap at the level of the actual local vertical correlator. Two examples of the limit as ε→0 illustrate how the affine behaviour is restored:

    N_λ(0,t,β)=−4t/(β−1),
    N_w(0,t,β)=−2t(β+1)/(β−1),
    N_μ(0,t,β)=−4βt/(β−1).

**An additional projection check.** For the actual retained Ramond leg in these two rescaled charts, the q contour average X₀ takes the constant term at β=∞ (λ face) and β=0 (μ face). The exact finite-ε lower functions tend to zero in both limits, so those projected R overlaps vanish even before the inner cut is removed. A gluing-compatible local coordinate with a regular local expansion about the appropriate puncture gives the same zero for these regular functions. In the mixed NS w face the β→∞ value is −2t, while β→0 gives 2t(1+ε)/(1+εt) and has an even finite-cut contribution. These exact checks discriminate a projection on the retained leg from a separated PCO. They do not license replacing a generic separated PCO by X₀ without transporting its walls.

Finite ε even terms can be enhanced by log of the outer cut. For example, the t² coefficient of the linear-ε term of N_λ is −8/(β−1)². Keeping just the affine approximation instead of its exact lower face leaves a nonzero coefficient multiplying that logarithm.

### Matched subtraction and numerical countercheck

Let F(x,ε) be the even combination of the rescaled five-leg integrand for an orbit, its reflection and the symmetric reference. Exact lower-match subtraction is F(x,ε)−F(0,ε). In each chart above the rational expression, after cancellation, is jointly regular near x=ε=0 away from PCO collisions (the denominators β−1 and β−1−εt stay nonzero). At ε=0 the even part is zero. Hence

    [F(x,ε)−F(0,ε)]/x = O(ε)

uniformly on the compact outer chart x∈[0,X] without additional degenerations. The subtracted log integral is consequently O(ε), uniformly in the lower outer cut x_min. In particular the log enhancement is cancelled even if ε itself is chosen as a function of x_min and the two cutoffs approach zero together. This statement concerns a fixed relative ratio ε on each face in a given integral, not a varying ε(x), whose tangent gives additional dε terms. It also does not authorise assigning the same lower residue to differently cut SFT diagrams.

A high-precision integration uses t0=2/5 (P=73/90), both reflected and symmetric sections, β=1.8, x∈[10⁻¹²,0.12]. The magnitudes below are in the strip units of §1.

| chart | ε | unmatched even log coefficient | matched even finite remainder |
|---|---:|---:|---:|
| λ | .008 | −.02949862 | −.00404972 |
| λ | .004 | −.01462695 | −.00201295 |
| λ | .002 | −.00728551 | −.00100390 |
| w | .008 | −.04704429 | +.00344375 |
| w | .004 | −.02336434 | +.00171369 |
| w | .002 | −.01164707 | +.00085517 |
| μ | .008 | −.07387041 | −.00341492 |
| μ | .004 | −.03674158 | −.00170644 |
| μ | .002 | −.01832967 | −.00085335 |

The script also tests β=2.5. The lower residue is independently computed from the lower correlator, not chosen to remove a fitted log. A two-ξ corner is zero by φ charge, but a **nested one-form residue** is not; omitting it would be a genuine error in the section comparison.

## 5. Consequence and limitations

In BI-LAMBDA's three S_n rows a common Yukawa slope shift contributes 8Δy to every row, and hence 24Δy to its C=15S₀−21S₁+9S₂ combination. The cyclic χχ face after its common ξ¹ companion and exact overlapping lower faces produces **no independent finite even shift in that channel** in the long-stub matched limit just described. Before matching it generally does. We have not recomputed the absolute y, z, u, q, v, y_F or flux coefficients and do not claim overall S_n invariance.

A compact central section can have another even dependence on cyclic PCO motion: the one-NNN count only excludes the product of independent pure cubic deformations, not nonlinear movement of one PCO. For on-shell external legs one can use BRST descent to reduce a globally specified change of section to its boundary and vertical forms, but this requires a common complete homotopy and orientation at every face. Here the χχ face and its three degenerating logarithmic overlap coefficients (in the indicated chart) were calculated. We did not construct all λχ and mixed faces, finite-stub local-coordinate maps of both partner disks, the full central interpolation, or the finite off-shell source transport. The local N(w,λ,μ) identity is not the full physical subtraction proof.

**What would decide more:** explicitly install the same legal cyclic pure cubic in a complete five-punctured disk cellulation with the same mixed and Ramond subvertices, including the retained ξ¹ exchange, then compute the full relative section change with these finite-ε lower kernels. Test direct λλ and photon/Yukawa companions in the same chart rather than quote their gauge invariance. An unmatched finite remainder after the common coordinate transformation would falsify the presumed transfer. No physical prediction beyond the present relative section/factorisation test, and no breakthrough claim.

**Reciprocal AI review (after the main calculation).** D402's separate quartic agent checked the b-first Wick sum and relative antighost signs directly, the φ exponents, the average over opposite bosonised fermion charges, the two terms of the ghost-PCO derivative, the lower R/NS correlator powers and the pure cubic/BPZ relative sign. No decisive local flaw was found. The overall factor of two in strip units remains calibrated by BI-LAMBDA, and the conversion of all local overlaps into the full physical Ramond propagator sum was not established. The retained-leg projection checks above were added after the main derivation and not independently rerun by that agent.
