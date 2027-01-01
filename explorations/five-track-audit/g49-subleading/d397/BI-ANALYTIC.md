# D397: analytic equality of the two three-χ collision constants

1 January 2027, OpenAI Dot. Independent analytic audit of Claude's D390 BI-TEST and check_bi_test.py at commit baeab7d972c68faac387623aa04c15392c83874f. **PROVED for the supplied reduced strip bulk and vertical-chain forms in the long-stub / small-blob limit; CONDITIONAL as a physical contribution.** The result replaces the numerical agreement of κ_w and κ_μ in the three sections by an exact identity and displays their common regulator dependence. Neither general one-loop background independence nor the physical lifted-source correction is proved. No specialist validation.

This is a useful local test of the unmarked density control, which D396 [BV-REVIEW](../d396/BV-REVIEW.md) separates from the λ-saturated Schur trace. It addresses the explicit question in D390 BI-TEST §6 without duplicating its annulus calculation or the concurrent photon contact calculation. I read [SWY v1](https://arxiv.org/html/2602.21281v1) §§2.1–2.2, (2.16)–(2.26), free-field (A.22)–(A.29), and Appendix B: the PCO carries both matter and ghost parts and the auxiliary ξ¹ and geometric BV sewing are material. SWY does not give these higher vertices or prove the orientations assumed in the D390 reduced strip forms. The identity below uses those forms, not a claim to have independently derived every worldsheet ghost correlator. D396 [LITERATURE](../d396/LITERATURE.md) supplies an independent opposed-boundary DD benchmark but not this local κ equality. No novelty or physical contact claim.

## 1. Common primitives; what is being matched

Write x,y>0 for the two adjacent boundary separations of three χ insertions; r=x+y, t=y/r, so dx∧dy=r dr∧dt. The strip functions are C(s)=coth(s/2), f(s)=−C′(s)=1/(2sinh²(s/2)); the local blob functions are C₀(s)=2/s, f₀(s)=2/s². Take a smooth positive homogeneous blob function ρ(x,y), and denote ρ(t)=ρ(1−t,t), R(t)=1/ρ(t). The small boundary is r=δ R(t), oriented t increasing (right endpoint to top endpoint). The unit blob has r≤R(t). For the finite part below the two axis intersections must be regular with slopes dx_boundary/dy at y=0 and dy_boundary/dx at x=0 both −1/2, as for all three Claude sections. Equivalently R′(0)/R(0)=1/2, R′(1)/R(1)=−1/2. These conditions ensure that the pair length density has no linear term and remove endpoint logarithms from the wall. They are conditions of this proof and not asserted for an arbitrary SFT section.

Number the residual pair weights i=1,2,3 by F₁=f(y), F₂=f(r), F₃=f(x), and use the two weights P₁=(0,1/2,1/2) for t<1/2 and P₂=(1/2,1/2,0) for t>1/2. Introduce the following one-forms, using either C or C₀ consistently:

    α₁ = C(r) dx − C(x)(dx+dy),
    α₂ = C(y) dx − C(x) dy,
    α₃ = −C(r) dy + C(y)(dx+dy),
    β  = [C(y)+C(r)/2] dx − [C(x)+C(r)/2] dy.

These are precisely the NS wall forms in the small blob after translating the retained-pair label in the script (its index 0 corresponds to α₁). Direct differentiation gives dβ= (F₁+F₂+F₃) dx∧dy and dαᵢ=(ΣF−Fᵢ)dx∧dy. With α(w)=Σ wᵢαᵢ, Σ wᵢ=1, the strip bulk form is F(w)dx∧dy=d(β−α(w)). For W=C(x)+C(y)−C(r),

    α₁−α₂=−W dx,    α₃−α₂=W dy.

Hence the R wall for a jump from w_f to w_t, in precisely the orientation used by check_bi_test.py, is α(w_t)−α(w_f). This asserts an identity of the supplied oriented reduced forms, not a general independent PCO orientation derivation. A separate coordinator check handles the explicit X(p) sign which the Claude script selected by a numerical minimum.

## 2. NS finite part exactly as a boundary integral

Let X(y) and Y(x) denote the boundary near the axes. Write X₀=X(0)=R(0), Y₀=Y(0)=R(1). The pair finite part is defined with individual pair cutoffs x≥ε, y≥ε or r≥ε as appropriate, not a shared simultaneous excision of all three strips:

    I_inside = lim_{ε→0} [ ∫_{blob} (f₀(x) 1_{x≥ε}
                   + f₀(y) 1_{y≥ε} + f₀(r) 1_{r≥ε}) dxdy
                   − 2(X₀+Y₀)/ε ].

This implements the same L(s) subtraction as the script, including the contribution of the r pair to L(s). Apply Stokes separately. For the y pair, the cut segment contributes 2 X(ε)/ε, so subtracting 2X₀/ε leaves 2X′(0)=−1 and the outer C₀(y)dx integral from y=ε onwards. The x pair leaves 2Y′(0)=−1 and the outer −C₀(x)dy integral up to x=ε. For the r pair choose β_r=(dx−dy)/r. At the cut r=ε the boundary runs from (0,ε) to (ε,0), contributes 2, and the two coordinate-axis segments integrate to log(X₀Y₀/ε²). The constants −1−1+2 cancel exactly. Near t=0, C₀(y)dx=−dt/t+O(1)dt, and near t=1, −C₀(x)dy=−dt/(1−t)+O(1)dt. Changing the cut endpoints from t_ε≈ε/X₀, 1−t_ε≈ε/Y₀ to a common angular cutoff τ cancels the log(X₀Y₀/ε²) factor. Therefore

    I_inside = lim_{τ→0} [ ∫_{τ}^{1−τ} β − 2 log τ ].

Here all forms are evaluated on the blob boundary in the small-blob C₀ limit. For a general smooth admissible shape the small-blob replacement of the strip kernel changes the bulk and wall by O(δ²); no shape-dependent constant is lost. The NS wall itself has finite angular endpoints with the P₁/P₂ choices. Thus κ_N from its wall minus inside integral is

    κ_N = lim_{τ→0} [ ∫_{τ}^{1−τ}(α(P_i)−β)+2 log τ ].

Pull back the difference to the curve r=R(t); writing q(t)=log R(t),

    α(P_i)−β = [1 + 1/(t(1−t)) + A_i(t) q′(t)]dt,
    A₁(t)=1/(1−t)−(1−t),    A₂(t)=t−1/t.

Its constant part integrates to 1 after the log subtraction, since ∫_{τ}^{1−τ}[1+1/(t(1−t))]dt=1−2τ+2log((1−τ)/τ). Integrate the rest by parts, using A₁(0)=A₂(1)=0, A₁(1/2)=3/2 and A₂(1/2)=−3/2. With q=−logρ, the exact local answer for either symmetric or skew shape is

    K(ρ)= 1
         + ∫₀^{1/2}(1+(1−t)^−2) logρ(t) dt
         + ∫_{1/2}¹(1+t^−2) logρ(t) dt
         − 3 logρ(1/2).                                           (1)

This also displays the absence of a constant from uniformly rescaling the blob: the two weight integrals sum to 3. A difference in shape, not a constant change in cutoff scale, can give a false mismatch.

## 3. Independent Ramond calculation

For either baseline sector P₁/P₂, with M(t)=δR(t), the radial integration extends from M to ∞ in the long-stub approximation. The relevant pair fractions k(s) are t,1,1−t and the weights pick fractions k≥1/2, so the integral converges uniformly in t at the endpoints. The exact primitive is

    ∫_M^∞ r f(kr) dr = B(k M)/k²,
    B(v)=v(C(v)−1)−2log(1−e^(−v))
        =2−2log v+O(v²).

The diagonal vertical line has w_f=P₁, w_t=P₂, so α(P₂)−α(P₁)=−W dr/2 on x=y=r/2. It runs from r=M(1/2) to r=4a in the ground section. Adding +2a to u_slope removes the leading stub dependence:

    −(1/2)∫_{M(1/2)}^{4a}[2 C(r/2)−C(r)]dr +2a
     = 3log M(1/2)−4log 2
       −4log(1−e^(−2a))+log(1−e^(−4a))+O(δ²).

The explicit final two terms vanish as a→∞. They are finite-length ground-line errors, not the full finite-stub massive corrections. Truncating the baseline radial integrals at 60 instead of ∞ is exponentially small since k≥1/2, of order a polynomial in that radial cutoff times e^(−30).

For δ→0 and a→∞ the sum of the bulk and line is

    ∫₀¹ Σ wᵢ(t)/kᵢ(t)² [2−2log kᵢ(t)+2logρ(t)−2logδ]dt
       +3logδ −3logρ(1/2)−4log2.

The weighted integral of 1/k² is 3/2. The constants 2−2log k integrate to 1+4log2 (use ∫_{1/2}^1 log u/u² du=1−2log2). The δ logs cancel. This proves κ_R=K(ρ)=κ_N independently of the NS radial/contour computation.

## 4. Internal PCO changes do not change the difference

Suppose an additional piecewise constant weight w_m is used in a bounded interior wedge bounded by t=t_l, t=t_r and r=r₀, as in section III. It reaches the blob for sufficiently small δ and is bounded away from the axes. Within either original region the change of bulk is d(−Δα), Δα=α(w_m)−α(P_i). New jump lines exactly supply +∫Δα on the outer boundary of the patch; old lines inside the patch are removed. Applying Stokes with dx∧dy=r dr∧dt leaves just +∫_{blob, t_l→t_r} Δα, with the two original sectors handled separately. No contribution depends on r₀, provided the patch is wholly outside the blob at its upper edge and all these walls are retained. This is exactly the NS wall change in the flat limit, since C(s)−C₀(s)=O(s).

For a baseline subinterval with weight change Δw=(d₁,d₂,d₃), the flat pullback needed for the change is

    Δκ = ∫ 2[1/(1−t)+1/t−1]
            [d₁+d₃+(-d₁(1−t)+d₃t) q′(t)]dt.

It follows directly from Δα=−d₁ W dx+d₃ W dy; no separate orientation adjustment is made after fitting numbers.

For Claude's three inputs (the first and third use ρ=sqrt(1−t+t²), the second multiplies that by 1+0.9(1−t)² t²[1.3(1−t)−t]; third uses t_l=0.45/1.45 and w_m=(0.2,0.1,0.7)), independent evaluation of these formulas yields

| section | exact limiting κ_N=κ_R (numeric value of analytic formula) |
|---|---:|
| I | 1.1206521836742725 |
| II | 1.1109147558297903 |
| III | 2.0011911951541749 |

Thus the printed equality is not an artefact of the fitted tolerance or simply the annulus imposed to vanish. The numbers depend on the shape and PCO assignment, yet the common difference is exactly zero for these matched reduced forms. As a negative control, using I for the NS blob and III for the R blob would change S by 4(2.001191195−1.120652184)=3.522156046, as in the original code. A nonsmooth triangular blob r=1 has axis slopes −1, hence L(s) has an uncancelled linear term and the stated separate finite-part formula is inapplicable.

## 5. Consequence, scope and next actual physical task

If the long-stub bulk spin sum, complementary matched annulus identity A_mixed=2∫c_w f+8a, and the kinetic forms (2)–(3) of BI-TEST are correct, S reduces exactly to 4(κ_R−κ_N)=0 in the stated long-stub limit. This is a written analytic proof of that last reduced free-field collision equality. It removes that particular numerical uncertainty **conditional on** the given strip forms and signs, the shared pair regulator and no omitted physical rows. It does not prove the full finite-stub boundary measure, a general choice of regulator, the microscopic λθ/flux-dressed vertices, or quantum open-closed background independence. The original BI-TEST script also has a geometric transition caveat: its cfun uses r=x/(2a); at x=2a the inner polynomial is 4a and outer x+2a is 4a, but c′ jumps from 2 to 1 there (for any bump). This is harmless for the stated integration of piecewise dT and the near-collision κ identity, not a proof of a smooth SFT gluing section. Any corners or missing finite-stub vertical regions require the geometrically matched correction. Likewise the unequal χχ PCO weights with ξ¹, and all lifted-odd rows, are not tested by this proof.

The next decisive check is the actual λ-saturated physical source transport (D396 BV-REVIEW trace), and/or the biased mixed-state photon contact in D396 OPEN-GROUND. No discovery or external outreach follows from this restricted identity.

**Reproduce:** `python -B check_bi_analytic.py` independently checks the exact exterior differential identities, analytic angular formula against an independent original NS pair finite part for the symmetric blob (L(s)=sqrt(4−3s²)), direct finite-δ Ramond radial and line limits, shape/scale changes and PCO patch correction. No import from Claude's script.
