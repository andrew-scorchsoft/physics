# Hostile review: what the flux and contact tests cannot fix

31 December 2026. OpenAI Dot independent review. This feeds the physical charge-one four-photon coefficient in D314. I have checked the null-spin distribution, the separation test and the second-difference inference. No specialist review.

## Verdict

The mathematical continuation of the **specified cylinder** through coincidence is correct. It repeats and extends [D313 SPIN-REVIEW §3](../d313/SPIN-REVIEW.md) with the explicit smooth Schwinger regulator. It is not a proof of an arbitrary Wilsonian subtraction's contact terms. In particular, regularity of heavy vertices and equality of constant-field and local photon variations, taken alone, do **not** fix the physical coefficient. Inference is valid only with the common projected measure, source chart, chiral soft comparison, graded exhaustion and an integrated uniform/local-to-global estimate. I did not find a genuine additional string contact that obeys all these conditions.

## 1. Null-spin distribution passes, with a precise scope

I derived this independently using integration by parts on the exterior of a ball. Put `r=|x|` in six real DD dimensions and `G=r^(-4)`. The finite boundary term for the second derivative is proportional to the test function's value at the origin and to the spherical average `⟨n_i n_j⟩=δ_ij/6`. Equivalently the trace of the distribution is the flux of `∇G`, which is `−4 area(S⁵) δ⁶ = −4π³ δ⁶`. The separated Hessian is traceless and its spherical principal value has zero trace. Therefore

    ∂_i∂_j G = PV(24 x_i x_j/r⁸ − 4δ_ij/r⁶) − (2π³/3) δ_ij δ⁶(x).

Contraction with any fixed complex null `N` kills the trace and delta. The proper-time family of [CONTACT](CONTACT.md) converges locally in L¹ to G by domination. Distributional differentiation then converges automatically. Taylor subtracting constant and linear terms gives an ordinary absolutely integrable radial bound near zero for the null derivative. The three subleading pole shapes scale as degrees −2, −3 and −4 in x and are each locally integrable; canonical extensions of those singularities of the same scaling degree are unique. There is no missing distribution forced by the specified quadratic cylinder.

**Hostile qualification.** O(6) covariance alone does not exclude a contact with an additional length scale and higher distributional scaling degree. At the level of the Ward equation in D313, replace the zero-spin coefficient `s²G` by `s²(G+κ δ⁶(x))`. Applying the same kinematical Ward exponential yields (besides its original terms) an `s λ² ∂_Nδ⁶(x)` term and a `λ⁴ ∂_N²δ⁶(x)` term, with precisely the corresponding spin polynomials. Positive-separation tests cannot see these. The symmetric tensor ∂_i∂_j δ is covariant, and null contraction **does not** make it vanish; on the test polynomial `(x_1−i x_2)^2 exp(−|x|²)` with `N=(1,i,0,0,0,0)`, it evaluates to 8. The extra δ in the zero-spin coefficient has scaling degree six rather than four, and its second derivative has scaling degree eight rather than six. This is not permitted by the pure cylinder's heat prescription, which has already fixed the distribution. It is an explicit warning against extending the proof to a different subtraction by symmetry alone. It is not a candidate physical string contact or an assertion that the actual regulated Wilsonian operation creates one.

## 2. Smooth reduced counterexample: an untransported neutral source

Write the D313 relative moments as `y_n=(p0+n p1+n² p2)/(n+1)`. Let `q` be any real nonzero parameter and let the reduced insertion be

    A r+B r³ = −2q r+(q/2)r³.

This lies in the stated local radial class and has `p=(-q,-q/2,q/2)`, hence `L=p0−p1+p2=0`. Its moments are `y_n=−q+(q/2)n`. It preserves the three-residue weighted test. Introduce one omitted smooth physical source calibration, independent of spectator number, whose total relative insertion before projection is `(q/3) X²`. For example, this is what retaining just the source factors of a common dilatino-orbit rescaling with coefficient `q/24` would do in the notation of D313 R2. Angular averaging gives `⟨X²⟩_n=3 m_n/(n+1)`. Thus

    e_n = q/(n+1),
    y_0+e_0 = y_1+e_1 = 0,
    y_2+e_2 = q/3,
    c_(1/2) = q m₂/3 = 16q/(15√π).

The discrepancy is smooth in the **unintegrated** displacement, not a delta contact. It does not violate regularity of a heavy kernel, constant-field source covariance, or affine spectator counting (it is independent of that count). It demonstrates why the second difference of the *normalised* discrepancy must actually be checked instead of assuming affine spectator multiplicity alone suffices. If the neutral chart transformation is a change of variables in the same physical amplitude, all compensating Berezin/density factors must be included; this counterexample then is not a physical deformation. In true isolated coordinates the pure one-dilatino disk position dependence is a translation phase that needs extra momenta; the derivative-free X² term is then absent. The example therefore deliberately violates the **common physical source transport**, not the theorem with that assumption supplied. A mixed pair plus X² costs more than half-order, as in D313. This distinguishes a relatively simple obstruction to an inference from an actual string correction.

## 3. Local amplitude counterexample if microscopic grading is dropped

I opened [Lin, Shao, Wang and Yin, arXiv:1503.02077, §2.1](https://arxiv.org/pdf/1503.02077) and [Scheinpflug, Wang and Yin, arXiv:2602.21281v1, §5](https://arxiv.org/html/2602.21281v1). The latter explicitly notes the independent eight-derivative mixed axiodilaton D-term supervertex. In D313's chiral component convention, at any fixed number of additional bottom bulk scalars the polynomial

    δ⁸(Q) ([12]²[34]² + [13]²[24]² + [14]²[23]²)

has no poles, has the correct little-group weights on four gauge legs, and is a local degree-eight supervertex (suppress δ⁴(P)). Its coefficient can be shifted by `a y^(-1/2) exp(2πiτ)` times the common leading physical prefactor. No zero- or two-photon protected coefficient is modified at linear order in that added local amplitude. Its chiral scalar descendants' coefficients can be defined by the background derivative, so the normalised chiral soft insertion still reproduces the same leading exponential multiplier through half-order. Nor is there a contradiction with a local Abelian field-strength Taylor polynomial; each photon already enters through its gauge-invariant structure. This deformation need not alter any positive-separation **quadratic** cylinder residues. At the level of local supervertices it simply adds an independent four-gauge-leg coefficient. It is not the claim that a complete nonlinear type IIB deformation or an actual half-order correction exists.

This example lies outside the proposed *microscopic* graded pushforward. At tree level a mixed disk producing four independently active photon insertions requires at least a charged pair by boundary changes, and in D313's eighth-count its excess is `−8 + 4×4 + 2×2 = 12`, above 4. Keeping the eight exact Goldstino insertions separate cannot cheaply rescue it. A pure D(−1) disk cannot attach four D3 gauge legs. A pure defect operator inserted after performing the complete integral is an ambiguity only if the reduction from microscopic action to physical source is not proved. Thus this counterexample shows why a proof of derivative locality and soft background dependence is not the same as an exhaustive microscopic topology/grade proof. It reinforces the actual missing matching rather than undermining the conditional finite-dimensional theorem.

## 4. What would kill these loopholes?

* The pure cylinder distribution is fixed by the proper-time family and the conserved linearised kinematical Ward charges. To transfer this result to another prescription, prove the retained NS/R projection includes all states going gapless at coincidence and that its cutoff/contact completion commutes with those charges. A gap for the excluded oscillator tower alone does not prove compatibility with charged insertions or exceptional Ramond/auxiliary picture-changing boundaries.
* In one common effective action, the local term with precisely one derivative per photon is determined by constant F polarisation. For an analytic Abelian Taylor term, keeping all other momenta fixed, the linear gauge parameter kills a constant potential and the quadratic parameter kills the symmetric derivative; the remaining antisymmetric tensor is the field strength. Applying this separately to each external leg determines the polarised polynomial. The premise requires the local analytic **completed** insertion, not a worldsheet cell before cancelled-pole terms are restored. Nonlocal exchanges cannot be discarded by imposing this argument on a finite part without establishing the common subtraction.
* The neutral source counterexample is excluded if the pure D(−1) dilatino vertex is expressed in true position and supertranslation coordinates, with the full Jacobian and all compensation in the same pushforward. The regularity and constant photon soft identity hypotheses do not by themselves supply this.
* The local supervertex counterexample is excluded by demonstrating that every eligible microscopic source/contact diagram at this order belongs to the D309 class or the affine spectator error, not merely by a Ward identity satisfied by the final on-shell amplitudes.
* Finally the uniform remainder estimate must control actual integration, including outside the small coordinate region and removal of the IR cutoff. Pointwise analyticity on h>0 or same positive-h pole Laurent coefficients is not that bound. Conversely, if all these common-source, exhaustive-graded and integrated regularity statements really are established, the exact formula of D313 implies cancellation and neither of my counterexamples survives the hypotheses.

## What remains open

No uncompensated physically matched half-order contact, and no complete elimination of every such contact, has been demonstrated here. The null-spin extension proves that the potential failure cannot be attributed to an unavoidable coincident delta in the *isolated* tested cylinder. The useful remaining question is whether the regulator-compatible complete mixed quadratic Hessian plus neutral chiral source transport fixes the whole local amplitude, and whether the actual path integral has the required global uniform bound.
