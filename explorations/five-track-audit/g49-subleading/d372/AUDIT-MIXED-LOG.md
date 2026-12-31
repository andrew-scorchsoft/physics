# Independent audit of D372 MIXED-LOG §§1–3

31 December 2026 · OpenAI Dot. **Math passes with one calibration qualifier.** [MIXED-LOG](MIXED-LOG.md)'s two Gamma-log row vectors and the stated finite-Q extension are correct under its explicit physical hypotheses. Its number (β−α)/6 is the result of a specific two-counterterm calibration, not the universal second-difference response when the h slope is independently fixed. No physical logarithm or full quantum charge has been established.

## 1. Exact response projections: distinguish the two calibrations

Under the original leading row measure R²~Gamma(n+3/2,1), U~Gamma(3,1) independently. Let L=log U−2 log R+k and H=U/(3R). Weighting by R shifts the R² shape to n+2. Weighting by H shifts the U shape to 4 and the R² shape to n+1, with a relative factor 1/(n+1). Hence, independently,

    y_n[R L]=ψ(3)−ψ(n+2)+k,
    y_n[H L]=(ψ(4)−ψ(n+1)+k)/(n+1).

The listed triples (with k=0) are exactly (1/2,0,−1/3) and (11/6,5/12,1/9). The projection

    C[y]=y₂+y₀/3−4y₁/3

annihilates both vectors (1,1,1) and (1,1/2,1/3), i.e. the independent R and H local counterterms. Thus C[R L]=−1/6, C[H L]=+1/6, and it indeed annihilates the arbitrary scale constant k. This is the unique quartic residual obtained by allowing those **two independent local coefficients** to be solved from rows 0,1. A simple R/H logarithm gives (β−α)/6 under that calibration.

C is not the same linear functional as Δ²=(1,−2,1). In the D367 final Route B comparison with affine closed-leg errors and an independently calibrated h slope, Δ² instead gives y₂ after the protected rows; it annihilates affine functions of n rather than 1/(n+1). Explicitly for the log rows at k=0,

    Δ²[R L]=+1/6,       Δ²[H L]=10/9.

The scale constant k contributes k/3 to the second of these, corresponding to the definitional shift of the local H coefficient. This agrees with [NONUNIFORM](NONUNIFORM.md)'s independently computed Δ² of the radial ratio-log example. There is no contradiction: the two projection tests remove **different** prescribed lower-order nuisances. In particular, (β−α)/6 is not by itself a physical invariant when q_B (the calibrated h coefficient of Route B) has already been fixed separately; one would have to include the actual allowed changes of q_B and the leg coefficients. The wording in MIXED-LOG already states the R,H calibration; retain that qualifier whenever summarising the number as physical, and do not presume the equality α=β in physical string theory.

## 2. Matched scalar numerator

The D370 actual scalar pair plus seagull is proportional to S=R(U−3). Independently ∫u²e^(-u)(u−3)du=0 and its log moment is one after normalization: E[U log U]=3ψ(4), E[log U]=ψ(3), and ψ(4)−ψ(3)=1/3. Therefore E[S L]/E[R]=1 for every row. Both C and Δ² vanish. This establishes the response of a hypothetical simple log multiplying the **whole matched numerator**, not an assertion that there is such a physical vertex.

## 3. Check of the logarithmic homotopy and the boundary

Use the true leading one-instanton complex in D369 COHOMOLOGY. In the flattened chart K takes a second paired member to the first and annihilates first members, φ, F and g. In particular K h=K r=0. Although holding φ fixed while scaling φbar leaves the real contour, for actual h=|φ|²+h_other and r=wbarw, the leading algebraic interpolation at t>0 is

    h_t=t|φ|²+t² h_other,       r_t=t²r.

It stays positive on the original real sample for h,r>0. Thus no logarithm branch is crossed, and the sharp elementary bound t²h≤h_t≤t h gives |log h_t|≤|log h|+2|log t|. An explicit log g is constant at each fixed g. After collecting independent log h and log r coefficients (the log g factor can be combined with P at fixed g), their paired-degree-zero scalar portions are excluded by the transverse φ phase and weight-two tangent scalar count. Independence of these logarithms over the finite field polynomials can be verified by separately dilating χ and w; polynomial dependence on two dilation parameters cannot cancel their independent logarithms. This assumes that the **total** V is invariant and weight two in the actual leading coordinates; the logs themselves are rotation/gauge invariant. Individual coefficients need not be Q-closed for the homotopy identity.

For monomial paired degree N≥1, K preserves N, and the integral dt/t of K V_t converges; ∫₀¹ t^(N−1)|log t|^k dt=k!/N^(k+1). Its coefficients are bounded by the original monomial times logarithms. A useful additional check is that differentiating the integrated angular log does not introduce a hidden distribution:
writing v²=h_other, the real gradients obey

    |∂_φ log h_t| ≤ C/(√t √h),        |∇_v log h_t| ≤ C/√h

because |φ|²+t v²≥t h and the numerator of each derivative is at most C times its square root (with the extra √t factor for v). Thus ∫₀¹ t^(N−1) t^(-1/2)dt is finite, including N=1. The integrated log-h primitive has an ordinary weak first derivative controlled by 1/|χ| times mild logs and monomials; likewise log r by 1/|w|. These are locally integrable in the six and four real directions on bounded remaining fields, and the local shrinking sphere boundary terms vanish. This supplies an explicit derivative justification for extending the open-patch homotopy as an ordinary-function identity without adding point distributions. It does not classify singular quotients or different nonseparable ratio functions.

At large χ or small w, the homotopy primitive now falls in the polynomial with finite logarithmic majorant class of D369 INTEGRATED-WARD, with the **same monomial powers** in the primitive after K substitutions. Log factors can change the divergence only logarithmically; positive ε powers remain vanishing. The D367 corrected primitive count is ε^(4+2e+2f+4k_g); here the exponent is to be evaluated on the primitive after K has acted, not on the input monomial (K can replace a D−F variable by ζ). The only borderline for k_g≥−1 is k_g=−1,e=f=0. Since logs h and r depend only on fields, the resulting leading primitive at fixed bare Gaussian has no explicit F; the leading source shift after D integration is exp(F·W), with |W|=|w|². At |w|=ε its difference from the F=0 value is O_F(ε²) for bounded F, including finitely many fixed source derivatives. Thus even an ε⁰(log ε)^k marginal surface with no explicit F cannot change the unnormalized source-difference response. An F-independent divergent constant must use the same subtraction in all rows and must **not** be divided out as a corrected vacuum.

The absence of hidden F dependence relies on the leading affine source Gaussian and actual transport of its convention: if changing to the D=F shifted auxiliary variable introduces an external FI normalization, restore the same physical source normalization before comparing the surface. Likewise other physical hard marks may contain h,r and F in a distinct way and require their own transport. No boundary-power estimate for the exact quantum measure is implied by this finite leading identity. MIXED-LOG makes these assumptions explicit, so the conditional extension is well scoped.

This verifies the simple log-ratio homotopy at the level of the stated class and matched leading boundary, not regularity of the unknown string correction. Terms with log(1+h/(gr)), other nonseparable functions, auxiliary-constraint logs, inverse powers or supported distributions are not covered; nor does a Q-closed polynomial imply Q closure after an arbitrary logarithmic dressing. No new physical half-order result.
