# D362 — first derivative of the actual D360 regulated lattice remainder

This is an independent follow-up to the provisional D360 LATTICE formula, not its degree-eight cancellation. It computes the first higher-derivative coefficient before removing the inner-line cutoff and demonstrates why a zero at fixed area is not a uniform small-area estimate. The provisional input was read from the live branch at commit 305aa902daba6f40d7f8c7961f0dbc3db53f55f3, not changed.

Use D360's quadratic reconstruction
    Σ_{S=s,t,u} [S⁴ B(S)²/4 + S²(O(S)−J²)]
with the common λ³ δ⁸Q suppressed. At c,d≥ε>0, no cutoff on α,β, define u=α+β, g=cd/(c+d), R=u+h+g, and G as in D360 LATTICE. The actual p8 cancellation is O(0)=J². For the next coefficient, differentiating S before setting S=0 gives
    O'(0)=−∫ dα dβ dc dd αβ ∂h²[G(U)/R] at h=0.
The h-dependence is solely through u+h, so ∂h²=∂α∂β on G/R. Integration by parts twice (first α then β) yields
    O'(0)=−∫ dc dd dα dβ G(U)/R
          =−∫ dc dd du u G(U)/(u+g).
The result retains the full compact Gaussian trace. No new forward-tree assumptions were added; the equation is conditional on the D360 reconstructed integrand and its common cutoff. In particular it is not obtained by dropping the contact term. The derivative of J² is zero. Chain S⁴ log² S begins at higher degree than S³.

## Boundary control at fixed cutoff

The same heat-kernel bound used for G in D360 (with c,d≥ε and positive v,y) gives G/R≤C (c+d)^−2 (u+g)^−3. The αβ boundary terms vanish since G/R is O(u^-3) as either outer parameter tends to infinity, with its derivative O(u^-4); the α or β factor vanishes on the opposite boundary. After integrating u,
    ∫₀∞ u/(u+g)^3 du = 1/(2g).
The remaining bound is C/[2cd(c+d)]. Its integral over [ε,∞)² is finite: use symmetry d≤c, then ∫ε^c dd/(c²d)≤log(c/ε)/c². For taking the first S derivative through the regulated integral, differentiating exp(−S αβ/R) and ∂h² introduces at most an additional R relative to the zero-order bound; for Re S≥δ|S| the remaining dimensionless powers of Sαβ/R are absorbed by exponential decay. This supplies the same integrable majorant uniformly for S in that sector through zero. Thus the first one-sided Euclidean derivative exists, including both KK zero modes. This is stronger than merely formal differentiating a loop integral with massless threshold.

## Nonzero Fourier mode and nonuniform small area

For each total charge k≠0 the Poisson formula in D360 LATTICE is positive in every Schwinger cell, since it is a sum of strictly positive exponentials over n,w with n·w=k. Integrating the strictly positive charge-k component of G/R therefore gives O'_k(0)<0 in this regulated representative, for every k. In particular the first higher-derivative four-photon polynomial is
    λ³ δ⁸Q (s³+t³+u³) O'(0) = 3 λ³ δ⁸Q stu O'(0),
nonzero for generic s,t,u and nonzero charge. This is **degree ten**, not the sought degree eight. It would be invalid to count it as a half-order contribution at degree eight.

To see scale dependence, with ε/v held positive fixed rescale all four Schwinger times by v. The lattice masses scale as v^-1 at fixed shape; det U scales as v², G as v^-4, and R as v. The four parameter integrations cancel v^-4. Therefore O'_k(0;v,ε/v) = v^-1 O'_k(0;1,ε/v). The dimensionless coefficient is finite and strictly negative. Keeping λ and shape fixed, even after the exact p8 cancellation the next coefficient is not bounded uniformly as v→0 in this regulated local model. This is direct evidence of nonuniformity in the actual graph representative, rather than an arbitrary function counterexample. It does not quantify the removal of ε: subgraphs may diverge at c,d→0, and finite matching of degree ten itself is not controlled. It does not show that resumming the higher derivative terms changes degree eight, or that the physical IIB limit is divergent.

For a narrow useful direction, the exact signed integral and v scaling give a check for any claimed uniform completion. A proof of the physical p8 result needs a uniform small-area analytic remainder *after* matching all local and omitted-spectrum terms, not merely the fixed-area derivative at zero. Reproduce the elementary integration, boundary exchange and scaling with check_next_derivative.py; no specialist review.
