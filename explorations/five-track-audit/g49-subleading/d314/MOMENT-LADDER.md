# Higher differences of common radial corrections

This is a mathematical extension of the spectator diagnostics, not an arbitrary-instanton theorem. n is the source-pair count of the **charge-one** reduced model, not instanton number. For effective first-order radial insertion f and q(x)=f(√x)/√x, the normalised moment I_n is the mean of q under a unit-rate Gamma distribution of shape n+2:

    I_n = (1/Γ(n+2)) ∫₀∞ x^(n+1) exp(−x) q(x) dx.

At each step, integration by parts (when the boundary terms vanish) gives

    Δ I_n = (1/Γ(n+3)) ∫₀∞ x^(n+2) exp(−x) q'(x) dx.

By induction, for a finite integer m≥1,

    Δ^m I_n = (1/Γ(n+m+2)) ∫₀∞ x^(n+m+1) exp(−x) q^(m)(x) dx.

This requires sufficient weak derivatives, weighted integrability and vanishing endpoint flux in each integration by parts. Consequently an insertion with q polynomial of degree d drops from every difference of order greater than d, and |Δ^m I_n|≤sup |q^(m)| if the latter is bounded. If q has a nonnegative Laplace spectral representation q(x)=∫₀∞ exp(−sx)dμ(s), the moments and differences can also be computed without derivatives:

    I_n = ∫₀∞ (1+s)^(-n-2) dμ(s),
    (−1)^m Δ^m I_n = ∫₀∞ s^m (1+s)^(-n-m-2) dμ(s) ≥0.

The strict inequality holds if μ has nonzero support away from zero and the respective integrals are finite. For a signed spectral measure (as is plausible for a supersymmetric supertrace) no such sign inference is permitted. This gives one computational route for bounding omitted finite local corrections if the source matching produces a spectral representation with proved sign. The spectral sign cannot be assumed from positivity of the mixed annulus source-only coefficient. That sector has a different observable, and the physical transfer remains unproved.

The identities follow from standard integration by parts and the Gamma distribution; they support the exact residual criterion in [SPECTATORS](SPECTATORS.md). Their usefulness is diagnostic, not a claim of novelty. The general n relation cannot determine the all-charge amplitude, or the coefficients of interactions outside this common radial class.
