# D330 supplemental: logarithmic failure on a restricted coefficient slice

The anisotropic k=2 family in HEAT-TRANSFER note has H=(t,−t,0,0). Permit t∈C; the phase of t is removable by a top-row unitary, so the scalar squared singular values depend only on |t|. This is still a two-real-dimensional slice of the unconstrained finite coefficient space with fixed Φ and with a flat d²t measure, *not* a physical OSFT slice or the full AMO/BV measure. The following mathematical calculation is useful because the preceding spatial heat-transfer theorem alone cannot justify passing the limit through even such a compact profile integration.

Let J_u(t)=u⁴∫ tr exp(−a u² Δ_t(x)†Δ_t(x)) dx. Finite for each positive u and bounded |t|≤t0 by the uniform affine exterior estimate. For each nonzero t, lim_u J_u(t)=(π²/a²)(4+2/|t|²). Consequently Fatou's lemma for any continuous nonnegative weight positive at the origin gives

    liminf_(u→∞) ∫_{|t|≤t0} J_u(t) ω(t) d²t = +∞.

Indeed the pointwise limit behaves as |t|^−2 in two real dimensions. This establishes failure of a uniform integrable majorant, but no rate yet.

A direct trial-vector estimate gives at least logarithmic growth. Work at x=0. For every t including zero, Δ_t(0) has rank three and the same normalized right kernel v=(1,1,0,0)/sqrt(2); the three nonzero singular values have a uniform positive lower bound for |t|≤t0 by continuity on this compact set. Denote D_t=Δ_t(0)|_{v^⊥}, invertible onto its image with uniformly bounded inverse; let P_im project onto im Δ_t(0), P_C=I−P_im. For y∈R⁴ choose the vector

    v+z_t(y),   z_t(y)=−D_t^−1 P_im L(y)v ∈ v^⊥.

Its norm is at least one. By direct expansion,

    Δ_t(y)(v+z_t(y)) = P_C L(y)v + L(y)z_t(y),
    ||L(y) z_t(y)|| ≤ C |y|²

uniformly for |t|≤t0, because ||L(y)||=|y| and D_t^−1 bounded. The exact normal metric in HEAT-TRANSFER has two fixed real orthogonal eigenspaces, independent of |t|, with eigenvalues respectively 1 and |t|²/(3|t|²+1). They remain well-defined at t=0. Write y=y_h+y_s for these hard/soft two-dimensional components. Then

    σ_min Δ_t(y) ≤ C' (|y_h| + |t| |y_s| + |y|²).

Take u^−1/2≤|t|≤t0 and a fixed c>0, and the spatial product of disks |y_h|≤c/u, |y_s|≤c/(u |t|). On this product |y|²≤C_c/u, since u|t|²≥1. Therefore σ_min≤K/u uniformly and heat trace≥exp(−a K²)>0. The four-dimensional spatial volume is π² c⁴/(u⁴|t|²), and hence J_u(t)≥c_a/|t|² for all such t. If ω is bounded below on |t|≤t0 after shrinking t0 as needed, integration yields

    ∫_{|t|≤t0} J_u(t) ω(t) d²t ≥ C_a ∫_{u^−1/2}^{t0} dr/r
                                      = (C_a/2) log u + O(1).

This is a lower bound, not an exact asymptotic rate. No global physical divergence follows: a different integration over coefficient directions, angular restrictions, the effective action, normalized odd/ghost factors, or a measure suppressing the t=0 region could change or eliminate the slice growth. The conclusion is that replacing a coupled heavy elimination by unweighted spatial heat-core arithmetic and exchanging limits on a flat parameter slice is invalid even at fixed k. Any actual physical matching proof must control the analogous parameter degeneration through an appropriate weighted bound; it cannot infer it from finite-u convergence or pointwise heat localization alone.
