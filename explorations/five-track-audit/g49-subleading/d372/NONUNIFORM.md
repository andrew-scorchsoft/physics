# D372 — the mixed logarithm requires an actual joint light denominator

31 December 2026 · independent native Dot. **Restricted physical exclusion and hostile audit of Route B.** No physical half-order or specialist validation. The elementary continuous/discrete denominator distinction was already established in [D354 HARD](../d354/HARD.md) and [D356 UNIFORM](../d356/UNIFORM.md). Here we identify the precise feared two-scale logarithm from the actual (incorrectly eliminated) SWY retained Hessian, derive the physical point-scalar numerator and rank-six determinant control on the weak-coupling saddle, quantify the endpoint bounds, and test the meaning of Route B's two calibrated numbers. This avoids repeating D367's D4 calculation or the general conditional logarithmic homotopy in the separate MIXED-LOG study.

Use original [SWY v1](https://arxiv.org/html/2602.21281v1) (2.14–26), (3.3), (3.12–16): g=g_B, a=g/(16π³), q=√a, h=χ², r₀=w̄w=|W|, W=w̄σw. The leading mixed bosonic density is exp(−h r₀−a r₀² + J·W), and saturating the eight lifted/mixed fermions gives r₀⁴. For an angular source row 2n the real positive unmarked scalar reference weight is consequently

    h² r₀^(2n+5) exp(−h r₀−a r₀²) dh dr₀.

The weak-coupling saddle has h~q and g r₀~q, so a function of their ratio is not a priori suppressed. The central question is whether an actual eliminated continuum or string cell has these two small scales simultaneously in its denominators.

## 1. The retained Hessian itself has the dangerous scales — do not integrate it twice

Write the four real bosonic w coordinates in a fixed normalization with r₀=w·w. The **actual** leading SWY bosonic potential for the unfluxed light w sector is h r₀+a r₀². Its Hessian is

    K_w=2(h+2a r₀)I₄+8a w wᵀ,
    λ_tan=2(h+2a r₀) (three),   λ_rad=2(h+6a r₀) (one).

Therefore a Gaussian elimination of w fluctuations at fixed χ,w would generate the determinant-ratio term

    (1/2)log(det K_w/(2h)^4)
        = (3/2)log(1+2a r₀/h)+(1/2)log(1+6a r₀/h).                 (A)

This is an actual Hessian of the retained leading fields, not an invented scalar ansatz. At the scaled saddle (A) is order one and is nonuniform across h=0. It is **not** an extra physical first correction: w and its fermionic partners are precisely the modes already being integrated with the full quartic. Its gauge tangent/fermionic companions must not be omitted in a physical computation. Adding (A) to that already retained integral would double integrate the ground sector, and does not constitute a counterexample to the Wilsonian regularity claim.

A genuinely eliminated sector could generate the feared logarithm if a common momentum loop contained two light denominators with scales h and k~g r₀. For diagnostic comparison, with a fixed positive Schwinger stub L and h,k>0, the four-dimensional marginal scalar kernel is

    I(h,k)=∫d⁴p/(2π)^4 e^(−Lp²)/[(p²+h)(p²+k)]
          = [k e^(Lk) E₁(Lk)−h e^(Lh) E₁(Lh)]/[16π²(k−h)].

The result follows by partial fractions from the massive one-propagator integral [L^-1−m e^(Lm)E₁(Lm)]/(16π²). For h,k→0 at fixed positive ratio x=h/k,

    16π² I(h,k)=−γ_E−log(Lk)+ x log x/(1−x)+o(1).

The coincident limit of the ratio term is −1. This gives a concrete test: a logarithm of h/(g r₀) requires a marginal continuum integration with **both** scales (or a similarly nonuniform discrete/moduli threshold). A single h derivative of a regular massive cap is insufficient.

But the mixed ND stretched open string has no continuous D3 parallel momentum zero mode. SWY §2.2 gives its discrete mass operator N+h. The ordinary D3 photon or scalar on a single brane is neutral, with an independent massless p² denominator. A one-mixed/one-ordinary long sewing with fixed regular leading point vertices consequently has independent length and momentum integrals, for example

    ∫_(L_m)∞ dℓ e^(−ℓ(N+h)) ×
      ∫ d⁴p/(2π)^4 e^(−L p²)/p²
      = e^(−L_m(N+h))/(N+h) × 1/(16π² L).                        (B)

Tensor numerators multiply the ordinary momentum factors; they do not turn the discrete mixed propagator into another p² denominator. Equation (B) is the elementary factorized long-strip kernel (not an assertion that all sewing cells factor exactly). The N=0 mixed light mode must be retained, not included in elimination. For N≥N_* >0, fixed positive stubs give uniformly analytic h derivatives on |h|<N_*/2. With regular marked state coefficients bounded under the usual positive-stub oscillator convergence, the sum over N inherits fixed analytic radii (subexponential oscillator degeneracy is defeated by the stub). A small background perturbation of the projected heavy mass of operator norm <N_*/2 obeys the same resolvent bounds, if that norm is established. This does not establish such a norm for an actual unknown off-shell source/covariant projector.

Massless closed exchange likewise has independent continuum momenta rather than a mixed h mass. For a fixed Euclidean ordinary p, an actual closed transverse transfer is bounded by

    ∫ d⁶k/(2π)^6 exp(−L_c k²) exp(i k·χ)/(k²+p²).

Every χ derivative is bounded by the corresponding moment of exp(−L_c k²)/k², uniformly p²≥0; in particular there is a fixed Taylor ball in χ even at p=0. Combining with one brane massless propagator 1/p² at positive stub is integrable; it produces no scale g r₀ in its denominator. The actual mixed/ordinary joined Schwinger expression and its exterior caveats are D354 HARD §2. This fixed-stub bound is not a uniform result for all nested sewing corners or the actual full closed/bulk source contacts.

## 2. Leading physical numerator: finite rank, no continuum mass shift

[Green–Gutperle §4](https://arxiv.org/pdf/hep-th/0002011v2) and D345 UNIFORM give the relative scalar shift χ→χ−d Φ(x_I), d²=2πgα′. The six massless ordinary scalars are evaluated at the instanton center x_I, so the quadratic interaction is a point evaluation, not a translation-invariant mass density. At fixed positive open stub L their point covariance is C_L=1/(16π²L) per component. Gaussian averaging gives exactly

    ⟨exp[−r₀|χ−dΦ(x_I)|²]⟩ =
       (1+κ_r)^−3 exp[−h r₀/(1+κ_r)],
    κ_r=2d² C_L r₀.

Equivalently the determinant update of the free ordinary scalar propagator is rank six: no new momentum denominator p²+h or p²+g r₀ occurs. The determinant is log(1+κ_r) and its exact Gaussian numerator carries the compensating inverse width. At first order the **actual** pair and seagull from this relative mass are

    δV = d² C_L(2h r₀²−6r₀).

Both are polynomial and their complete real χ integral vanishes at fixed r₀; D370 REGULAR-SOURCE computes the marked auxiliary distribution and shows the same cancellation after the h~q cap is included. The exponent is not uniformly expandable at arbitrarily large r₀; this can be addressed in the real leading measure without pretending pointwise uniformity. For fixed L/α′, κ_r=C g r₀ with fixed C. On κ_r≤1,

    |log(1+κ_r)−κ_r| ≤ κ_r²/2.

For each fixed n under the leading radial weight r₀^(2n+2)e^(−a r₀²), E_n κ_r²=C²g² E_n r₀²=C²g²(n+3/2)/a=O(g). The complementary r₀>C^-1/g region has q r₀>const /√g and exponential Gaussian tail; log(1+κ_r)≤κ_r and the Gaussian controls it. Hence this genuine log determinant has a uniformly controlled integrated first-order expansion and cannot produce log(h/(g r₀)) in this sector. The full scalar average with transported sources is exactly independent of κ_r after χ translation, an even stronger statement. Neither estimate holds for unmatched h-dependent hard source factors or a non-point non-relative higher interaction.

The corresponding actual soft photon numerator j_μ=i c ηbar^a_(μν)p_ν W^a has j(p)j(−p)=c²p²r₀², canceling its free pole; its leading local exchange modifies the matched quartic exactly once. D370 verifies the even active-flux DBI kinetic dependence (and even soft mass derivative). Consequently that ordinary neutral covariance does not acquire a shrinking momentum mass either. An ordinary nonlinear vertex in neutral massless fields, or a closed/open source quilt with more marked ends, is not computed by the rank-six calculation. At zero flux a pure abelian D3 cubic does not supply a new bulk momentum-conserving mixed edge; background-dependent DBI cubics have extra flux suppression. Fixed-stub leading residues therefore exclude the elementary two-denominator mechanism (A)/(B), **not** every possible quantum BV correction.

A uniform outer bound in the same actual leading measure is useful for isolating what a hidden cell must do: at fixed H>0,

    ∫_H∞ dh h²∫₀∞ dr₀ r₀^(2n+5) e^(−hr₀−a r₀²)
      ≤ Γ(2n+6) H^(−2n−3)/(2n+3).

The whole leading moment is Γ(n+3/2) q^(−2n−3) times the same fixed constants. So the bare exterior is relative O((q/H)^(2n+3)), and the large-r tail above const/g is exponentially small. Weighted polynomial insertions from the actual pair/seagull are even better controlled by doing the h integral or using the existing D345/D370 weighted edge bounds. This does not suppress an independently singular source or justify replacing a thin moving seam by a fixed-H estimate. The first missing physical step remains a uniform projected, **marked** string-cell/quantum-BV bound on all such seam and massless complement terms, with w retained. No physical example of the dangerous mixed log has been found.

## 3. Why the feared log, if actually generated, matters to Route B

This is a diagnostic on the exact leading SWY measure, not a proposed vertex. Take a retained scalar correction a r₀ log(h/(g r₀)), of weight two with dimensionless logarithm in string units. With R=q r₀ and Z=h r₀, the exact independent laws are R with density proportional to R^(2n+2)e^(-R²), and Z~Gamma(3,1). Therefore

    log(h/(g r₀))=log Z−2 log R−log(16π³).

In the usual normalized row y_n=(relative insertion)/(√g m_n), m_n=Γ(n+2)/Γ(n+3/2), κ=4π^(3/2), one gets exactly

    y_n=[ψ(3)−ψ(n+2)−log(16π³)]/κ,
    y₀−2y₁+y₂=1/(6κ).

Indeed the factor R weights R² by a gamma law of shape n+2, and the digamma recurrence gives ψ(2)−2ψ(3)+ψ(4)=−1/6. Thus the feared scale-free log need not make a separate √g log g term, and the absence of protected log g coefficients alone does not exclude it. It lies outside the polynomial three-parameter route; the separate cohomological argument would have to constrain the full Q-closed completion. No such physical insertion is asserted by this test.

## 4. Independent algebra check of D367 Route B

Read D367 [PROOF §4d](../d367/PROOF.md), [ONSHELL](../d367-onshell/ONSHELL.md) and its [REFEREE](../d367-onshell/REFEREE.md). For polynomial y_n=(p0+p1 n+p2 n²)/(n+1) the exact curvature is (p0−p1+p2)/3. The two protected rows with affine closed-leg increment c require y₀+2c=0 and y₁+c=0, hence y₂ equals that curvature. This algebra passes. Writing it as (q_B+p2)/3 needs the matched effective identification q_B=p0−p1 (ONSHELL obtains it after tree disk removal with residual density a+q_B/(n+1)). Here q_B is the D367 coefficient; it is not the √a notation used above. A bare neutral separated h slope alone is not sufficient to establish this equality.

A useful exact check uses the existing D315 regular reduced class, not a new physical deformation. For the coefficients A,B,C,D,E,F_rad of D315 §1, the polynomial numerator gives

    p0=A+2B+F_rad,
    p1=A+3B+2C+2D+2E,
    p2=B+2C+4E,
    p0−p1+p2=F_rad−2D+2E.

Thus with B=C=E=F_rad=0, D=c and A=−2c the formal class satisfies p2=0 and both protected rows but gives y₂=−2c/3. The pure neutral h slope can be zero in this formal class while the source-dependent reduced coefficient D is not zero. This is not a counterexample to the physically matched theorem: regular source/metric matching and the complete marked measure may eliminate or compensate D. It is precisely why identifying q_B from an unmarked neutral vacuum annulus *without that matching* is not the proof. D367's explicit qualification that the numbers carry over unchanged to the hard photon amplitude must include tree removal/source transfer, not just separate vanishing of a vacuum slope and a BPS energy. The BPS energy sets p2, not by itself p0−p1.

**Decision.** No physical mixed logarithm found. A would-be logarithm from the actual retained mixed Hessian must not be counted twice; the genuine leading scalar determinant, neutral kinetic/current block and elementary regular projected propagator windows exclude their own mechanisms with an explicit saddle bound. Full marked string sewing/measure is still needed. Route B algebra is sound with polynomiality, affine physical leg errors and the matched identification of both calibrated numbers. It is not proved by a bare neutral vacuum slope plus BPS cubic energy. No physical c_half determined.

Reproduce with python -B check_nonuniform.py.
