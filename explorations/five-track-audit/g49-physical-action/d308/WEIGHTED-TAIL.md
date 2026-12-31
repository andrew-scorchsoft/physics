# D308: weighted tail criterion for a prescribed real cycle (independent audit)

31 December 2026. Scope: leading all-charge integration-cycle issue, not the D315 half-order source matching. This analysis is conditional on the corrected H1 zero-FI action, the **quantitative** dyadic chart and row-weight estimates of [Theorem B1](../../g49-all-k/PROOF.md) and its [native convergence audit](../../g49-all-k/native/B0-B2-CONVERGENCE.md). It extends the sufficient bounded-mass criterion in [D307](../d307/ALL-K-REGULATOR.md). It does not assume or establish the physical OSFT push-forward cycle.

## 1. Transfer criterion from the cluster estimates

At a node v of fixed-rank cluster tree, write m=p+q−1 for p near, q far children. The net dyadic exponent (including volume) in B1 is −α_v, where

- near/far: α_v=8m+6q≥6, maximum low-weight trace odd rows D_v=8m+8q;
- pure far: α_v=14(q−1), D_v=16(q−1), q≥2.

A deleted low-weight odd row costs s_v^(3/2), where s_v≥1 is the dyadic node scale; deletion of other rows costs at most a constant. All Gaussian/quartic rapid variables carry integrable polynomial bounds in the cluster charts. The number of trees and depth are finite for each fixed k (no uniform k→∞ claim).

Suppose a term of the normalized effective integrand, after the heavy and odd integrations, is bounded in **these same charts** in absolute value by the existing B1 majorant with d_v≤D_v low-weight rows deleted, extra powers s_v^b_v, an overall coefficient g^γ, g∈(0,1], and an additional uniform positive damping exp(−c g^ν Q), Q positive definite. Assume the chart restricts s_v≤C g^(−β₀), or β₀=∞ for no hard cutoff; omit the damping by taking ν=∞ when a finite hard cutoff is present. Let β=min(ν/2,β₀), Δ_v=−α_v+3d_v/2+b_v. For fixed finite β the absolute contribution is bounded by

    O(g^[γ−β Σ_v max(0,Δ_v)] (1+|log g|)^J),

where J counts the zero Δ_v among large-scale nodes. This follows by dropping the scale-nesting requirement (an upper bound), using Q≥c_k Σ_v s_v², and estimating each dyadic sum of s^Δ exp(−c g^ν s²), truncated at Cg^(−β₀). For Δ<0 it is O(1); Δ=0 gives at most logarithm; for Δ>0, sum up to the smaller scale g^(−β₀),g^(−ν/2) and, if damping is the tighter restriction, sum the exponentially suppressed outer shells. The rapidly damped leaf/fast variables have bounded moments. A term vanishes if the power in brackets is strictly positive; borderline equality is **not** a vanishing criterion. Nesting can improve the bound, so failure of this inequality does not prove a correction exists.

In particular, if all normalized entries of an effective odd matrix (including source insertions as appropriate) are bounded by the **same B1 row-weight products** times a uniform polynomial of rapid variables, and the effective even action satisfies a common real lower bound cV−C, then the normalized density is dominated by an integrable B1 envelope. Compact convergence, including convergence of the full fast-variable integrations, suffices **on the specified real chart**. If its domain exhausts the scaled coordinates, DCT proves the prescribed reduced local coefficient; there remains a separate question whether omitted parts of the physical cycle carry another leading contribution. A spectral gap by itself establishes neither the row weights nor the lower action bound.

The unperturbed tail is O(R^−6) as a sufficient generic bound in the full norm: the root large-separation shell is at scale comparable to R, α_root≥6, with all descendant sums bounded. The alternative root sector V≥η||x||⁴ is exponentially dominated despite the finite polynomial Pfaffian; bounded root charts similarly pose no tail. Consequently moments of ||x||^r for 0≤r<6 are absolutely integrable under the unperturbed B1 bound. This is a sufficient bound, not an optimal decay claim. A uniform heavy determinant or prefactor with bounded compact-chart continuation cannot upset the leading value if the Pfaffian weights and action bound survive; unbounded polynomial growth must instead satisfy the shell inequality above.

## 2. Quantified extension of the D307 regulator theorem

Let h>0, V the H1 quartic, Q positive quadratic, and the odd-pencil perturbation M_h=M+hB_h(x) with B_h antisymmetric and ||B_h(x)||≤C(1+||x||)^r uniformly as h↓0. Assume B_h is independent of the odd variables. A term selecting j mass entries in the finite Pfaffian expansion carries at most

    h^j(1+||x||)^(rj) ≤ C_j h^[(1−r/2)j] exp(hQ/2).

The remaining e^(−hQ/2) supplies Gaussian damping of every scale. Assign h^[(1−r/2)/2] to each of the 2j deleted rows. A node with d>0 deleted low-weight rows contributes at most a logarithm times

    h^min[(1−r/2)d/2, α/2−(1+r)d/4].

Rows that are not low-weight yield the first positive h-factor without any growing shell cost. Every near/far node has

    α/2−(1+r)D/4
      = (2−2r)m+(1−2r)q,

and every pure-far node has

    α/2−(1+r)D/4=(3−4r)(q−1).

Thus for 0≤r<1/2 every nonzero deletion term vanishes for all fixed k; original zero-deletion term converges by DCT (assuming B_h uniformly obeys the stated bound). This includes D307's bounded h-order odd mass, and modest field growth, but **not generic linear growth**. The limiting near/far case m=0,q=1 makes the bound marginal at r=1/2. In a specific tree without that case, the bound improves; pure-far alone permits r<3/4, and all-near permits r<1. This generic sufficient threshold is not shown necessary or optimal for actual H1 pencils; row-weight preserving structure and additional physical identities can give much better results. The calculation also works with other coupling powers by using the general criterion in §1.

This isolates a concrete obstacle: showing a field-dependent inverse propagator/fermion mass is O(h) for every compact x is insufficient to extend D307. One needs a global growth or normalized-row estimate, including the massless commuting directions.

## 3. Exact independent countermodel with an h-order **linear** pencil perturbation

A model of the danger (not the physical H1 integral) takes

    V=x² y²+y⁴, Q=x²+y²,
    M12=M34=y, M13=x, M24=−hx,
    all other independent entries 0.

M is antisymmetric and Pf M_h = y²+h x². The perturbation is O(h) on every compact set and linear in fields. For every h>0, S_h=V+hQ is coercive, with unique real critical point at the origin by x·∇S_h=4V+2hQ>0 away from 0. The real plane has positive Hessian at the origin and is the downward-flow thimble by the same uniqueness argument as D307. Compact convergence holds and the base density is absolutely integrable:

    ∫_{R²} y² e^(−V) dxdy
      = √π ∫_R |y|e^(−y⁴)dy
      = π/2.

The extra Pfaffian term nonetheless contributes a finite leading tail. Set x=h^(−1/2)u, y=h^(1/2)v, with unit Jacobian. Then

    ∫ h x² e^(−V−hQ) dxdy
      = ∫ u² e^(−u²(1+v²)−h²(v⁴+v²)) dudv
      → ∫ u² e^(−u²(1+v²)) dudv
      = √π ∫ |u|e^(−u²)du
      = √π.

The DCT majorant in the u,v chart is integrable, as the displayed v integral verifies; the exceptional u=0 slice has Lebesgue measure zero. Therefore Z(h)→π/2+√π, not π/2. This does not contradict the D307 theorem, since B_h grows linearly, and the toy has different shell weights than H1. It shows why real thimble uniqueness, absolute base integrability, compact convergence, positive uniform regulator, and an apparently small linear odd correction are not enough without the matched tail estimate.

## 4. Independent check of the normal-form counterexample with a uniformly massive mode

The separate normal-form proposal is

    S(X,Y)=X²Y²+Y⁴+X⁸,
    P(X,Y)=Y²+X⁴,
    I(g)=g^−1 ∫ P exp(−S/g) dXdY.

S is coercive and has a unique real stationary point by X∂_X S+Y∂_Y S=4X²Y²+4Y⁴+8X⁸. For X,Y=g^(1/4)(x,y), the normalised integrand is (y²+g^(1/2)x⁴)exp(−x²y²−y⁴−g x⁸). The y² component has dominated limit π/2 as above. For the extra component put x=g^(−1/8)u,y=g^(1/8)v (unit Jacobian). Its exact normalized integrand is u⁴ exp(−u²v²−g^(1/2)v⁴−u⁸). An integrable majorant gives limit

    √π ∫_R |u|³ exp(−u⁸)du
      = (√π/4)Γ(1/2)=π/4.

Hence I(g)→3π/4, despite compact convergence to the base y² density. This survives the addition of a genuinely coupled, positive heavy Gaussian:

    S_total=S(X,Y)+(1+X²)(Z−X²)²/2.

With the standard (2πg)^−1/2 normalization of the Z integration the exact prefactor is (1+X²)^−1/2 ≤1. It tends to 1 in both charts (X=g^(1/4)x in the first, X=g^(1/8)u in the second). Both domination arguments remain valid. The heavy Hessian at fixed X,Y is 1+X²≥1, and ∂_Z S_total=0 forces Z=X², so the other stationary equations reduce to the original unique stationary point; S_total is also coercive because S is coercive and the heavy square controls Z for bounded X,Y. Thus even a uniformly massive degree integrated out exactly, together with a unique global real minimum, cannot force the actual leading coefficient to be the compact scaled limit in a degenerate quartic light sector.

These two countermodels are finite-dimensional diagnostics, *not evidence for a nonzero missing physical contribution in SWY*. They motivate proof of the matching estimate rather than asserting the physical answer. The exact computations and a check of the exponent counting are in check_bound_d308.py.

## 5. Decision and remaining physical input

A finite-dimensional real OSFT normal form would be a meaningful input if it supplied (i) a common lower action bound on the full rescaled domain, (ii) normalized odd-row or equivalent shell-weight estimates for every source-inclusive push-forward term, (iii) tightness in the outer physical domain at the chosen weak-coupling and level-truncation limits, and (iv) existence/uniqueness and orientation of the global physical integration chain. These are stronger than a heavy gap, bare compact Taylor expansion or reality. All constants in the B1 argument are rank-dependent; for infinitely many eliminated modes the majorant must additionally be uniform in level and across all chart transitions, including massless D3 thresholds. No such certificate is proven here. This independent audit supports the reduced real-cycle coefficient conditionally, supplies a targeted sufficient test and falsifies two weaker routes. No human or specialist validation.
