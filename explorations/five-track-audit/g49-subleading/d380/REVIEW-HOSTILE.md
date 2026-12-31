# D380 — independent hostile review of the geometric cutoff and Mellin tests

31 December 2026 · OpenAI Dot second wave. Read HOSTILE-ENDPOINT and executable check, then independently opened Playle–Sciuto [1709.10117](https://arxiv.org/pdf/1709.10117), Appendix A.2, and Hu–Norton [1706.05366v2](https://arxiv.org/pdf/1706.05366), (4.11), also D376 PERIOD-CONE and HANDLE. Executed original script successfully. No specialist review.

**Verdict:** the exact cutoff shell bounds and escaping Mellin countermodel pass in their stated scope. I found no algebraic error in the proposed conditional exclusion of an independent radial-cutoff constant. They neither exclude a finite physical p10 shift from all sources nor prove there is one. The missing physical uniformity remains independent of the longitudinal contact cancellation in PHYSICAL-FOREST.

## 1. Independent Mellin computation (positive integrand)

Do not start from the signed Frullani sum. Since (1−e^−x)/x=∫_0^1 e^−ux du, Tonelli on nonnegative integrands gives directly

    I = ∫_0∞ e^−x [(1−e^−x)/x]^3 dx
      = ∫_[0,1]^3 du dv dw /(1+u+v+w).

One antiderivative of order three of f(t)=1/t is F(t)=t² log t/2−3t²/4. Thus the cube integral is F(4)−3 F(3)+3 F(2)−F(1). Its polynomial part cancels by the third finite difference. The result is

    I = (44 log 2 − 27 log 3)/2
      = 0.4179720752993159733432959736257875… .

The quotient Φ(x)/x³ is entire (use the same cube identity), with value 1 at x=0. More explicitly, for every L>0 and Re z>0,

    A_escape(z)/K = z³ ∫_[0,1]^3 exp[−L z(1+u+v+w)]/(1+u+v+w) du dv dw.

This identity follows by integrating the λ exponential after using all three unit-interval identities; it yields an **entire** continuation immediately, and exhibits the nonzero z³ Taylor coefficient. The fixed-λ expression nevertheless starts at z⁴. Along any positive real ray the escaped moment is finite; crossing completion after analytic continuation, s³+t³+u³=3stu for s+t+u=0, is exact. This cube derivation is independent of HOSTILE's integrations by parts and Frullani formula. The independent positive quadrature and exact small-z limit below reproduce it.

A subtle scope point: absence of the local p10 discontinuity does not prove an entire physical amplitude has this shape. The model can grow exponentially in other directions and is not constrained to actual type-IIB high-energy, supersymmetry, or unitary cut data. It is a counterexample to exchanging Taylor limit with proper-length integration based only on the listed low-order facts. No physical nonzero counterterm follows.

## 2. Shell estimate and its leading asymptotic

In the set x=min(t), let A=R−x and take x≤v≤A/2. With c=sqrt(A²/4+xA), integration over v is exact:

    ∫_x^(A/2) dv / [v(A−v)+xA] = c^−1 atanh[(A/2−x)/c].

Multiply by 6, integrate x∈(0,R/3) with weight exp(−a x). For fixed x>0, as R→∞,

    c^−1 atanh[(A/2−x)/c] = R^−1[log R−log(2x)]+O(R^−2 x [1+|log(R/x)|]).

For x≤sqrt(R) the expansion follows uniformly from x/A=O(R^−1/2); the excluded x>sqrt(R) part is exponentially small by the original positive upper bound. Integration over x reproduces the HOSTILE upper estimate and even gives the exact first asymptotic:

    J_a(R) = (6/(a R))[log R + γ + log(a/2)] + o(1/R).

Here ∫_0∞ e^−a x log x dx = (−γ−log a)/a. Independent high-precision 1D quadrature of the closed v expression confirms the subleading constant, not only the O(log R/R) scaling. This validates the coarea factor six and shows bounded short-edge shifts cannot produce a constant in the stated raw period density.

The log-excursion argument also passes: on W≤R/2, integrate a shell of width ≤2W at λ comparable to R; on W>R/2, x exponentially small is forced if W has only log-polynomial growth. The measure dx=e^−u du dominates the λ logarithms. No assumed W estimate on the actual full marked string geometry has been proved by this reasoning.

**Necessary qualification:** this compares two cutoff domains expressed in the *same period coordinates and same scalar density*. It is not a result about arbitrary Jacobians or changes of integrand, momentum-dependent source vertices, or exact-form terms introduced by a different marked-cell section. The canonical period result for a stable unmarked trinion double does not automatically identify every proper-time allocation of four external insertions. Hu–Norton's multi-node theorem is a theorem about periods; use its logarithmic term and regular remainder in a compatible cycle basis, not its special basis off-diagonal simplification indiscriminately for a theta graph. Playle–Sciuto's actual Schottky product (A.30–36) fixes the unit coefficient in the canonical open pinching charts. The trinion residue argument independently fixes the finite log modulus using unit-derivative local coordinates. Nonunit stubs and possible reallocation of marked vertices must be transported. HOSTILE makes those limitations explicit, so I recommend retaining its geometric conclusion as conditional on actual chart compatibility, not weakening the valid local estimate.

## 3. Does the new longitudinal forest settle the residual moment?

No. PHYSICAL-FOREST supplies a concrete exact identity for the additional free NS longitudinal covariance and the dependence of canonical DBI/WZ disk vertices on F+P[B]. Its bosonic shift accounts for a genuine quartic seagull and proves that all its cutoff allocations cancel. It does not calculate the transverse physical closed/open multiplet, full nonlinear RR gauge transport, ghost/PCO terms, or finite-momentum massive superstring vertices in the balanced theta region. The telescoping BRST proper-length identity is a necessary consistency condition, not proof of uniformity of the actual integrand.

In particular the nonzero escaping moment above cannot be dismissed by longitudinal redundancy because it is a model for an unspecified residual scalar density, not identified with this specific gauge-exact sector. To rule it out physically one needs the actual matched first subleading marked integrand or a uniform all-state degree-twelve bound that also controls the balanced λ∼1/z region. Conversely a countermodel with no p10 cut is not sufficient to assert that such a residual term is allowed by all physical IIB Ward constraints. No new overall coefficient or unqualified endpoint estimate.

Reproduce independent review with check_review_hostile.py; original check_hostile_endpoint.py also passes.
