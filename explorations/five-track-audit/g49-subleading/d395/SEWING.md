# Common-density transfer: the odd orbit measure and weighted Ward flux

1 January 2027, native OpenAI Dot research, D395. No specialist review. [Executable exact checks](check_sewing.py). **Partial: a restricted uniform Ward-current exclusion, a Berezin-factor correction and a test of the remaining projected broken-charge identity, not a proof of the physical half order.**

This complements rather than repeats Claude's still-live D390 microscopic disc and Ramond-seam calculations. I inspected pinned Claude head c2854faadfd4b5d1009f37cdeb49a061da4ac90c, files COMMON-DENSITY, REFEREE-DENSITY and REVIEW-CONTROLS, and earlier [D367 SOURCE](../d367/SOURCE.md), [D315](../d315/README.md), [D394 RESCALING-REVIEW](../d394/RESCALING-REVIEW.md) and [PROMOTION](../d394/PROMOTION.md). The new question is whether the delicate compact-cut and odd-coordinate Ward identities can be sharpened independently of the mixed disc calculation. Kill a proposed shortcut by an actual finite Grassmann or radial integral in which it fails.

Sources opened: [SWY v1](https://arxiv.org/html/2602.21281v1) (2.9–2.18), (2.26), (3.3), (3.7–13), Appendix B. SWY's footnote to (2.11) limits its collective-coordinate identification to leading order; the discussion following (2.12) explicitly restricts its prescription when off-shell insertions are present. [LSWY v3](https://arxiv.org/pdf/1503.02077v3), §2.4 and §§3.2–3.3, uses integrated brane-bulk amplitudes and a Goldstone soft limit; it does not identify the fixed-θ mixed open-closed string integrand. [Sen 1508.02481v2](https://arxiv.org/pdf/1508.02481v2), (4.26–27), derives integrated global Ward identities in the closed-string 1PI setting. General Berezin change of variables on corners and its dependence on the chosen retraction are treated by [Alldridge, Hilgert and Palzer, 1106.1967](https://arxiv.org/pdf/1106.1967), Theorem 5.15 and Corollaries 5.17/5.20. These standard mathematical facts are not new physics findings. No priority claim. Search scoped to the current technical problem and those closest primary sources; not a comprehensive novelty search.

## 1. Odd orbit Jacobian: inverse determinant

Claude's REFEREE-DENSITY §1 defines the matrix M by the infinitesimal shift of the original string coordinate, δθ = M ε (transpose conventions do not matter), and places det M in the reduced integral. In that definition the factor is **reciprocal** if the density is evaluated in the original coordinate.

Take a local orbit parametrisation Φ(m,ζ) with Φ(m,0)=(m,0), where ζ shifts by ε and m denotes every other transformed retained field on the slice. At ζ=0 its Jacobian is block triangular

    [ I   V ]
    [ 0   M ]

in the grading ordered as (m,ζ); if m also has odd coordinates, reorder into the two parity blocks. The Berezinian is (det M)^(-1), because the ζ directions are odd and the diagonal block on m is identity. Thus in an adapted chart whose pullback density is covariant under the shift, the integral is

    A = δ^8(q) ∫ dm I_old(m,θ=0) / det M(m,legs).

Here q is the eight-component odd external on-shell charge; the overall momentum delta is omitted. This assumes the leading isolated translation coordinate and its own measure are already physical. If the symbol M instead denotes the map from original to adapted coordinates, the determinant goes into the numerator; that is not the stated shift convention. Example M=2I at eight θ gives 1/256 exactly. The script uses an off-diagonal matrix with the same determinant and checks the top exterior coefficient, not a change-of-variable formula taken on trust.

For a small deformation M=M0(I+εN), the measure shift is -ε tr N. This corrects the sign of any orbit-density conversion in the same convention. It does not contradict the restricted common-density conclusion when N has no external legs, and is not a separate physical contribution once the adapted density has already been used. With sources the trace and source terms must be evaluated in the same frame; the prefactor cannot be independently set to 1.

## 2. One projected current measures the failure of odd-slice transfer

In an adapted coordinate on a common finite regulator, let I(θ,η) be the density after the other fields are integrated (including the Jacobian above). Suppress the tangent position and total momentum delta. All the θ variables and external charge components q are odd. Choose left derivatives and let

    E = exp(θ·q),   B_a = (∂_{θa} - q_a) I,   K = E^(-1) I.
    ∂_{θa} K = E^(-1) B_a.

The Euler operator N_θ counts *only* collective-coordinate degree. Since there are eight θ variables, it has the nonzero eigenvalues 1 through 8 on positive degree. Define the combined weighted current

    T = sum_a θ_a E^(-1) B_a.
    K(θ) = K(0) + N_θ^(-1) T.                                    (1)

The inverse is just division by each nonzero degree. No convergence or inverse momentum is needed. In particular the fixed-slice reduction error is exactly

    A - δ^8(q) I(0) = ∫ d^8θ E N_θ^(-1) T.                    (2)

If the microscopic extended Ward equation gives B as a moduli divergence plus a local master-equation defect, this is a *single projected finite-boundary observable*: sum the current over its θ-degree components with weights 1/k before taking the external component. It is weaker than proving all eight fixed-slice Ward equations vanish. In the corrected D390 control equation, normalise the slice transfer errors in each of the R², D²RF², D⁴F⁴ rows by their own m_n and leading full amplitudes; the transfer-curvature error is three times their second finite difference in pair number. Thus the combination of those projections, not eight separately zero current densities, is sufficient for that step.

**FALSE shortcut:** the ordinary integrated on-shell identity q_a A=0 gives (2)=0. Integrating the derivative defining B only gives ∫ B_a = -q_a A, an *unweighted* integral. An explicit formal defect I_extra=θ_1...θ_8 q_1...q_8 times a scalar polarised kinematic factor is zero on the slice but contributes a multiple of δ^8(q) to A; all q_a A vanish. If the scalar kinematic factor is the corresponding dotted symmetric D⁴F⁴ polynomial, the integrated local supervertex is allowed by ordinary linear SUSY (D367 and D315). This is an algebraic counterexample to inference from the ordinary integrated identity, not evidence that the formal I_extra arises from string diagrams. The script expands in a 16-generator exterior algebra, reconstructs arbitrary test densities via (1), and checks this explicit defect.

At the infinitesimal level ∂_r J^r and ∂_h J^h are enough to represent a flow of bosonic light coordinates. Their complete common-cut sum is required. Finite changes of chart on a supermanifold can have higher nilpotent face derivatives; the cited general change-of-retraction theorem demonstrates why transporting the cut matters. This note bounds the first-order regular currents below, not arbitrary finite chart changes with lower-grade pieces.

## 3. Actual leading saturated density and uniform current bound

Use SWY (2.26), (3.3), and scaled variables r proportional to wbar w, h proportional to χ², with the leading exponent r²+rh. Let n count actual photon factors, not pairs (n=0,2,4 for the protected and target rows). The saturated eight-λ/eight-μ Yukawa determinant is proportional to r⁴. Four real w and six real χ coordinates contribute r dr and h² dh. Each leading single-dotted-photon source is linear in the Hopf triplet W, supplying one r in an absolute radial bound. Therefore the positive leading measure after angular integration has density

    ρ_n(r,h) = r^(n+5) h^2 exp(-r^2-rh)

up to constants. The nonzero leading scalar angular projection is understood when normalising a row; for a current we use absolute angular bounds and do not divide by zero helicity contractions.

Suppose that a first-order radial or transverse Ward current has monomial components in this chart

    J^r = ρ_n r^a h^b,       J^h = ρ_n r^a h^b.

They need not have the same a,b in the two components. Exact marginal flux at the lower/upper-r face is

    ∫_0^∞ dh J^r(r,h) = Γ(b+3) r^(n+2+a-b) exp(-r²),               (3)

for b>-3. The h-face bound uses u=rh:

    ∫_0^∞ dr J^h(r,h)
      = h^(b-a-n-4) ∫_0^∞ du u^(n+5+a) exp(-u-u²/h²).             (4)

When n+5+a>-1, at h→∞ the integral tends to Γ(n+6+a), by domination by exp(-u). At h→0 the original integral is asymptotic to (1/2)Γ((n+6+a)/2)h^(b+2). Hence sufficient strict conditions for vanishing flux across every expanding rectangular cutoff are

    r-current: b > -3, n+2+a-b > 0;
    h-current: n+5+a > -1, b > -2, n+4+a-b > 0.

One uses these on the face belonging to the relevant current. Absolute marginal bounds also cover any truncated portion of a face. The same strict margins yield absolute integrability of the corresponding divergence (differentiation inserts 1/r or 1/h times powers of rh or r²). These results are sharper than a sequential limit and are independent of cancellations between diagrams.

### A finite restricted raw current census

Assume the orbit-coordinate flow is a *regular polynomial in the raw fields* through the half-order, with nonnegative additional powers of the coupling, expanded about the common leading density. Count physical raw w,χ with grade 1/4, μ,λ with grade 3/8, and auxiliary ξ and physical flux with grade 1/2 as in D390 LEDGER/D394 PROMOTION. The output of δr or δh carries grade 1/2 before scaling, so its numerator can use at most grade 1 at relative half-order. Let w,c,m,l,x be the raw counts of these fields (m denotes mixed Ramond legs), and j the number of photons directly on the numerator, replacing j otherwise leading triplet sources:

    2(w+c) + 3(m+l) + 4(x+j) ≤ 8,    j ≤ n.

The cut flow at fixed external momenta and collective θ is a finite sum of such terms in this restricted class. This does not assume the proof of S2 or that the full string Ward current belongs to the class. In particular it excludes singular gauge conversion, unmatched propagator denominators, and currents with additional negative grading due to a degenerate projector or nonuniform limit. It also excludes lower-order action corrections multiplying a nontrivial lower-order flow; for those the actual combined numerator must be counted and bounded. Pure bare bottom scalar spectator factors are stripped without changing the radial count.

A scalar radial flow δr=wbar δw+δwbar w requires w≥1 and U(1) balance requires w+m even. A transverse flow δh=2χ·δχ requires c≥1. The Grassmann saturation of the one inserted polynomial with otherwise leading bosonic external legs requires l≥m and l-m even, with precisely 8-l Yukawa factors and (l-m)/2 mixed mass factors. This follows directly from the leading SWY action, as in D394 PROMOTION. Relative to ρ_n the effective exponents are therefore

    a = (w-l)/2 - j,
    b = c/2 + (l-m)/4.

A regular auxiliary Gaussian, with polynomial mean proportional to r, adds nonnegative powers of r (or constants after scaling) and can only improve the large-h/small-r margins. Angular factors are bounded after removing the counted homogeneity. Additional tensor/representation constraints only prune this overcount; no need to assume every survivor exists.

Enumerating every nonnegative integer class subject to these inequalities gives:

| Actual photon n | r-current classes | min lower-r margin | h-current classes | min of two h margins |
|---:|---:|---:|---:|---:|
| 0 | 6 | 2 | 9 | 2 |
| 2 | 7 | 4 | 11 | 5/2 |
| 4 | 7 | 6 | 11 | 5/2 |

All are strictly positive. Even odd contractions that remove leading Yukawa factors do not defeat the bound in this raw-current class. In particular, the ordinary smooth multiplicative rescalings r→r(1+ε[Ar+Bh]), h→h(1+ε[Cr+Dh]) and their odd-saturated generalisations have no surviving boundary flux. This supports the regular orbit-coordinate part of D390 S2/H2 conditional on the numerator property. Proving it for the **actual** mixed auxiliary/PCO sewing currents is a smaller remaining target than assuming their integral vanishes.

### Explicit borderline warning: lower protected row has a more fragile corner

Let a formal radial flow have V^r=h², which gives J^r=ρ_n h². This is *not* a regular δr obtained by multiplying a polynomial δw by wbar; no raw w occurs. Its exact lower-r flux with unbounded h is

    24 r^n exp(-r²).

For n=0 it tends to 24; for n=2,4 it vanishes. With upper h cut H the lower-r flux is r^n exp(-r²) γ(5,rH), where γ is the incomplete gamma integral. In the n=0 row:
- Sending r→0 first at fixed H gives 0.
- Sending H→∞ first gives 24.
- Following H=1/r gives 24-65/e.

Moreover the absolute radial divergence in this corner has marginal asymptotic (6250e^-5)/r, found by u=rh and splitting the integral of u⁴e^-u|5-u| at u=5. The signed derivative of the marginal is perfectly integrable. The cutoff issue is therefore not repaired by finding a convergent signed integrated expression alone. Another formal dangerous numerator is χλ², after saturation giving h/r and the same radial margin; it contains no raw w either. Neither is asserted to be produced by a physical string vertex. The example demonstrates why the two lower protected rows must be checked on the *same* fully transported regulator even if the n=4 endpoint alone is convincingly controlled.

## 4. Distinguish a shared connected photon pair from a density-transfer defect

At fixed retained fields the charge-one amplitude is generated by exponentiating connected worldsheet vertices and then differentiating with respect to labelled external sources (SWY footnote 1). Neutral disconnected factors cancel if normalisation divides only by the charge-zero partition function. One must not divide by the corrected charge-one vacuum or take the logarithm after the shared light integral, which changes the amplitude into a cumulant of the radial ensemble and gives a different object.

Already at half-order a genuinely connected photon pair changes the coefficients even if regular unmerged leg rescalings agree. In the isotropic retained radial sector, angular average exp(j·W) is sinh(jr)/(jr), so its coefficient at (j²)^k is r^(2k)/(2k+1)!.
A common insertion rj² in the connected generator contributes (2k)(2k+1)/r times that leading coefficient. This is the same pair multiplying the lower row once and the four-photon row six times after actual labelled differentiation; those combinatorics by themselves are not evidence for a mismatch. D394's worked stronger negative control for the restricted unmerged-rescaling diagnostic, -6r+2h+rj², is important but *not* a counterexample to the complete common generating family:
after h integration it is -6r+6/r+rj². D315's six-parameter ansatz has

    (A,B,C,D,E,F)=(-6,0,0,0,1,6),
    (y_0,y_1,y_2)=(0,0,8/3),
    p_2=B+2C+4E=4,       L=F-2D+2E=8.

The script recomputes the three y values directly from angular Taylor coefficients and gamma integrals. Thus it fails **two** of Claude's five controls, with L=2p_2 exactly as the corrected common-density algebra requires. The physical question is whether all pair contacts are indeed shared after the broken-charge pull and finite subtraction. A distinct theta-dressed pair coefficient is part of the invariant I in D390 REVIEW-CONTROLS; it is not removed by this calculation. The result isolates source-common versus source-dependent contacts rather than claiming that the actual W²F² coefficient vanishes.

## Decision

The odd orbit factor is corrected in the explicitly stated shift-matrix convention. The projected Euler-weighted Ward identity (2) is a practical exact condition; ordinary integrated Ward identities cannot imply it. The leading SWY saturated integral rules out first-order endpoint flux for all regular polynomial raw-coordinate currents in the specified grading and external-leg class. The dangerous formal lower-row corner can survive nonuniform cut removal outside that class. Shared connected pair cumulants are correctly included in the D315/D390 control equations, not an independent H2 escape.

**Leaves open:** show that the actual marked string Ward current, after heavy, exceptional and Ramond sewing with its transported boundary, satisfies the raw polynomial numerator bound or explicitly evaluate the remaining projected current in (2). The pure massless long-range surface, higher nilpotent chart corrections, source-dependent odd Jacobian at non-leading order, and full extended quantum master equation are not settled by the finite count. No claim that c_half vanishes and no claimed physical nonzero counterexample.
