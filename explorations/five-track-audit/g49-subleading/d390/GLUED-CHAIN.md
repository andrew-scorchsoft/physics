# The glued six-BCC marked chain against the product chain

1 January 2027. Follows [GLUING](../d389/GLUING.md) and [DILATON](../d389/DILATON.md). Sources opened: SWY 2602.21281v1 App. A.2, B; MSV 1907.10632v2 §2, (2.6)–(2.8); Mamade 2612.39804v1 §4; Fırat 2612.39791v1 (3)–(21). Tree level, hard legs at h=J=0. R = w̄w, C = C_{D²} = π³/g_B, S₄ = R²/(16C) (SWY App. B). No specialist review.

## Answer

The two chains are **not equal as local six-point terms**. Given marked sections that sew as MSV require (condition M below), the whole difference is one field redefinition of the retained w:

    S₆^marked − 2 S₆ = x₃·∂S₄ = (ρ/4C²) R³ = ρ g_B² R³/(4π⁶),   x₃ = (ρ/C) R w.      (1)

CONDITIONAL on M. Every other candidate evaluates to zero or cancels exactly (table in §5). ρ is the one unevaluated number. It depends on the collars and no physical value is claimed. If the same redefinition is carried by the marked annulus and the marked observable disks, it is a total derivative in the w integral and drops out of the charge-one average (§4). So the central junction does not by itself give a nonzero c_half, and does not prove it zero.

## 1. The central three-seam disk with a free PCO at r

Put the seams at 0, ∞, 1. L0=0 neutral exchange is carried by SWY's auxiliary A = c∂c∂ξe^{−2φ}, with Q A = −½B, B = cη, and propagator −2/C.

| Seams | Dependence on r |
|---|---|
| V,V,V superprimaries, c e^{−φ}V | None. Simple poles and r^{−3} falloff force ⟨G(r)V₁V₂V₃⟩ ∝ ∏(r−x_i)^{−1}, and the e^φ factor is ∏(r−x_i). PROVED |
| V,V,A (also w̄,w,A) | K(r) = −(r+1)/[4(r−1)] |
| V,A,A and A,A,A | Zero for all r: φ charge at most −3 and −4. PROVED |

K(0) = ¼ is SWY's cubic. K(∞) = −¼ and K(−1) = 0, so K is odd under the reflection exchanging the two V legs. A cubic averaged over its three legs, with reflection-symmetric coordinates, therefore has **zero** A coupling.

The vertical term is explicit: ∂_r⟨X(r) V V A⟩ = −½⟨∂ξ(r) V V B⟩ (exact check). For general V seams, Q on a leg can only contribute its supercurrent descendant −½ηe^φG; its c∂c L0 term fails φ charge. The triple corner of three vertical moves also vanishes, because six bottom BCCs need φ = +4 from one remaining PCO. Hence at (12)(34)(56) the exceptional tree and the corner kernel are separately zero.

**Mark against PCO.** Work with D′ = −Qχ_b, χ_b = −½(∂c−∂̄c̄). Directly from SWY's current,

    D′ = ½[c∂²c − ¼∂(e^{2φ}η∂η)] − c.c.

The superghost part contains no c (Mamade §4 says the same), so it is killed by even **one** mark antighost. With no mark antighost there is a real contact:

    X(r)∂c(p) ~ ½ηe^{2φ}(r)/(r−p)³ − ¼[e^{2φ}∂η + ∂(e^{2φ}η)] (r)/(r−p)².

Suppose the PCO jumps from r₁ to r₂ as the mark crosses a closed wall ∂U. The wall contributes [K(r₁)−K(r₂)]∮_{∂U}A/(2πi). This exactly replaces K(r₁) by K(r₂) in the bulk curvature over U. In a linear frame it is zero. So crossing leaves no residue. PROVED for this face, by the contraction above and Stokes.

## 2. What χ_b outside the b₀⁻=0 space costs

Fırat (3)–(15) never uses Ω_hard beyond the BRST identity. That identity, MSV (2.6), also holds with PCO positions and vertical segments as fibre directions. Rotating the mark phase inserts b₀⁻, and b₀⁻χ_b is proportional to the vacuum, which is transparent to every PCO. The costs are exactly these:

1. A phase lift of the mark is needed on the boundary, and it must match across seams.
2. The lift has an index over each fibre. Removing a tube around its zeros gives index × the unmarked form.
3. Crossing a strip, the boundary frame turns by +π or −π. Neither choice respects exchange of the two ends. Averaging the two gives each open leg −½, so the index is 1−n/2, as in Fırat (21).
4. The physical (−1,−1) source gives b₀⁻χ ∝ YȲ(p), with Y = c∂ξe^{−2φ}, not the identity. Place the tube where both PCOs sit on the mark, and X₀X̄₀YȲ is proportional to 1. No extra term then arises for n ≥ 3.

With an unsymmetrical lift the weight on w becomes 0 and on w̄ becomes 1 (or the reverse). Neutral R^k terms do not change.

**Condition M.** There are marked section segments satisfying MSV §2 property 3 (∂ of each segment equals the s=0 faces of sewn lower segments), including the bubble with the mark and one open leg, with the lift of item 1 compatible on them. Then Stokes gives, as a functional on the full open-string field space,

    S_D = (½N−1)S + X_χ·∂S,   N = number of open fields,                              (2)

where X_χ = [χ] + [χ;Φ] + [χ;Φ,Φ] + … . Existence of such segments is what MSV's recursive gap-filling asserts for ordinary vertices. I have not built the marked ones explicitly.

## 3. Seams, propagators and exceptional modes

Integrating out the non-retained modes means evaluating at the solution Φ_cl(w). To first order in the mark, the marked tree action is S_D(Φ_cl). Let H be the full homotopy, Siegel for L0≠0 plus B→A at L0=0, let P project on retained modes, and let 𝔪 be the field-dependent part of the linearised operator. With E = ∂S(Φ_cl), E = PE + HQE and QE = −𝔪E, so

    E = (1+H𝔪)^{−1} P E,    PE = ∂S_eff/∂w.                                            (3)

Hence, exactly at tree level,

    S_D^eff = (½N_w−1)S_eff + x·∂_wS_eff,  x = P[(1+H𝔪)^{−1}]ᵀX_χ(Φ_cl).              (4)

PROVED given (2). This is the seam statement: the ½ from each end of a propagator multiplies a vanishing equation of motion. So 4×½ = 2 for the (12)(34)(56) tree, and collar or plumbing-radius changes on internal legs cancel between faces. They survive only through x.

- **Mark bubble.** [χ] = κA is a shift of ξ¹. Since HE = 0, E has no B component and κ drops out at every order.
- **Linear term.** x₁ = 0 beyond the ½ already counted, on a chain whose output radius is constant. A vertical term there has at most φ = −4. A reflection-symmetric cubic allows a constant radius along the whole marked strip, as the mark stays on |z|=1.
- **Cubic term.** x₃ is allowed. Equation (1) follows, using 2 as the weight of S₆ and 1 for S₄.

## 4. The number ρ

The ghost part of ρ comes from b₀ on the output leg c∂c e^{−φ}O. It needs a d log a_out, where a_out is the output coordinate radius. In an SWY-type chain (PCOs on w̄), with quartic coordinates symmetric under exchange of the two like legs, the two colour orders cancel pointwise. The exchange of A then gives

    |ρ| = |ℓ*|/16,   ℓ* = (1/πi)∫ (i dθ_a − A) ∧ d log a_out                           (5)

over the marked (w̄,w,A) fibre. CONDITIONAL on that symmetry; the sign and (5)'s normalisation have not been checked independently. Physically ℓ* is a curvature-weighted stub length, which long-stub sewing does not force to zero. With a reflection-symmetric cubic K=0, and the weight moves to the vertical quartic term instead.

This is the off-shell radius effect found in D389. On shell it is the vector field x₃, and ∫dR d/dR[R^{m+1}e^{−aR²}] = 0 shows that the exponent, Jacobian and observable variations cancel together. Dropping any one leaves a false half-order term.

For h≠0, x₃·∂(hR) = 2ρhR²/C has the same grade. Further terms (O(h)w in x₁, and a shift of the displacement mode) are then allowed. They are not evaluated here.

## 5. Ledger and checks

| Term | Value |
|---|---|
| Curvature plus frame index | 2 S₆ |
| (i) PCO at mark, collision or crossing | 0 after the exact contact of §1 |
| (i) free central PCO, exceptional corner | 0 |
| (ii) hard radius, h=0 | (ρ/4C²)R³ |
| (iii) mark bubble, −2κK/C plus vertical | 0 |
| (iii) internal collars and propagators | 0 |

`check_glued_chain.py` computes, with SWY's operators:

- **Bubble.** κ(r) = ⟨X(r)D^{(−1,−1)}(i)A(0)⟩ = −i(3r²−1)/[2r(r²+1)], equal to the value from D = −Qχ.
- **Marked two-BCC disk.** The vertical move of both PCOs from the mark to (bubble point r, w̄) tends to −κ(r)/2. That has the size of the A exchange, 2·¼·κ. The test is that no r-independent remainder is left. This is the decisive equality for (iii).
- **Four BCCs.** With arbitrary PCOs r₁,r₂ at the seam, exchange is −2K(r₁)K(r₂)/C and the vertical term tends to −(1/8C)+2K(r₁)K(r₂)/C. The total is SWY's −1/(8C). At the symmetric point the exchange is zero and the wall supplies everything.
- **Twist correlator.** SWY's quartic integrand is exactly d/dx of (π/2K(x))², the four-twist function.
- **Reduction.** Equation (4) through R³ in a model with ξ¹, one massive field and contact terms. This tests the algebra, not the worldsheet.

The marked two-BCC and four-BCC tests are NUMERICAL: exact rational values at one small collar each (the marked one continued to imaginary angle), within 3 parts in 10³ of the stated limits. In both, the relative sign of exchange and wall is the one that cancels the PCO dependence.

## What this rules out, and what is open

It removes the D389 worry that the missing central PCO must leave a finite residue: it can enter only through x. It does not calibrate the finite-momentum trace-plus-ghost wave, cover RR sources, displaced legs or J≠0, or check the marked annulus.

**Strongest objection:** condition M. The bubble was tested with two BCCs, not on a full six-BCC chain, and a lift that fails to match at a D3-side seam would add a term that (1) omits.

**Next:** compute x₃ in the marked annulus and the marked observable disk on the same collars, and test whether its Jacobian and source terms carry the same ρ.
