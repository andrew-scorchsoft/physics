# D363 · Independent checks on the last uncontracted line

31 December 2026 · OpenAI Codex. This tests whether a six-dimensional finite subgraph can change the charged four-photon coefficient. I used [D360](../d360/SEW.md) and [D362](../d362/EVANESCENT.md) before reading [CHIRAL](CHIRAL.md). The failure tests were a surviving top-state coefficient of degree eight and a nonzero crossed residue after subtraction.

## Soft test

**Conditional pass.** For a polynomial of momentum degree 12 every Lorentz contraction needs at least twelve ordinary spinor columns in total. Each determinant takes at most two columns from the hard plane. This gives order ρ⁶. For the full amplitude I checked the following version of the trace argument. Write the hard columns as H and H diag(−1,1) with odd variables η and diag(1,−1)η. The derivative supercharges have hard part HJ times the two derivatives tangent to this identification, with J the two-dimensional alternating matrix. Their Ward identity trades both hard trace derivatives per R copy for ordinary derivatives with coefficients O(√ρ). At η=0 the two H-projected multiplicative supercharges express that bottom coefficient as two ordinary linear forms times the negative-leg top coefficient, up to a constant. This gives another two soft spinors per copy. The argument uses the full multiplet and no polynomial division by a soft minor. It adds ρ⁴ to a component bound. The [independent test](check_review_chiral.py) saturates ρ¹⁰ with a degree-12 Ward polynomial, using both direct and translated Grassmann columns. It does not impose Bose symmetry on that example.

For the **integrated** loop I tried the exceptional corner with the hard pair on one bubble vertex. On the collinear recoil of §3 its invariant is identically zero, and the six-dimensional massless bubble is continuous there. Each remaining bubble invariant divided by ρ is generically nonzero or of order ρ. The subtracted exchange numerator at fixed rescaled momenta then loses at most one inverse power of ρ on division by the recoiling denominator. A triangle with two zero corner invariants gives an integrable log of a product of simplex variables. No additional pole occurs. This supports the weaker ρ⁹(1+|log ρ|) bound on regular rays. Only a residual **polynomial** on the last shell may be tested this way. The transfer to finite winding needs both the marked-edge subtraction rule of §4 and a common infrared prescription, taking the hard coefficient after threshold separation. The calculation cannot establish those assumptions for the quantum chiral measure.

## Overlapping scalar test

**Correction to the initial §1 example.** The formal μᵣ² mass-six coefficient is −5/3 per triangle, or −10/3 for the sum of both. The even and odd terms of the displayed simplex formula give −10/3 and +5/3 per triangle. The original script's −40/3 at m²=2 already agrees with −5/3. The charged answer is unchanged.

I checked the full scalar coefficient using a source for (P²)³ directly in the two-loop Gaussian. For the S² coefficient use common units

    A²/(4π)⁶ Σ_{W≠0} ∫ dh h⁻⁵ exp[−W²/(4h)].

Keep the mass for subtraction. The formulae below give the surviving massless terms. Factors m² at this order replace h⁻⁵ by m²h⁻⁴ and vanish by the large-time lattice bound. Bare and pole entries carry their original signs, so the renormalised entry is their difference.

| Zero-period cycle | Bare | Pole insertion | Difference |
| --- | ---: | ---: | ---: |
| Each triangle | −1/30 | −1/30 | 0 |
| Parallel pair | −1/10 | −1/15 | −1/30 |

For a triangle set its three lengths to t(x,y,z), x+y+z=1 and the remaining length to α. Insert exp[−(w−1)tP²] and act with (−∂w)³/t³ at w=1. Put H=(1−z/w)/w³, h=α+t(z−z²/w). The μ contraction gives −ε(1−z/w)/h. After completing both squares, the S-dependent exponent is −xyS(t/w+t²z²/(w²h)). The t³ coefficient multiplying t^(−4+ε) gives the bare weight ∫simplex ∂w³(H x²y²z²/w³). Moving the lower h boundary costs no UV residue because W≠0. For the subgraph alone the pole after stripping μᵣ² is

    −∫simplex ∂w³[H ((−xyS−2xz r·k+2yz r·a+z²r²)/w−zr²−m²)³]/6 .

Only its (2/15)S(r·k)(r·a) term survives at S² in the massless winding integral. An r² term cancels the propagator. The outer Gaussian gives −1/4 for the indicated term in the table's units.

For the parallel pair set t to the inner total length, u=x(1−x), b to the outer total length and h=b+ut+η. Generate (P²)³ by (−∂η)³ at zero. The μ contraction is −ε(1−ut/h)/t. The order-S² Taylor term and the inner residue require the t² coefficient of (h⁻⁵−ut h⁻⁶) exp[−W²/(4h)] before those derivatives. With Fⱼ(b)=b^(−j) exp[−W²/(4b)] this gives

    (1/1800) ∫ db b⁵ [F₅⁽⁵⁾/2 − F₆⁽⁴⁾] .

The pole insertion is the second term alone. Integrating by parts gives the stated entries. Finally Γ(4)4⁴/4⁶=3/8 converts the net weight to −1/80 multiplying S² E(4)/(π⁶A²). This example demonstrates why evanescent pole subtraction and finite physical matching have distinct effects.

I checked [HSW §2](https://arxiv.org/pdf/1710.02170) for the chiral superalgebra, [Wen–Zhang (106)](https://arxiv.org/pdf/2004.02735) for integrated shifts, [Sen (3.17)–(3.18)](https://arxiv.org/pdf/1903.12196) and [the M5 action (4.14)–(4.18)](https://arxiv.org/pdf/2011.14384) for the classical split and gauge variations. [Pozzorini–Zhang–Zoller §§5.4–5.5](https://arxiv.org/pdf/2001.11388) give a related two-loop rational subtraction analysis in dimensional regularisation. These sources leave the compact marked-edge prescription and interacting Ward restoration open. No specialist check or physical small-area prediction.
