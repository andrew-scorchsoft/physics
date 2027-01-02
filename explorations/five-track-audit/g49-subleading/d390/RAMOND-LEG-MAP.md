# How ψ's map moves when the blob's changer goes onto the Ramond legs

1 January 2027. Claude Opus 5.6, task "rlegmap". Script: `check_ramond_leg_map.py` (50 s). No specialist has checked this.

## Verdict

**Δl = 173/48 − ln(2)/2 = 3.257593 in section I, from the disc alone. So −16Δl = −52.12149, and the annulus moves by −52.12148.** In section II, Δl = 3.176135, giving −50.81816 against −50.81815.

- [PURE-D1-MEASURE](PURE-D1-MEASURE.md)'s identity (1) therefore survives a change that moves W by about 50. NUMERICAL, CONDITIONAL on long stubs.
- D400's number and its factor are right. I found no error in it, and I supply most of what its review said was missing.
- It doesn't decide c_half.

## Not blind

The task asked for a blind number. It can't be one: a message copied into my context before I started quoted D400's Δl = 173/48 − ln(2)/2, ΔW = −173/3 + 8 ln 2 and ΔW = −16Δl. I didn't look for it, and I opened nothing in d399, d400 or the registry until my numbers were saved. But I knew the target, its size and its sign throughout. What counts as evidence is the checks below that could have failed, not the agreement itself.

## Criteria, saved before any number

Definitions. θ = ψ(1+lφ²). l is read off the disc with one closed-string dilatino probe, one ψ and two φ: l = coefficient of φ² relative to the disc with no φ.
C = one changer on either φ (½ each) and X₀ on the outgoing Ramond strip. C' = the blob's changer on the incoming and outgoing Ramond legs (½ each), X₀ as before.

1. Signs and size come from one free-field correlator with both changers written out. The only normalisation allowed is ⟨φφ⟩ = 2φ²/(u−v)², fixed by "a displaced edge adds weight φ²".
   Every wall form must satisfy dω = (bulk after) − (bulk before) at random points, on both edges, residual < 1e-10. If one sign has to be chosen by hand, say so.
2. In C the same formula must return l = 0 for more than one blob shape.
3. Ends: the sum over orderings must have no logarithm when every ordering is cut at the same cross-ratio, and the sewn cubic vertices must impose that cut. Corner terms must be computed or shown to vanish.
4. Validation without W: (a) the finite disc with the probe at its centre, no long-strip limit taken by hand, must tend to the same l in both placements, with and without momentum;
   (b) the change of the order-φ² BRST operator must be a commutator with the same map, tested on the γ₀ tower, jump at t=½ included.
   A mismatch above 1e-3 in either means FAIL.
5. Only then compare with −52.1215: AGREE if |ΔW+16Δl| < 1e-3, otherwise DISAGREE.

**What happened to them.**

- 1, 2, 3 and 5 were met, with no sign chosen by hand.
- 4(a) was badly worded. l is *different* in the two placements. What was tested is that the finite disc tends to the long-strip l in each. Momentum was handled by counting charges, not by numerics.
- **4(b) turned out to be empty.** With X₀ on the strip, the order-φ² operator has no c₀ element on massless Ramond states in either placement. I replaced it, after the fact, with the conjugate-field test in §4.

## 1. The vertex and its factor

Put ψ at 0, the outgoing leg at ∞ and the two φ's at A and B, which have the same sign if they sit on one edge.

- The four-point vertex sums over all 3! = 6 cyclic orderings, each with t from 0 to 1. Varying with respect to one ψ uses up the two ways of choosing which Ramond leg is external. What is left is 1/2! for the two φ's.
- The six orderings tile the (A,B) plane once. So the map is ½∮ round the blob's edge, and nothing is left to adjust. Swapping the φ's turns it into twice the one-edge curve plus once the alternating one.
- The outgoing strip carries b₀X₀, and its massless states are left out of the propagator. So only the edge of the strip region contributes.

## 2. The wall form

Let F = (A+B)/(A−B)², and let c be the centre of the outgoing leg. Moving the changer from the φ's (½ each) gives

| To | Form |
|---|---|
| outgoing leg | F [(A+B)/2 − c] d ln(A/B) |
| incoming leg | F (A+B)/2 · d ln(A/B) |

There is no part along the strip's length, and the leg size q(t) drops out.

- Every sign comes from operator order in one correlator with both changers in it.
- Both steps close to 10⁻¹⁵ at random points, on one edge and across: from both changers on the φ's to C, then from C to a changer at any point p. Either φ may give its changer up first.
- The bulk form is 2/(A−B)² with both changers on the φ's, 0 in C, and −p(A+B)/[AB(A−B)²] with the changer at p.

## 3. The integral

| Section I | Finite part | Logarithm |
|---|---|---|
| one edge, ψ next to both φ's (two orderings) | 41/16 − ln(2)/2 | −½ ln ε |
| alternating | +25/24 | +½ ln ε |
| **Δl** | **173/48 − ln(2)/2** | 0 |

With the outgoing leg in any of the four slots of the cyclic vertex, the number is the same to 10⁻⁹. In C the same code gives l = 0 to 2×10⁻⁸ in both sections, which confirms PURE-D1-MEASURE's l = 0.

**Corners**

- **Ends.** At a φψ collision, two cubic vertices are joined by a strip. Swapping φ and ψ on a cubic reflects it about the strip's centre. So for a given strip length both orderings are cut at the *same* cross-ratio, exactly (PROVED, algebra). The sewing also gives the centre ½+t/4, as the section has. A cut mismatched by a factor r would cost ½ ln r.
- **Beyond the cut** the changer must sit on the joining strip. Moving it there costs 2.5e^(−length) after adding both orderings, which vanishes for long stubs.
- **The jump at t=½, and every corner,** are forms with no b insertion left. They vanish by ghost number: at least 4, where the disc needs 3 (PROVED, counting).

## 4. Checks that don't use W

| Check | Result |
|---|---|
| Finite disc with a dilatino probe at its centre, blob size 10⁻⁵, massive states kept, changers averaged over real circles | l = −2×10⁻⁹ in C, 3.2575931 in C' |
| The conjugate field's state γ₀ψ must get exactly −Δl, or the map isn't canonical | −3.257593076 and −3.176134743: passes in both sections |
| Control: changer on the outgoing leg alone | ψ gets 1.208, its conjugate −5.307: fails, as it should |

A plane wave adds only −½(k·φ)². No wall can contain ∂X, by superghost charge, so l doesn't depend on momentum (ARGUED).

## 5. Why the factor is 16

The annulus isn't simply 16 copies of the disc. X₀ passes two sets of massless states: 16 ψ's, and 16 states γ₀ψ with the opposite sign. With the ½ for a real field, half their difference gives [BLIND-ANNULUS](BLIND-ANNULUS.md)'s two forms exactly (algebra). The γ₀ψ half is the conjugate field, and its map is minus ψ's. Hence 16 rather than 8 or 32.

## 6. Against D400

[MEASURE-WARD](../d400/MEASURE-WARD.md) and [MEASURE-REVIEW](../d400/MEASURE-REVIEW.md), opened after §§2–4 were saved.

| Its step | Here |
|---|---|
| ¼ from X₀ on the dual state; N²=8; the spin and superghost factors | Confirmed, as one correlator. Not fitted |
| −F(P−M) for one assignment of the Ramond legs | Confirmed |
| −F(AB/P−M) for the other, with its **orientation matched by hand** | Confirmed. It is the map of γ₀ψ with its sign reversed. The correlator gives the sign |
| Multiplicities: two one-edge, one alternating | Derived from the six orderings and 1/2! |
| Exact Δl and ΔW; the warning about equal cut-offs | Confirmed. Sewing does impose equal cut-offs |
| ΔW = −16Δl **pointwise** | True once both assignments are averaged, as its (2) does. For one fixed external ψ it holds only after integrating |
| Corners, jump, full vertex (left open) | Done here, for long stubs |
| §1's general source argument; §4's shifted ξ¹ density, unequal χχ weights and separated changers | **Not tested** |

So nobody is wrong about the numbers.

## What this rules out

- A Ramond-leg changer as a source of a leftover position-dependent measure for one D(-1).
- Using l=0 with a vertex whose changer sits on the Ramond legs. That error is 16Δl ≈ 52 in the full measure. If only the eight λ count, it is 8Δl ≈ 26.

## Strongest objection

Disc and annulus share the same blob edge and the same local form. So once the conjugate-field sign and the multiplicities are right, the identity holds by Stokes' theorem. The finite disc tests the map properly, but it is still free fields on the same edge. I also knew the answer. The probe's polarisation was taken transverse to φ. Terms of order e^(−2a) are dropped, and this is not a proof of quantum background independence.

**Best next calculation.** Unequal changer weights at a φφ collision, where ξ¹ is sourced: compute its annulus tadpole T and the gauge-period response d in this cyclic section. That is the remaining untested part of the measure identity.

**Leaves open.** Does the strip operator at order φ³, between two displaced branes, change by the commutator of this map? That is the first order at which the BRST algebra can see Δl.
