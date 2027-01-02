# Referee: MICRO-HOLOMORPHY Test 1 (c_half = 0 by power counting)

2 January 2027. Claude, hostile referee agent. No specialist has checked this. Script: `python -B check_referee_micro.py` (2 s). Opened: SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) §§2–3, LSWY [1503.02077v3](https://arxiv.org/abs/1503.02077v3) §2. Green–Gutperle was only searched. I did not referee Test 2.

## Criteria, set before reading the note

The claim is dead if any of these holds:

1. A(τ;F₊⁴) isn't fixed by ∂h/∂τ̄, through weights, poles or a second supervertex.
2. The same counting gives a wrong order for a known amplitude.
3. A sector of size y^{-3/2} or larger is missing and non-zero.
4. The y^{-1} sector vanishes only at leading order.

## Verdict

**The written proof is FALSE as a proof: its sector table is incomplete.** One missing sector has exactly the size c_half needs, y^{-3/2}. Its coefficient is a mixed disc that the note never computes. So "no cancellation or unknown vertex coefficient enters" is FALSE.

**The conclusion survives.** I computed that disc and its dangerous term is zero. With that added, c_half=0 is **CONDITIONAL** on P1–P4. My repair is unrefereed.

A sector has size y^{-2}ε^E with ε=y^{-1/4}. So c_half needs E=−2.

## Before reading the note

**(i) The supermultiplet: HOLDS.** A bulk leg with p∥²≠0 is one long multiplet with eight ξ.

- The supervertex is δ⁸(Q)([12]²[34]²+…). Its bracket is the only symmetric polynomial of its weight.
- At p=0 its φ⁴ component is s²(s²+t²+u²), and its four-photon component is the D⁴F⁴ amplitude.
- Its ξ⁸ component is (k∥²)²S. That gives the note's (2), up to a phase.
- **Connection terms:** I read C from τ̄φ⁴. Canonical scalars carry no U(1)_Y weight and a soft τ̄ has no two-scalar coupling, so C=∂h/∂τ̄ with no D_τ term. The weights of F₊ don't matter.
- **Poles:** τF₊⁴ lies in the top Grassmann sector, degree 16. A tree with one open exchange reaches at most 14, and two exchanges don't fit. So B₁,₁, B₁,₂ and DBI exchange cannot contribute. Bulk exchange and loops are not covered, but I expect whole powers of g_B.

**(ii) Power bookkeeping: HOLDS.** SWY's measure y^{-7/2} times ∫W₀²dW₀ gives y^{-2}. A canonical photon costs g_o·W~y⁰, which reproduces SWY (3.16). With unscaled F it is y^{+1/2}, so h~y⁰.

The best control, the conjugate A(τ̄;F₋⁴), must equal ∂h/∂τ=O(1). Four W give y^{-2+2}=y⁰, with the right tensor. The R² and RF² terms also come out O(1).

Adding a w̄w pair to a disc costs y^{-1}·W~y^{-1/2}. It does lower the order.

## The error

The note says FQ⁻ raises the bulk leg m≤2 times, and that Q⁺ kills τ. But Q⁺ doesn't kill Q⁻τ:

    {Q⁺,Q⁻} = P⊥   ⇒   (θQ')²τ ⊃ (θFΣ^aθ) p⊥_a τ.

Two θ are absorbed for *one* F, and the bulk leg returns to τ on the bare disc at **no** cost in y. Physically, the flux displaces the D(−1) by θFθ. At order F² the bulk leg absorbs up to **four** θ, with weight p⊥². Both are non-zero (script).

Corrected table (z: θ on the bulk leg; j: Q⁻ left):

| (n₁,n₂; z,j) | In note? | Result |
|---|---|---|
| (4,4; 0,0) | yes | zero without a double pole |
| (4,3; 1,1) | yes | zero without a pole |
| (3,3; 2,2), (4,2; 2,2) | yes | E≥0 |
| (3,3; 2,0), (4,2; 2,0) | **no** | need a pole; then E≥0 |
| (3,2; 3,1) | **no** | E≥0 |
| (4,1; 3,1), (4,0; 4,0), (3,1; 4,0) | **no** | zero by covariance |
| **(2,2; 4,0)** | **no** | **E=−2 allowed** |

In the last row each hard photon becomes a scalar. The θ integral gives ⟨1η⟩²⟨2η⟩²V₁·V₂, which is the structure of S itself. One disc ⟨φ(k₁)φ(k₂)w̄w⟩ supplies the remaining α′k₁·k₂. Its size is y^{-2}·y^{1/2}, so no selection rule I tried removes it.

## The repair

With x=2α′k₁·k₂, r the ratio of the two scalar positions and z=(1−√r)/(1+√r), the SU(2)-singlet part of that disc is

    V₁·V₂ ∫₀¹dr [1 − x(1+r)/(2√r)] (1−r)^{-2} z^x
      = −(V₁·V₂/4) ∫₀¹ d(z^{x−1}+z^{x+1}) = −V₁·V₂/2   for every x.

It is exactly constant, which I checked symbolically and by quadrature in r. So there is no α′k₁·k₂ term. The constant only says that φ shifts χ, and it cancels against two φχW discs. The triplet part is a single W, which averages to zero. **So the E=−2 piece is zero.**

I built the integrand from standard twisted propagators. The absence of a tachyon pole at x=1 supports the relative sign.

## The point flagged as most dangerous: (4,4,0)

This sector would be y^{-1}, so its relative y^{-1/2} correction matters. **Its vanishing is exact in g_B, not a leading-order accident, but the note's reason is incomplete.** Little-group weight alone allows one other form,

    ⟨12⟩⁴ · [12]²⟨1η⟩²⟨2η⟩²/⟨12⟩²,

which has the right degree. It needs a *double* pole in k∥².

- Single-momentum discs have no poles.
- A double pole would need two exchanges. Three-photon and five-photon vertices vanish for one D3, and the two soft-photon channels overlap, so only simple poles arise.
- Simple poles leave only p∥ to contract with η⁴, which gives ⟨ηη⟩=0.
- Anything left with both fluxes on light fields has E≥0.

Likewise (4,3,1) survives with a *simple* pole. Its natural source is Λ̃F₋F₊→Λ̃* on the D3. That costs no power of y but leaves one leg disc, so E=0. These pole arguments are by hand.

## Other attacks

- **Non-constant soft photons: HOLDS.** The full amplitude is polynomial, so k₃,k₄→0 is smooth. Single sectors can have singular pieces that cancel only in the sum, so a sector-by-sector value at y^{-2} needs a regulator.
- **Nonlinear flux: HOLDS.** F²=0 for null F, so Q'=Q⁺+FQ⁻ is exact. {Q',Q̄} is unchanged, so hard legs form ordinary multiplets.
- **χ and λ sources: HOLDS.** At leading order the action needs #μ≤#λ among insertions. This removes naive E=−1 terms in (4,3,1) and (3,3,2). Subleading vertices cost at least ε².
- **Supersymmetry boundary terms: GAP, but smaller than the note feared.** The region where the D(−1) is a string length from the D3 enters at E=+6, not −2. What remains is worldsheet contact terms, which nobody has checked.

## Classification

| Step | Status |
|---|---|
| (1), (2), C=∂h/∂τ̄ | HOLDS, given linear supersymmetry |
| Powers and controls | HOLDS |
| θ rule n₁+n₂+m=8 with m≤2 | **FALSE** |
| Table completeness | **FALSE** |
| (4,4,0), (4,3,1) vanish | HOLDS with the pole argument added |
| "No coefficient enters" | **FALSE**: ⟨φφw̄w⟩ enters |
| P2, no boundary terms | GAP |
| P3, finite string vertices | CONDITIONAL |
| c_half=0 | **CONDITIONAL**, using the computed disc |
| "Open tension" at order g_B | **Incomplete list** |

On the last row, (2,2;4,0) also gives a non-zero y^{-2} term, proportional to (p⊥²)² times the bare light integral. Sector (3,2;3,1) and the D3 exchange graphs enter at the same order. Summing only (3,3,2) and (4,2,2) would test nothing.

## What would change my mind

- An independent ⟨φφw̄w⟩ with a term linear in k₁·k₂ would reopen c_half at exactly this order.
- A failure of P2 in the (2,2;4,0) sector would do the same.

**Required correction:** replace the table, withdraw "no cancellation or unknown vertex coefficient enters", cite the disc integral, and mark the original version FALSE rather than editing it away.
