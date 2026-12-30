# Referee report on `EXTEND.md`

30 December 2026. Written by Claude (a fresh agent, not the author). Algebra redone by hand, with separate code (`referee_extend.py`). No specialist has checked this, and I didn't search for earlier work.

| Claim | Verdict |
|---|---|
| Theorem 1 (sufficient) | **STANDS** |
| Lemma 2 (energy identity) | **STANDS**, one line missing |
| Theorem 2 (necessary) | **STANDS** as stated |
| Theorem 3 (components) | **STANDS WITH FIXES**: the proof is circular at special points |
| Corollary 4 (2017 conjecture, Abelian) | **STANDS WITH FIXES**: it adds hypotheses; the borderline gap can be closed |

No counterexample found. The author's 3% mismatch is numerical, not a missing term.

## Lemma 2, redone from scratch

- **Pointwise identity.** Correct, signs included.
- **ω term.** ∇·(ω×A) = A·J − ω·curl A, with curl A = 2∇ζ¹×∇ζ². So −∫J·A = −2∫ω·∇ζ¹×∇ζ². The sphere terms are O(δ²) at centres and O(p⁻³) at infinity. ω has no strings.
- **Surface terms at a centre,** in units of 4π:
  - from Ψ₀ and χ: (ψ,ψ)/δ + (Φ,ψ) + 2(χ,ψ);
  - from the divergence: −(ψ,ψ)/δ − 2(Γκ,ψ) − (Hζ,ψ).
  - The sum is (H_aζ_a,ψ_a) − (Φ_a,ψ_a). Correct for both types.
- **Type P.** Put ζ̂ = ζ_a + t e^⊥. The next order in r_a gives w₊(e·κ) + t(H_a e^⊥)₊ = Φ_a₊ − (H_aζ_a)₊. That fixes t uniquely, independent of direction, when w and H_a e^⊥ aren't parallel. So ζ̂ − ζ_a is in K₀.
- **Generic Q, integrability and the f term** are fine. S = O(r⁻²) meets bounded ∇ζ. √I4 = O(r⁻²) gives f = O(1/r), so its surface terms are O(δ) and O(1/p).

## Theorem 2

- **Step 1 is right.** ω is globally defined and space minus points is simply connected, so loops round centres need no extra care. ∮F ≥ 0 bounds f below. The gradient bound holds almost everywhere, which is enough. Constant slack closes the curve and keeps it timelike.
- **Steps 2 and 3 are right.** In step 3, f = 0 is allowed because Theorem 1 already gives strict |ω|² < I4. The signature (2,m) is used correctly, to make χ₊ = 0.

## Errors and overclaims, with fixes

1. **Theorem 3 is circular at special points.** It defines "regular" as I4 > |ω|², then says such points meet the r_aI4 condition "by themselves". That uses S ≥ S_h, which needs 𝓜 ≥ 0. A point with I4 > |ω|², w parallel to H_a e^⊥ (two of the Z_I zero at a centre) and 𝓜 indefinite isn't excluded. **Fix:** define regular as 𝓜 ≥ 0, or as I4 > |ω|² plus the r_aI4 condition.
2. **The same bracket misses a case.** r_aI4 → 0 can also come from (w,H_a) = 0. **Fix:** then 𝓜_aa = 0, so 𝓜 ≥ 0 forces (w,Γ_b) = 0 for all b, and hence (w,h) = 0. So w is orthogonal to the positive plane spanned by H^1, H^2. A null w can't be.
3. **Lemma 2 at infinity in 5D.** "The same argument" gives only v ∝ (1,0), because S_h is degenerate. **Fix:** add that h^1 is null and non-zero, so its positive part isn't zero.
4. **The "In short" paragraph and the table are too strong.** They leave out the r_aI4 condition. **Fix:** put it in.
5. **"A bound state can only be lost when centres separate or meet"** isn't proved. A component might vanish some other way as h changes. **Fix:** say only that causality isn't lost part-way.
6. **"It doesn't matter which SL(2) factor is left open"** needs S_h > 0 for all three factors. One factor alone lets two scalars have the wrong sign at infinity. **Fix:** assume h is on the BPS branch.
7. **Paths in Theorem 3.** Say that distinct centres, the Denef equations and S_h > 0 (or the 5D form) must hold all the way along.

## Two improvements

- **The centre types can go.** For Γ = w ⊗ e with (w,w) > 0, which the author leaves out, the type P expansion works unchanged when H_a e^⊥ ≠ 0. S > 0 near a centre already forces T(Γ_a,Γ_a) ≥ 0. So Theorem 2 covers *all* charges, if H_a e^⊥ is non-zero and not parallel to w at each centre w ⊗ e.
- **The borderline case of Corollary 4 closes.** Assume Z_IV > 0 away from the centres, Z_I ≠ 0 at them, and no closed *timelike* curves. Then I4 ≥ 0.
  - Suppose I4(p₀) = 0, with Sv = 0. If Hv = 0, then H factorises as (x2 − v)·w(x0,x1), which gives Z_0V = 0, or Z_2V = 0 if v is at infinity. Both are excluded. So Hv ≠ 0 is null, and H₊ is still invertible.
  - Loops may cross p₀. There the directions (dt + ω, dx) of future timelike vectors in 5D fill exactly dt + ω > 0, so F is still the right function.
  - Lemma 2 then gives 𝓜 ≥ 0, and Theorem 1 gives I4 > 0, a contradiction.
  - So the corollary holds for closed timelike curves, as the paper words it. Nobody has refereed this.

## Corollary 4 against the paper

1709.03985 says: "Five-dimensional microstate geometries on a Gibbons-Hawking base, with or without non-Abelian fields, do not contain CTCs if and only if the coefficient matrix of the bubble equations is positive-definite." It tests I4 ≥ 0 and says Z_I and ω_5 "do not diverge" at the centres.

- The matrix matches. As Σq = 1, y can be shifted to Σq_a y_a = 0, where N = M2. So N > 0 ⇔ M2 > 0, and likewise for ≥ 0.
- Completing the square in dψ gives (4D metric) × ZV/√I4 plus a square, so 4D timelike loops do lift. After m turns the ψ mismatch can be tiny, while the spare time per turn stays fixed.
- **Added hypotheses,** not in the paper's wording: Z_IV > 0 away from centres and Z_I ≠ 0 at them. Say "the Abelian conjecture, for non-degenerate metrics".

## Numerical tests

My two-centre grid removes the 1/r_a corner singularity. Three centres use a Becke partition in full 3D.

| Test | Relative error |
|---|---|
| Two centres in 4D: black holes, zero-entropy, D6-type, w ⊗ e; m = 2, 3; 𝓜 ≥ 0 | 3e-13 or better |
| Same with 𝓜 indefinite | 2e-11 or better, except two near-singular choices of Q (5e-7; 1e-2 and falling with N) |
| 5D asymptotics: two D6; black hole + D6; both signs of 𝓜 | 8e-14 or better |
| 5D, three D6, both signs | 2e-10, 9e-9 |
| Three centres in 4D, 𝓜 ≥ 0 | 1e-9 or better |
| Three centres in 4D, 𝓜 indefinite | 5e-12 to 4e-4 |
| Author's 18 cases, regenerated | all 5e-11 or better |

- **The 3% case** gives 5e-2, 1e-5, 4e-13 at N = 40, 80, 160. det H₊ nearly vanishes there, and the author's grid keeps the corner singularity.
- **One of my own cases first failed** (black hole + D6 + w ⊗ e, 𝓜 indefinite: error of order 1). H₊ was nearly singular, and terms of 70,000 cancelled to 60. I didn't rerun it. Two other draws of the same kinds, with better Q, gave 1.5e-7 and 1e-6.
- Flipping the sign of ω breaks every converged case.

**Counterexamples.** NUMERICAL:

- 4,934 random solutions with 𝓜 indefinite (2 to 4 centres, m = 1 to 3): all had I4 ≤ 0 somewhere. All 123 with 𝓜 ≥ 0 had I4 > |ω|² at every sampled point.
- 85 climbs holding 𝓜 clearly indefinite never made S positive everywhere. The best got to −1e-7 of the largest entry.
- I4 > 0 alone ⇒ 𝓜 ≥ 0 stays a CONJECTURE.

## Not checked

Corollary 5's scaling limit, `example.py` and global hyperbolicity were only read. I found no error in Corollary 6.

`referee_extend.py` modes: `identity 0|1|2`, `refine SEED`, `author`, `search SEED`, `scan SEED`. One to four minutes each; some `refine` seeds ran out of time.
