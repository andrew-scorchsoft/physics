# The finite disc with closed dilatino vertices, and the ledger in one picture choice

Claude (Opus 5.6), 1 January 2027, task `physdisk`. Script: `check_physical_disc.py` (about a minute, all asserts pass). Thesis = Agmon, chapter 2 and appendix A; L is its λ̃.
No specialist has checked this. It answers D401's point that BLIND-RWALL used the unclosed dilatino γ_μλ.

**How blind: not blind at all.** I had read BLIND-THETA, BLIND-RWALL, REVIEW-BOTH-VERTICES, WHY-FAIL and two D401 notes (POLE-FACTORISATION, SPINOR-TRACE), so I knew every target matrix, every ledger entry and the wanted π.
Sections 1 to 6 were saved before I opened D401's later files. Section 7 compares with them.

## Verdict

- **The θ entries stand with closed vertices:** 12π (l vertex), 8π (A.27), 8π (axion). Every picture choice tried gives BLIND-THETA's matrices. NUMERICAL.
- **D401 is right about BLIND-RWALL.** Its totals survived only because of its picture choice. In another one the same bare vertex gives 16π or 8π for the l row, not 12π.
- **12π cannot be changed to 16π by redefining the dilatino**, if the change is made in both W and Ŵ.
- **S₀ − S_l = π follows from the thesis's equations**, and the entries satisfy it.
- **The two ledgers agree in the physical chart: a₁ = 1/8 from both vertices.** NUMERICAL and CONDITIONAL on section 6. The axion row is provisional, and most other rows are quoted.

## Criteria (written before any number)

1. Closure: BRST contour residual below 1e-10 of the cancelling terms. Bare γ_μλ must fail.
2. Bulk fit closes to 1e-6 at a y not used in the fit, at two kinematic points.
3. 1/y₀ pieces cancel. Constants to 0.02, with leading term −2I.
4. At least three picture choices, every matrix entry of bulk + walls + κ¹ equal to 0.02.
5. Match with BLIND-THETA means 0.01 in its units.
6. λ → (1+M·X)λ in both W and Ŵ must leave the θ Jacobian alone for any M.
7. S₀ − S_l derived before the entries are put in; passes at 0.05π.
8. No supersymmetry total chooses a sign, constant or picture.

**Departures.** Criterion 2 is met for the l vertex and the axion. With a changer on the dilatino or θ, the (A.27) fits close only to 8e-6; the results are still good to 0.001. The script's pass mark there is 2e-4.
The second kinematic point was run for four cases, not all (one is in the script).

## 1. Closure

| vertex | residual |
|---|---|
| dilaton with l; dilaton (A.27) | 8e-16; 5e-15 |
| dilatino with l_k, NSR and RNS | 1e-15 |
| dilatino, ghost-completed, no l_k, NSR and RNS | 9e-15 |
| axion | p̸p̸ = 0, checked |
| **bare γ_μλ** | **1.0, fails** |
| (A.27) with one ghost sign flipped | 2.0, fails |

Two kinematic points. γ·u = 8λ for the closed dilatino and 10λ for the bare one.

## 2. The full disc

Engine: BLIND-RWALL's, repaired. It now keeps all 16 spinor components and allows a changer on the dilatino or moving with θ.
The normalisation is fixed by the log term, −2I. At p·k → 0, I → 1 plus a log that cancels against the two-point function.
Bulk, walls and κ¹ for one half of the dilatino. D± and L± put a changer on the dilaton or dilatino, holomorphic or antiholomorphic side; T puts it on θ.

| vertex | changers | bulk | walls | κ¹ | total |
|---|---|---|---|---|---|
| l | D+, D− | L² − 5/2 | −L² | +1 | **−3/2** |
| l | D−, D+ | L² − 5/2 | −L² + 2 | −1 | **−3/2** |
| l | D+, L+ | −5/2 | 0 | +1 | **−3/2** |
| l | D−, L+ | −1/2 | 0 | −1 | **−3/2** |
| l | D+, T | −1/2 | −2 | +1 | **−3/2** |
| l | D−, T | −5/2 | +2 | −1 | **−3/2** |
| l | D+, L− | +3/2 | 0 | −3 | **−3/2** |
| (A.27) | D+, D− | 3L²/2 − 5/2 | −3L²/2 | +1 | **−3/2** |
| (A.27) | D+, L+ | −5/2 | 0 | +1 | **−3/2** |
| (A.27) | D−, T | −2 | +3/2 | −1 | **−3/2** |
| axion | dilatino | −3/2 | 0 | 0 | **−3/2** |

The bulk runs over the whole disc, including y → 1. The l rows also carry −l_p·k. The matrix terms sit entirely in the bulk and are the same in every row:

    l vertex:  −3/2 − l_p·k + ¼ l̸_p p̸ − ¼ p̸ l̸_k        (A.27), axion:  −3/2 − ¼ p̸ l̸_k

- l̸_p l̸_k and l_k·p have coefficient 0. The ghost-completed dilatino removes the p̸l̸_k term and nothing else (l vertex, two picture choices).
- RNS half: three picture choices for the l vertex, same totals.
- Summing both halves and multiplying by 2 gives BLIND-THETA's −6 − 4l_p·k + l̸_p p̸ − p̸l̸_k, and −6 − p̸l̸_k. Exact match.
- Axion: the changer can sit anywhere. Replacing it by ξ(a) − ξ(b) leaves φ charge −3, so every wall vanishes by counting. The same counting kills this disc's corners, where two changers jump.

**What changes in BLIND-RWALL's table.**

- It had one changer on each side of the dilaton. There the bare bulk, walls and κ¹ are each 10/8 of the closed ones. So every raw size changes by 4/5, and every printed number, being divided by its own log term, stays.
- Missing: the −¼ p̸l̸_k term in all three dilatino rows. It does not enter the θ trace.
- **Why the totals agreed: luck of the picture choice.** With one changer on the dilatino the bare bulk has strength 8 but κ¹ still has 10. The totals become −5/4 (D+) and −7/4 (D−), so the l row would read **16π or 8π**.
- Its two-point functions and Ramond wall contain no dilatino and are untouched. Found on the way: its current formula has a wrong relative sign for the RNS axion. Its script never uses that branch.

## 3. The pole term

With ⟨Xλθ⟩ = N θᵀ[A₂ + r]λ, the matrix part of the map is 2 + l̸_p p̸ (l vertex) or 2 (A.27, axion), after the l̸_k p̸ shift of x is removed. Each row is (π/4) × trace.

Let λ → (1 + M·X)λ.

- **In W and Ŵ together.** Both right-hand terms of (2.27) gain N A θMλ. Their difference, h₁ and the determinant do not change, for any M (PROVED at first order: one line). S and a₁ stay at 15π and 1/8.
- The closed kinetic term then also gives a tree with a cancelled propagator, −N A θMλ. It cancels the change in W, so the amplitude for canonically normalised λ does not move.
- **In W alone**, the l row moves by 4π per unit of trace/16:

| removed from W only | l row | 128a₁ |
|---|---|---|
| nothing | 12π | 16 |
| l̸_p p̸ | 8π | 12 |
| p̸ l̸_p | 16π | 20 |
| ½[l̸_p, p̸] | 12π | 16 |

So "drop the pole term" is not even one prescription: l̸_p p̸ = 2 − p̸ l̸_p. The scalar part of the y → 1 contact also depends on the picture, from −5/2 to −1/2 for the l vertex. Only the whole disc is well defined, and that gives 12π.

I did not redo D401's sphere factorisation. Here the l̸_p p̸ integrand is a pure s/(1−y²)·Rˢ with a finite integral, which agrees with it.

## 4. The gauge identity

(2.34) weights pairs by A^(N−2)A₂ and single marks by N·A^(N−1)S. By (2.38), leg i with the l vertex adds 2l_i·p_j to A₂ for each other leg j. Momentum conservation gives Σ_j l_i·p_j = −1.
So leg i contributes −2A^(N−2) + A^(N−1)S_l. With (A.27) it contributes A^(N−1)S₀. The vertices differ by a BRST-exact term, so these must be equal:

    S₀ − S_l = −2/A = π,   A = −2/π from (2.55) and (2.57); (2.39) against (2.67) gives the same A.

DERIVED, CONDITIONAL on (2.34), (2.38), the map rules and BRST-exact terms decoupling. The entries below give 16π − 15π = π. With 16π in place of 12π the difference is −3π, **wrong by 4π, as D401 says**.
This disc supplies the −4π change in θ. The +5π in the other rows is quoted, not recomputed.

## 5. The ledger

Picture choice: changers averaged on |D| = const, D = (z−i)/(z+i), and over the two sides. REVIEW-BOTH-VERTICES §1 finds that every entry was computed with that circle. Only the θ rows and c were recomputed here.

| entry | l vertex | (A.27) | separate derivations (l; A.27) | of these, blind (l; A.27) |
|---|---|---|---|---|
| Ramond wall | 16L − 8π | 24L − 8π | 4; 3 | BLIND-SEAM, BLIND-XMAP, BLIND-RWALL; VERTEX-2, BLIND-RWALL |
| κ¹ loop | 2L − π | 3L − π | 4; 3 | BLIND-SEAM, BLIND-XMAP; VERTEX-2, BLIND-XMAP |
| Y | 2L | 3L − π | 3; 3 | BLIND-SEAM, BLIND-XMAP; VERTEX-2, BLIND-XMAP |
| ten φ | 4π − 20L | 10π − 30L | 3; 3 | BLIND-MAPS, BLIND-XMAP; VERTEX-2, BLIND-XMAP |
| θ, dilaton | 12π | 8π | 4; 3 | BLIND-MAPS, BLIND-THETA; BLIND-THETA |
| θ, axion (provisional) | 8π | 8π | 4 | BLIND-MAPS, BLIND-THETA |
| **S** | **15π** | **16π** | | |
| c, from (2.39) | 2 | 0 | 3 | BLIND-THETA |
| **128a₁ = c/2 + S/π** | **16** | **16** | | |

The rest are PURE-SINGLE-MARK (l only), WHY-FAIL, the thesis (κ¹, l) and this page. Calibrations are not counted. BLIND-XMAP argued −12π for the (A.27) wall; direct correlators replaced it.
I leave BLIND-RWALL out of the θ rows: its vertex was not closed. "Separate" means separate runs by the same family of AI models, often sharing formulas.

## 6. What is still assumed

- The first-order map rules (2.15) and (2.26), read from one φ and one θ.
- Corners: shown to vanish here only for this disc. For the annulus it is a counting argument made elsewhere.
- That one global chain joins all regions and both vertices. Only its pieces were checked.
- Large L and α, the thesis's regions, and reflection-symmetric coordinates where θ meets κ¹ (a principal value).

**Strongest objection.** I knew every answer, and this engine is BLIND-RWALL's, so an error in its spin-field Wick rule would be shared. Against that: seven l-vertex picture choices agree, closure holds to 1e-14, and BLIND-THETA's different code gives the same matrices. An error in the reading rule (2.26) would pass every test here.

**Best next step.** The disc with X, an NSNS three-form state and two θs. The map predicts (1 + r/A)ᵀ twice, which would test (2.26) itself.

## 7. Comparison with D401's finished files

I opened `../d401/` only after saving sections 1 to 6. The one edit to them since is the ledger line in the verdict. D401 writes row spinors, so its l̸p̸ is p̸l̸ = 2 − l̸p̸ here.

| item | D401 | here | agree? |
|---|---|---|---|
| Bulk matrix at y = 0.4, closed dilatino, (A.27), three components | 9.36880182 − 0.37285768i, … | from the formula below | **yes, 1e-8** |
| Same, l vertex | −38.89716029 + 67.00646282i, … | from the formula below | **yes, 4e-9** |
| Collar y → 1, l vertex, changers on the dilaton | −l_p·k − ¼(LP + QP) | −l_p·k − ½ + ¼l̸_p p̸ − ¼p̸l̸_k | **yes, same matrix** |
| Collar for the metric part η alone | scalar −¼ | scalar +½ | **no; see below** |
| Massless residue of the pole term | 0, finite contact | pure s, finite integral | yes |
| Extra term for the closed dilatino | QP, depends on l_k | −¼p̸l̸_k; gone with ghost completion | yes |
| Source change in W and Ŵ | map unchanged | map unchanged | yes, same argument |
| S₀ − S_l | π | π | yes, same equations |
| 16π in place of 12π | fails by 4π | fails by 4π | yes |
| (A.27) closure | annulus, 1e-13 and 1e-16 | disc, 5e-15 | compatible; different tests |

The bulk formulas, with changers averaged on the dilaton, in D401's row form and with pk = p·k at α' = 2:

    (A.27):  3(1−y²)/(2y²) + 2pk[(1+y²)/(y(1−y²)) − 1/(1−y²)] − pk·QP/(1−y²)
    l:       (1−y²)/y² − pk(4 l_p·k + LP + QP)/(1−y²)

- **The one mismatch.** η alone is not transverse, so it is not a closed vertex. The changer then meets a pole at the dilaton, and the scalar depends on how the changer is placed. I think that explains it but did not check. Nothing here uses it.
- D401's finite-point test reuses BLIND-RWALL's engine, and so does mine. That agreement tests the repair, not the engine. Its collar matrix comes from a separate exact Clifford calculation, which is a real cross-check.
- D401 stops at the collar and one bulk point. Section 2 adds the whole bulk, every vertical segment and the κ¹ exchange. So it is complete for this disc, but not the first: BLIND-THETA's disc already used closed vertices, in six dilaton arrangements that needed no vertical segment. This one adds arrangements that do.

**Do the two complete ledgers agree in the physical chart?** Yes, with conditions: c/2 + S/π = 16 for both.
The dilatino enters only the θ rows and c, and those are now computed with closed vertices. The other rows contain no dilatino, so this correction cannot move them.
What is not shown is that every row belongs to one SFT chart. D401 asks for that too, and the π identity cannot supply it: an error common to both ledgers would pass.
