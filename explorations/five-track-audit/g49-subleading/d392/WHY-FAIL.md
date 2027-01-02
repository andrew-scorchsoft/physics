# Why the second-vertex prediction failed

> **Correction, 1 January 2027.** The next notes count [BLIND-RWALL](BLIND-RWALL.md) as a second blind match for the theta entries. It is not: it used a dilatino that is not BRST closed. Those entries have one blind match, [BLIND-THETA](BLIND-THETA.md), and a later one that wasn't blind, [PHYSICAL-DISC](PHYSICAL-DISC.md), which used closed vertices throughout and also derives S₀−S_l=π. Its Ramond wall is not affected.

> **Attacked, 1 January 2027: SURVIVES GIVEN.** [REVIEW-BOTH-VERTICES.md](REVIEW-BOTH-VERTICES.md) redid every entry for both vertices under other picture choices. The sum does not move, and without the Ramond wall it would. So the open point about one picture choice, in the next note, is closed. It keeps 12π for the l vertex by a stated rule. Untested: the axion's 8π, which shifts both vertices alike.

> **Third blind repeat, 1 January 2027: the disputed entry agrees with this page.** [BLIND-RWALL](BLIND-RWALL.md) computed the Ramond wall directly as a correlator and gets 16L−8π (l vertex) and **24L−8π** (A.27), not 24L−12π. Its theta entries are 12π, 8π and 8π, as below. So every entry here now has a blind match, for both vertices. Two things stay open. The entries must all use one picture choice, which nobody has checked across the whole sum. And 12π could be read as 16π if one pole term belongs to the closed dilatino instead.

> **Second blind repeat, 1 January 2027: agrees except for one entry.** [BLIND-XMAP](BLIND-XMAP.md) recomputed the other entries for both vertices. All four match for the l vertex (−5π in total). For (A.27) three of four match, but its **Ramond wall is 24L−12π against 24L−8π below**. With BLIND-THETA's 16π that would give 12π, not the 16π needed. The blind wall was argued (Jacobi plus Stokes), not computed as a correlator, and its author says a constant could be missed there. The mismatch is **unresolved**, so "both vertices agree" is open for (A.27) until the wall is computed directly.

> **Blind repeat, 1 January 2027: agrees.** [BLIND-THETA](BLIND-THETA.md) computed the theta map and the two-point function without seeing this page or the needed total. Its dtau entries are 20π (l vertex) and 16π (A.27), which equal 12π+8π and 8π+8π below. Its two-point data are 8 and 2, and 8 and 0, as here. The other entries for (A.27) have not been repeated blind.

Task `whyfail`, 1 January 2027. Claude (Opus 5.6). Check: `check_why_fail.py` (about a minute, all asserts pass; coarser grids than the best runs quoted here).
Equation numbers are those of Agmon's thesis. `L` is its lambda-tilde. No specialist has checked this.

## Verdict

**The prediction was wrong, and the two vertices agree.** Both give a_1 = 1/8. Label: NUMERICAL entries, CONDITIONAL on the thesis's vertices, regions and first-order map rule.

| | S (the ledger sum) | l_i·p_j part of the disc two-point function | 128 a_1 |
|---|---|---|---|
| l vertex | 15π | +1, from (2.39) | 16 |
| l-free vertex (A.27) | **16π** | **0** | 16 |

- **S alone is not physical.** The requirement "S = 15π" holds only for the l vertex. VERTEX-2 and PREREG compared S with S, which is not the right test.
- **The l-vertex ledger is complete.** The l_i·k_j terms VERTEX-2 thought were missing are in (2.39), as the 1/128 that takes 16/128 to 17/128 in (2.68).
- **−4π was wrong as a prediction for the entries without theta.** It is the right total combined with an unproved split.

The pre-registered test still failed. The list it tested, everything except theta, is not invariant under a change of vertex.

## Seen before computing

I had read all of d391/d392 on this question, so I knew 15π, 12π + 8π, −5π, 0, −4π and the guesses 7π and 8π for the missing entry. I noticed the (2.39) point before computing, so
**I knew that 8π was the theta value that would close the sum.** For the phi map, Y, the loops and the 4π term I knew VERTEX-2's values. None of these is blind.

## Criteria (fixed before the numbers; the draft file held them)

Write the dilaton-type two-point amplitude as C + c(l_p·k + l_k·p) + f(p·k). If C = 8, a_1 = 1/8 needs S_req = (16 − c/2)π. T is the dilaton part of the theta entry with (A.27).

1. C ≠ 8 with (A.27): unresolved.
2. |S − S_req| < 0.1π: both vertices agree and the −4π prediction was wrong.
3. S misses S_req: state the gap. If an entry fails its recheck, use the corrected one, whatever it does to the sum.
4. T not a constant times 1, or dependent on sides or momenta: unresolved.

Accuracy wanted: 0.05π per map entry, with the l-vertex result reproduced first by the same code. Outcome: case 2.

## 1. The theta map with (A.27)

New correlator engine: every field is an exponential on one lattice, with a single cocycle for all signs. Picture changers are kept explicit and averaged on circles.
Coefficients and signs are fixed by closure and by bulk-against-wall checks. The dilatino is u_μ = γ_μλ − k_μ l_k-slash λ.
Averaging over the dilaton's picture-changer side cancels the κ¹ exchange, which is odd in that side.

With h defined by A_3 = N_θ(A_2 − A_dtau h), in units of π/2:

| | 1 | l_p-slash p-slash | l_k-slash p-slash |
|---|---|---|---|
| dilaton, l vertex | 1.00 | 0.50 | 0.50 |
| dilaton, (A.27) | **1.00** | **0.00** | 0.50 |
| axion | 1.00 | 0.00 | 0.50 |

Two kinematic points, errors 0.6% or less on a coarse x grid. With a wider grid the (A.27) entry is 1.000 to 4e-4 (one point). The remaining walls vanish as L grows. The NSR and RNS halves agree.
The l_k term is a shift of phi, the same in all three rows, so it drops out as before.
Hence **T = 8π** (12π for the l vertex) and the axion entry is 8π.

**Two-point function.** Dilaton-dilaton and dilaton-axion, with each vertex: C = 8 always. Each (A.27) dilaton removes its own l term completely. So c = 2 for the l vertex and 0 for (A.27).

## 2. Entry by entry

"Known" means I knew the value needed.

| entry | l vertex | (A.27) | rechecked here for (A.27)? |
|---|---|---|---|
| Ramond wall | 16L − 8π | 24L − 8π | yes, slope and the 4π term; known |
| κ¹ loop | 2L − π | 3L − π | yes, integrand; known |
| Y | 2L | 3L − π | yes; known |
| phi map | 4π − 20L | 10π − 30L | yes, different amplitude; known |
| theta, dilaton | 12π | **8π** | new; known |
| theta, axion | 8π | 8π | yes; known |
| **S** | **15π** | **16π** | |

**Why the vertices must agree** (argument, CONDITIONAL on the string field theory identity for BRST-exact insertions). V(A.27) − V(l) = QΛ.
Adding QΛ acts on the open fields as a linear redefinition. Its effect on the integrand is a total derivative in the collective coordinates. In S units it has two visible parts.

- **A translation, δφ^μ proportional to l^μ e^{ip·φ}.** Its divergence is l·p = 1. Its action on the other plane waves is the sum over j ≠ i of l_i·k_j = −1.
  The first is the **+π** in S_(A.27) − S_l. The second is the **−π** that leaves (2.39). They cancel, as integration by parts over φ, or the momentum delta function, requires.
  The thesis counts both for the l vertex: the divergence in the trace of e_μν (8 instead of 10), the shifts in (2.39).
- **A rescaling of the open modes.** With D = L − π/2, the remaining changes are

  | ten phi | κ¹ + Y | Ramond wall + theta |
  |---|---|---|
  | −10D | +2D | +8D |

  The sum is zero. It is the massless count −10 + 2 + 8 that also makes the annulus interior vanish. The pattern is read off from the numbers; I did not derive D itself.

Only these group totals have a meaning. The theta map loses 4π and the Ramond wall gains the same 4π.

**Anything else of this kind?** The term with l_k (the dilatino's vector) is the same for both vertices and is off-diagonal. Delta functions add nothing beyond the shifts above. I found no missing term.

## 3. What was wrong with −4π

REVIEW-CLOSURE's scaling sum for the dilaton half with (A.27) is 2π(8 − 2 − 5 + 5/2 + 1/2) = 8π. We find 0 + 8π = 8π, so **the total was right**.
It then assigned 12π to theta and −4π to the rest, taking the canonical scaling of θ and φ to fix each row. That is not so: a rescaling of the Ramond modes moves a constant between
the theta map and the Ramond wall. The actual split is 8π and 0.

That also weakens an earlier claim. For the l vertex the same split matched row by row (12π and −5π). The match cannot count as a test of the rows, only of their sum.

## 4. Independent rechecks

- **phi map.** VERTEX-2 used two l-free dilatons. I used one l-free dilaton and an axion, which involves spin fields. Result: −3L + 0.998π per phi (L up to 256), so 10π − 30L.
  The same code gives −2L + π/2 for the l vertex, and no map along the axion's own momentum.
- **Y.** 6csc²u − 4 against 4csc²u, at three values of β. I reused the thesis's kinematic map as coded in VERTEX-2, with new correlators. So 3L − π. Its overall orientation is still taken from the l vertex.
- **The extra 4π.** In the long strip the wall form is 6cot u dL + 4du for (A.27) and 4cot u dL for the l vertex, here with L = 2π × strip length. The relative sign comes out directly. It does not change
  when the local coordinate's scale is made to depend on u. New code, but the same ghost correlator formula as VERTEX-2.
- **Loops.** phi-phi 2csc² → 3csc²; κκ 8cot² → 8cot² + 4csc².

## What this does for the l-vertex total

It gives support that does not use S-duality: gauge independence predicts S_(A.27) − S_l = +π with no L, and the entries give that.
The thesis's own list, without the Ramond wall, would fail this test: with the same map and Y changes its S would shift by −8L + π, so the L part needs the wall.

**What it cannot see.** An error common to both vertices cancels in the difference: for example a wrong constant in the axion entry, or a term independent of the vertex.
So 15π keeps its CONDITIONAL label, but this failure is no longer a reason to doubt it.

## Strongest objection

I knew every value needed. The best protection is that the code reproduced the l-vertex map first, the criteria were written first, and nothing was adjusted after the theta number.
I did not recompute the annulus interior, the left wall or the wall height with (A.27), and the D pattern is observed, not derived.

## What failed on the way

- Moving a picture-raised vertex with a b contour that missed the ghosts inside the picture changer gave a wrong logarithm in the two-point function. The contour must enclose the whole cluster.
- I first had the wrong sign for the outer wall in the phi map. The l-vertex calibration exposed it: the term in e(p)k came out with the wrong sign relative to L.

## Leaves open

Can D = L − π/2 be derived from the disc amplitude of Λ with two open strings? That would turn the observed cancellation into a proof for any l-type choice.
