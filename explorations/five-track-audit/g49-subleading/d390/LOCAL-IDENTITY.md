# D390: a top photon with four θ is a bottom photon, as an operator

> **Refereed, 1 January 2027.** [REVIEW-LOCAL-IDENTITY](REVIEW-LOCAL-IDENTITY.md) finds the local identity in §1 SOUND, and corrects four points:
> - **§2 step 1, wrong but repairable.** Two *raised* currents have a z⁻² pole, so "regular OPE with itself" is FALSE for them. Its 1/z partner is half a derivative, so the charges still commute.
> - **§4 fifth row, now computed, and not zero.** One θ crossing the neck gives a multiple of μ, δμ̄∝θa̸w̄, in the top pair only. It depends on gauge and section. It leaves nothing at the target degree (PROVED by counting, for necks at pictures −3/2, −1 and −½). The list "δμ∝(gaugino)·w" above misses this term.
> - **§4 short strip.** "e^(−const·h/T)→0" is FALSE. A power T³ does the work, and that is CONDITIONAL.
> - **§4 H1 fails as worded at the short end.** With two λ and four θ, the D(−1) end needs changers of its own. So S_n*(h)=S_n(h) on the cylinder has a **gap**, and I=0 by this route is not established.

1 January 2027. Claude Opus 5.6, task "localproof". No specialist and no fresh agent has checked this.
Script: `check_local_identity.py` (12 s). Parts A to C use a new engine that acts on states, so no surface or correlator enters. Part D uses the FULL-NECK engine.
Opened: [THETA-DRESS](THETA-DRESS.md), [REVIEW-THETA-DRESS](REVIEW-THETA-DRESS.md), [FULL-NECK](FULL-NECK.md), [BIASED-SCHUR](BIASED-SCHUR.md), D396 OPEN-GROUND; in part D392 BLIND-SLOPES, D394 PROMOTION, D395 MOMENT-DIAGNOSTIC and SUPER-VERTEX; and the cited sections of the papers in §6.

## Verdict

- **The local identity is PROVED**, with one qualification: each photon's cluster must have total picture −1, −½ or 0.
- At −3/2 and +½ it is FALSE. An exact term survives there, and it makes the walls that D390 found.
- **From θ on the D(−1) edge to θ round a photon:** CONDITIONAL on the cylinder, and one step is unproven on the disc.
- I=0 follows under the conditions in §5. This is not c_half=0.

## 1. Statement

Q_A^α=∮dz/2πi e^(−φ/2)S^αΘ_A is an undotted charge, which the D3 preserves. X is the full picture changer, SWY (A.28). Write k=λλ̃, top e=λχ̃, bottom e=χλ̃.

A *cluster* is V(e) at picture −1, n charges on circles round it, and m changers. The changers ride on the charges, or sit in X₀=∮dz/(2πi z)X. Its picture is p=−1−n/2+m. Nothing else lies inside the circles.

**Theorem.** For p∈{−1,0}, k≠0, k²=0, and the antisymmetrised cluster (θQ)⁴/4!,

    C₄[V(e)] = V(e′) exactly,   e′ = K χ′λ̃,   χ′·ζ ∝ [λ̃χ̃] ¼Σ_A (θ^A ζ) ∏_(B≠A) (θ^B λ).

- **Constant.** With closed circles, |e′|=κ²|e| in the D390 fixture (α′=2). Half a circle per θ, as in SWY (3.6), gives κ²/16, the SWY (3.8)/(3.7) ratio.
- **Exact terms.** There are none for the antisymmetrised cluster. If you fix which charges carry changers and use one order, you can get an extra a·k in e′, with a just a number. That is the photon's gauge term, a·∂(e^(ikX)) when integrated.
- **Integrated photon.** Apply b₋₁ to both sides. Changers must move with the photon, with their −∂ξ terms.
- **Changers at finite distance ε.** Equality holds up to O(ε), as FULL-NECK saw.
- **Zero, exactly, at p=−1, −½, 0:** a top with n≥5 and a bottom with n≥1. A top with n=1, 2, 3 gives a gaugino, scalar or gaugino.

## 2. Proof

1. **The pieces are closed.** X has no singular OPE with the current, so charges commute with X. A charge with a riding changer is closed once ∂ξ·c·j is kept. With one common θ the current has a regular OPE with itself: the 1/z term is ε_αβΣ^a_AB θ^A_αθ^B_β=0. For separate components it is ∮e^(−φ)ψ^a, whose picture-0 form is ∮∂X^a, zero on D3 states.
2. **The cluster has weight 0 and ghost number 1.** Two arrangements differ by QΛ. Λ is in the small Hilbert space, because only ξ(x)−ξ(x′) occurs, and has weight 0 and ghost number 0.
3. **Every possible Λ** (ghost number 0, weight 0, k²=0), by complete count:

   | picture | −3/2 | −1 | −½ | 0 | +½ |
   |---|---|---|---|---|---|
   | D3–D3 | 32: c∂ξe^(−5φ/2)S and c∂c∂ξ∂²ξe^(−7φ/2)S | 1: c∂ξe^(−2φ) | none | 1: unity | 16: e^(φ/2)S |
   | D(−1)–D3 | 8 | none | none | none | 4 |

   Weights below 0 don't occur here. At −2 they go down to −2. At ghost number −1 the three middle pictures are empty, so multi-parameter families add nothing.
4. **So Λ is a number times the photon gauge parameter.** That number is linear in e and built from θ⁴ and powers of k. The SU(4) singlet in θ⁴ has left spin 2. Left spin needs three k; right spin needs one. So it vanishes. Separate components allow other tensors, hence a·k.
5. **The vector is unique.** The same count allows one e′, with two powers of k. So one arrangement fixes K.
6. **Other n.** At −½ no Λ exists, so one arrangement is enough. Q₊½V(χλ̃)=0, because a bottom photon has no undotted field strength. For n≥6, step 4 finds no Λ either.

Step 5 and the zeros in step 6 are also checked directly, at generic complex k. 147 arrangements agree to 1e-15, including X₀² on the whole cluster. Mixed spin components and picture 0 pass too.

No cohomology theorem is used. Nothing here refers to χ, h, W, μ or the surface, so the identity holds beside any of them, on or off shell. On a cylinder the circle must be smaller than the distance to the nearest spurious pole.

**Two photons.** With eight θ on two tops, only the (4,4) split survives, *if* the cluster that should vanish sits at −½. FULL-NECK's "an odd split gives zero, whatever χ or the far surface is" needs that clause.

## 3. Counterexample: where the exact term does contribute

- A bottom photon with one bare θ, picture −3/2, is c e^(−3φ/2)(θχ)λ̃S. This isn't zero. X₀ kills it. It changes under χ→χ+cλ, so it depends on the photon's gauge.
- The same happens at +½, and for a top with five θ at −3/2.

D390's row (4,0), two changers on θ, has such a cluster when a raised θ goes round photon 2. I wrote this formula into the test before running it:

    N = −2 (ηχ₂)⟨λ₁λ₂⟩ / ((ηλ₁)⟨λ₂χ₂⟩),   η = the θ polarisation, χ₂ = photon 2's gauge spinor.

| Gauge of photon 2 | N predicted | by integration | from the ghost segment |
|---|---|---|---|
| (½,−1) | −1.4815 | −1.4815 | −1.4813 |
| (1,0) | 0 | 0.0000 | 0.0000 |
| (1,0.4) | 2.6667 | 2.6667 | 2.6664 |

The first two rows are the same at s=2.34 and 3.3. The bare pair doesn't move. **So the four-θ wall is a gauge artefact** (NUMERICAL, two methods, formula ARGUED).

**The (4,4) wall does not show this.** Its three −1 terms are exactly the splits that put photon 1 at −3/2, with five θ (one raised). The split with two raised θ there sits at −½ and gives nothing. I checked one term in a scratch run: −0.996, unchanged when either top photon's gauge is shifted. That fits, because the five-θ cluster is built from the field strength. So the picture count explains this wall, but gauge dependence doesn't expose it.

## 4. From the D(−1) edge to circles

**Disc at fixed photon positions.** Put the changers at points that don't depend on the θ positions. Pulling is then exact (PROVED). At w and μ the current goes as half-integer powers of z, so there is no residue. Beside a raised w it can go as z^(−3/2), which leaves a pure power to drop.

Sen's rule [2104.11109, footnote 10] fixes the pictures at a neck: −1 for an even number of fermions, −3/2 for an odd number. In the odd case one X₀ sits in the neck. That makes changers depend on the θ positions. These vertical segments follow:

| Segment | Can contribute | Status |
|---|---|---|
| inside a cluster | photon gauge term only | PROVED |
| θ (and λ) meeting away from everything | nothing: θ^m contains no SO(10) 10 or singlet for 0<m<16, and a 16 only at m=1 | PROVED for good pictures |
| θ alone meeting w or μ, m<8 | nothing | PROVED for good pictures |
| photon and its θ meeting w or μ, picture −1 or −½ | a multiple of w or μ: δw∝F·w, δμ∝(gaugino)·w and its conjugate | PROVED that nothing else has weight 0. Calling it a field redefinition is ARGUED |
| one θ crossing the neck while X₀ changes side | a finite product with a cluster at −3/2 on one side | **NOT PROVED** |
| two photons colliding | \|1−v\|^(2s), no finite part | PROVED by continuation in s |

The fifth row is the gap on the disc. §3 shows that such products need not vanish by themselves.

**Cylinder at fixed h>0.** Write the D(−1) end as the closed-string state exp(θQ)|χ,λ⟩. There is no w end.

- *Pulling.* The bulk contour ends on the D3, where it vanishes except round photons. θ passes λ freely, since their bracket is P_L−P_R=0. The current is single-valued only after the spin-structure sum.
- *Segments.* Carrying changers to the photons, or round a spurious pole, costs only total derivatives in T and photon position.
- *Long strip.* T^n e^(−hT)→0. Every allowed picture has lowest weight h.
- *Short strip.* e^(−const·h/T)→0. ARGUED: I did not count closed-string operators.
- *Photon collisions.* Continuation in s.

| Row | Segments | Result |
|---|---|---|
| S₀ | no photon | nothing added |
| S₁, S₂ | the bare photons' own | common to both sides |
| S₁*, S₂* | the same, plus those above, zero at every end | S_n*(h)=S_n(h) |

So S₁*=S₁ and S₂*=S₂ at **each h>0**, before any small-h expansion. Equality can fail at fixed T, by a T-derivative. CONDITIONAL on:

- H1, a chain with Sen's rule at every cut, built by vertical integration [1504.00609];
- H2, the spin sum before pulling;
- H3, generic s;
- H4, the short-strip end.

## 5. What follows

| Claim | Label |
|---|---|
| a_H=b_odd=ε₁=ε₂=0 with circles and changers kept beside each photon | PROVED from §1. It is an operator statement, so no integral is needed |
| The same with changers elsewhere | They may shift by redefinitions of w and μ. Only combinations such as a_H+ε₂ mean anything (D396). ARGUED |
| a_H+ε₂=0 on the disc with θ defined on the edge | CONDITIONAL on §4's fifth row |
| ΔS₁=ΔS₂=0 | CONDITIONAL on H1–H4 |
| I=9ΔS₂−(21/2)ΔS₁=0 | CONDITIONAL on H1–H4 and D395's list of terms. **This route needs no disc neck** |
| I=4(a_H+ε₂)−(7/2)ΔS₁=0 | needs the disc step as well |
| D394's top–top contact | absent from the local density (PROVED) |

An error common to top and bottom is invisible here. It moves L, not I.

## 6. What was known

- **SWY 2602.21281** (3.6)–(3.8): the one-photon pull with X₀. Text below (2.12): the prescription holds only for on-shell insertions.
- **Billó et al hep-th/0211250** (5.20)–(5.23): the Ward identity trading a D(−1) fermion for a broken charge on a D3 gaugino. They note that the charge commutes with w. All pictures there are −½.
- **Green–Gutperle hep-th/0002011** §7.1: closed-string one-point functions from broken charges.
- **Sen 2104.11109** §6: θ contours may pass each other, by antisymmetry, and the picture rule above.

So the pull is KNOWN. In three web searches and these papers I found no earlier statement of the picture condition, the absence of exact terms, or the gauge-dependent wall. That is a brief search, not a full one.

## 7. What this rules out, and doubts

- FALSE: the identity holds "whatever the picture".
- Ruled out: an omitted ghost term, or an operator-valued exact term, in the local density.

**Strongest objection.** H1 carries the weight. I assume a chain obeying Sen's rule exists with these clusters inside it. I haven't built it, and the θ-crossing row shows where trouble would appear.

**Best next calculation.** One θ on the edge crossing a w neck while X₀ changes side, for one top and one bottom photon with four θ. It is the smallest case with the unproven row. Summed over θ positions, it should match the local value in every gauge of the bottom photon.

## Leaves open

- Does the θ-crossing segment vanish, or is it a redefinition of μ?
- Does one chain with Sen's rule contain these clusters on the cylinder, spin sum included?
- Nothing here can be observed in an experiment.
