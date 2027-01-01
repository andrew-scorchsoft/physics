# D390: the full eight-theta neck, with ghosts

> **Correction, 1 January 2027.** §4 says an odd θ split gives zero "whatever χ or the far surface is". [LOCAL-IDENTITY](LOCAL-IDENTITY.md) finds that is FALSE without a picture condition: at pictures −3/2 and +½ an exact term survives, and it is what makes the walls. At −1, −½ and 0 it gives a written proof, not yet refereed.

1 January 2027. Claude Opus 5.6, task "neck". No specialist and no second agent has checked this.
Scripts: `check_full_neck.py` (41 s), `long_full_neck.py` (eight explicit θ, 2 to 4 minutes, two processes).
Opened: [THETA-DRESS](THETA-DRESS.md), D397 TOP-DISK, TOP-REVIEW, BOTTOM-PAIR, BOTTOM-REVIEW, D396 OPEN-GROUND, ODD-TRANSPORT, ODD-REVIEW, D394 PROMOTION, SWY 2602.21281v1 (A.22–29). [REVIEW-THETA-DRESS](REVIEW-THETA-DRESS.md) came after the neck and face numbers, and [BIASED-SCHUR](BIASED-SCHUR.md) before the μ numbers.

## Verdict: removable wall, nothing left at the target degree (NUMERICAL, disc only)

- The remainder is −4/(2s) in the measure dz/z. It is the value of a ghost primitive at the two w necks, where an odd number of θ sits beside a photon.
- With each photon's changers beside it, top–top is a constant times bottom–bottom at every position. So c_tt−c_bb=0.
- The μ segment supplies exactly the missing **+2/p and +2**.
- The photon-collision face leaves nothing for the bottom pair and for four θ. I did **not** run it with eight.

This is not c_half=0.

## Criteria, saved before any number with ghosts

Δ(s)=∫dz/z (dressed/R−bare), in units of the bare w-exchange residue, in ONE section with the right changer number on each side of both necks. s=α′k₁·k₂.

- REMOVABLE: Δ=0 there, and the difference from the D390 placement is explicit primitives giving −4/(2s) to 1e-3, at three s.
- NON-ZERO: an s-independent piece above 1e-3, stable under quadrature and under moving the changers.
- UNDECIDED: anything else, including a segment or corner I can't compute.

**Where I fell short of them.** With eight θ I reach N=−3.993 at changer distance 0.025. The −1 terms halve their error with distance, and N extrapolates to −4.00 within about 3e-3, not 1e-3. Four θ meet 1e-3.

## 1. Operators

- c sits on w (0), w̄ (∞) and photon 2. Photon 1 and all θ are integrated. Ends are c e^(−φ)V.
- X = c∂ξ − ½e^φG − ¼∂η e^(2φ)b − ¼∂(η e^(2φ)b), SWY (A.28). Large Hilbert space, ξ(y) on the left.
- Fixed picture-0 photon: cV₀−¼ηe^φV₋₁. Raised θ: matter −¼ηb e^(3φ/2)S.
- A changer moving with photon 1 at p(v) adds −p′∂ξ·cV₁. The chain is Ω_A−Ω_B=−dL/dz, with L having X(p)−X(q) replaced by ξ(p)−ξ(q).

| Validation | With ghosts | Matter only |
|---|---|---|
| X(p)−X(q)=d/dv, two free changers | 1e-13 | fails, order 1 |
| Photon e→k is a total derivative | 2e-11 | fails, order 1 |
| One photon, four θ, three free changers | κ²/16 (SWY), position-independent | – |

## 2. Is there a ghost part in the (4,4) placement?

| | Matter | Ghost | Total |
|---|---|---|---|
| Density, attached changers | all of it | 0 | as in THETA-DRESS |
| Vertical segments | – | the ξ–η pairing | all of N |

D397 is right that a raised w or θ has a ghost competitor. Here it drops out: c·c∂ξ=0 at a fixed end, and for an integrated θ the c∂ξ term cancels against −∂ξ·cθ. Only η is left, with no ξ to pair it. ARGUED, and full=matter to 1e-9. It would fail without those descent terms.

## 3. The segments at both necks

L×2s in units of R×residue; N=L(0)−L(∞).

| θ split, changers on | L(0) | L(∞) | N |
|---|---|---|---|
| (4,0), two θ | −2 | 0 | −2 |
| (4,0), one θ and w | −1 | −1 | 0 |
| (2,2), w and w̄ | −2 | 0 | −2 |
| (4,4), w, w̄, θ₀, θ₄ | −1−1−1 | +1 | **−4** |
| Bottom pair, w and w̄ | | | 0 |

- The first three rows also come from direct integration, to 4e-4 or better.
- Each ±1 is an odd split, so a Ramond (μ) state runs in the neck. The size doesn't depend on s, so N/(2s) sits two momentum powers below target with no constant beside it.
- **The factor of two.** The review says N is −2, because `w=w/u` lacks a ½. I disagree. The engine's variable is ζ=√z, and dz/z=2dζ/ζ supplies the 2. The review's −2 is the dζ/ζ value. My chain in dz gives −2, −2, −4. BIASED-SCHUR's four-θ shift −2/p with p=2s agrees with N=−2, not −1.

## 4. The common placement

Give each photon as many extra changers as half the θ beside it, separately for each split of the θ.

- **Argument.** That cluster is BRST-closed with weight 0. At ghost number 0 the only weight-0 operator at picture 0 is e^(ikX), and at −½ there is none. So four θ give a number times the bottom vertex, and an odd split gives zero, whatever χ or the far surface is. ARGUED, not refereed.
- **Four θ.** Equal to 1e-6 at s from 0.3 to 2.34, χ=0 or not, with W or μ outside.
- **Eight explicit θ.** The ratio minus one falls linearly with changer distance. Fitted to zero distance, it is below 2e-7 at s=0.3, 1.7 and 3.3.

## 5. The photon-collision face

Near the collision I use one changer inside {γ₁,γ₂,γ*} and the rest outside. With t=(1−ζ)/(1+ζ), the segment is L=(R/2s)|t|^(2s) l(t), and l is the same analytic function in both orderings.

- Bottom: l=−0.25/t−0.556−0.279i+… Top, four θ: l=−0.249/t−0.998+…
- The constant cancels between orderings. Other powers vanish at t→0 by continuation in s.
- A section that is local at the necks and {γ₁γ₂γ*} for |t|<0.15: interior −4.467e-4 (bottom) and −5.354e-4 (top). Two segments cancel each to 4e-11.

So one section can do both jobs, for bottom and for four θ. At χ≠0 the top leaves −0.9e-7 (h=0.1) and −1.8e-7 (h=0.2). That is linear in h, the order of W²χ²F², and not a 1/h effect.

## 6. The μ necks

Two raised θ on photon 1, μ outside, all ghosts, p=2s.

| Outside | Shift with changers left on θ | Segment supplies | Left over |
|---|---|---|---|
| μ₀, μ₁ | −2/p | +2/p | 0 |
| μ₂, μ₃ | −2/p−2 | **+2/p+2** | 0 |

- **Yes, it supplies exactly +2.** To 2e-3 from the primitive at p=2 and 3, and to 1e-5 by direct integration at p=3.
- The −2 comes from both changers ending up beside the wrong photon. L also has a pure 1/ζ piece there, which the segment removes at any cutoff.
- **Massive μ.** The pointwise identity holds to 1e-7 at h=0.1 and 0.3 with no extra term. At h=0.01, p=3 I get −0.635 and −2.583; BIASED-SCHUR has −0.633 and −2.584. I have not traced the 0.3% gap in the first.
- So h·ΔC=+2 comes from using that placement inside the loop. In the local one each integrand is equal, and the contribution is 0.
- Four θ were explicit. The other four were pulled exactly at photon 2, as in BIASED-SCHUR.

## 7. In D396's variables

Top and bottom differ by a number that doesn't depend on position, so the whole residue and the cutoff move together. D397's −log 2−½ is the same in both and drops out. In the frame with b_t=b_b:

    c_tt − c_bb = 0,   a_H + ε₂ = 0,   I = 4(a_H+ε₂) − 7ΔS₁/2 = −7ΔS₁/2.

I=0 is CONDITIONAL on ΔS₁=0. The review argues that from the same local statement, but nobody has computed a cylinder.

## What failed, and what this rules out

- **Discarded (4,4) rows.** At ζ=1000 the primitive came out as −61 and −141 where +1 was expected. Shifting ζ by 1e-9 moved it by 47, so it is roundoff. At ζ=100 the same shift gives 4e-6. The +1 rests on ζ up to 100.
- **A wrong table.** My first list of weight-0 operators missed one at picture −3/2. The script caught it. The argument in §4 doesn't use that picture.
- **Off-shell w ends.** With changers on w and w̄ and χ≠0, the (2,2) wall moves from −2 by an amount that grows with h and depends on s. The local placement has no such term.
- Ruled out: an omitted ghost term, the μ necks, or the four-θ collision face as a source of ε₂.

**Strongest objection.** I chose the local placement because its counts are right, and showed the D390 one reaches it. I have not built string field theory cells with plumbing regions. The corner where a neck and the collision face meet with eight θ is only argued, from the local statement.

**Best next calculation.** ΔS₁ on the cylinder: one top photon with its θ and changers beside it, all ghosts, including a μ running round the loop.

## Leaves open

- Does the cylinder keep changers and contours local around the whole loop, with the spin-structure sum?
- Can the cluster argument of §4 be turned into a refereed proof? It would replace most of the numerics here.
- Nothing here can be observed.
