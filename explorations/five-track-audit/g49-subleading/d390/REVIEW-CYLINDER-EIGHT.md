# D390: hostile review of CYLINDER-EIGHT, section A

1 January 2027. Claude Opus 5.6, task "refcyl8". No specialist has checked this. Script: `review_check_cylinder_eight.py` (50 s).
Read in full: [CYLINDER-EIGHT](CYLINDER-EIGHT.md) and its scripts, [CYLINDER](CYLINDER.md), `cyl_engine.py`, [LOCAL-IDENTITY](LOCAL-IDENTITY.md), [its review](REVIEW-LOCAL-IDENTITY.md), [FULL-NECK](FULL-NECK.md), d403 SOURCE-POLE. In part: d405 MIXED, D396 OPEN-GROUND. I reanalysed the author's saved seeds.

> **Correction, 2 January 2027.** The 0.2% and 13% here are relative to one fixed λ order, which isn't the physical density, and they come from X≤3.4, where almost none of the physical strip lies. They test identities. They don't bound ΔS₁. See [REVIEW-LIGHT-SIDE](REVIEW-LIGHT-SIDE.md).

**How independent.** The tests are mine, but the correlators come from the author's engine. An engine error would pass here.

## Verdict

- **ΔS₁=0 survives for the whole X integral at fixed h>0.** A test with no tail and no continuation in h now supports it with eight λ: NUMERICAL, to 0.2% of the terms that cancel, X≤3.4, one S, one λ order.
- **Most serious problem: it's true only of the whole integral.** Cut the strip at X=3.4 and the part below differs by +13% at h=0, with slope −0.47 in h. That end term is not matched to light fields.
- **CONDITIONAL is the right label**, for a different main reason. The small-h gap mostly closes. Two table entries marked PROVED are too strong.

This isn't c_half=0. It meets no breakthrough bar.

## Criteria

Saved before the numbers they judge, except growth: I wrote that one after the first channel bounds.

- **Growth:** the 2.2 stands if a channel can grow that fast, and fails if the largest exponent over channels is smaller.
- **Convergent placement:** accepted only if no channel grows, walls included, *and* it agrees with the old one after integration.
- **Tail-free test (§1):** HOLDS if the sum is within 3 standard errors of zero at every X≤3.4, with error below 0.02 of the bottom density for X≤3. FAILS if it's above 5 at two X.
- **Finite cut:** different above 5 standard errors.

## Step by step

| Step | Mark | Why |
|---|---|---|
| Average fixed by the D(−1) state | HOLDS | The full broken charges anticommute on that state |
| θ crossing λ never needed | HOLDS | §2 |
| Spurious poles | HOLDS, any number of lines | The sum is ±½ times gaps between lines, so it can't reach a pole |
| Flips are −dL | HOLDS | Only the two end placements need to be off the poles |
| Permutation walls | HOLDS | Changers stay on their lines |
| θ on the bottom photon; five or more θ on one top | **GAP**, repaired in §3 | "PROVED there" doesn't cover it |
| X→0 | HOLDS for S>0 | The reason given is wrong, §4 |
| Photon collision | HOLDS by continuation in S | Standard. Same on both sides |
| X→∞, h above the growth rate | HOLDS | The rate is at most 1, not 2.2 |
| X→∞, small h | **GAP**, mostly closed | §1 |
| Long strip cut at finite X | **GAP** | §5 |

## 1. Small h

**The 2.2 is not an exponential.** I replaced every theta function by its exponent at long strip, and searched over channels and line times (NUMERICAL).

| Row | Largest growth rate, e^(−hX) removed |
|---|---|
| Bottom photons, up to eight λ | 0 |
| Two photons, one θ on the edge, eight λ (one nesting) | 0 |
| One photon, four θ, with 2 / 4 / 6 λ | 1/3, 1/2, about 3/4 |
| Two photons, four θ, eight λ | 1 |

- **The state.** The worst case has all bare lines meeting at one time and all raised lines half a strip away. With eight lines the two halves sit at pictures −2 and 0, and with twelve at −5/2 and +½. A charge e^(qφ) lowers the weight by (q+1)²/2, less 1/8 in Ramond. That gives h−½ and h−1, matching the table (ARGUED). These states are unphysical.
- **The fitted 2.2** is probably a power of X over a short range (ARGUED).

**Equality doesn't need small h.** At fixed X, e^(hX)(top/R−bottom) is a polynomial D₀+hD₁+h²D₂. Integrate by parts. If the integral vanishes for all large h, Laplace uniqueness gives at **every** X

    D₂ + ∫₀D₁ + ∫₀∫₀D₀ = 0.

So h drops out, and this can be tested at small X, where noise is low. Values over the bottom density, S=3, two seeds:

| X | Four θ: the sum | against D₂ | Two tops: D₁+∫D₀ | against D₁ |
|---|---|---|---|---|
| 1.9 | 0.000000(1) | 0.0074 | 0.00000(3) | 0.061 |
| 2.5 | 0.00001(2) | 0.0223 | −0.00002(24) | 0.106 |
| 3.1 | 0.00008(15) | 0.0527 | not run | |
| 3.4 | 0.00015(32) | 0.0763 | not run | |

This replaces section B's "UNDECIDED" for these two rows, subject to the shared engine.

**What's left.** For h below 1 the end term must vanish at infinity for the physical amplitude.

- **A placement that should converge for every h>0:** let pictures alternate in *time* order, averaged over the two alternations. When two lines swap, add a wall term ξ(u_i)−ξ(u_j), and add corner terms where walls meet.
- No channel grows, in the bulk (two photons, eight λ) or at single walls (two photons too). I sampled orders, and haven't proved it.
- **I haven't integrated it,** so it isn't accepted under my criterion. That it exists with all corners is ARGUED.

## 2. θ and λ

- θθ and λλ commutators are ∝χX. The θλ one is ∝ the total photon momentum, so it isn't zero line by line.
- The state average puts equal and opposite contacts on the two sides. One photon, four θ, four λ, added in three different orders: single nestings spread over 5 units, and the average of 128 is zero to 1e-11.
- **Correction.** The four-λ "massless excess" in the target is 24π³k·d/dX[X³e^(−hX)]. It comes from using one λ order. With the full average it's absent at fixed X.
- Missing: the other lines must keep their pictures whether θ is leftmost or rightmost. That needs a separate choice in each closed-string sector. By hand, I found one always exists, with the photon cluster at 0, −½ or −1.

## 3. The PROVED entry that isn't

LOCAL-IDENTITY gives zero for one θ on a bottom photon at −½. Here photon 2 is at picture 0, and half the θ are raised, so a raised θ puts it at **+½**. There the identity is FALSE.

- **Counterexample at fixed X=2:** two photons, λ lines (0,+),(1,−). The raised θ round photon 2 gives 31% of what it gives round photon 1. Other λ sets can give zero.
- **You can't avoid it by flipping lines.** With NS at the photons the pair must have total picture 0, and two odd clusters at −½ make −1.
- **Repair (ARGUED):** put a free changer between the photons. Then the bare θ gives exactly zero. Moving the changer costs another −dL, with the same ends.
- The same applies to five or more θ on one top.

§1's test includes these terms, so they integrate away in those rows.

## 4. Short strip

L~X³ is not the reason at S>0. The closed string carries k₁+k₂, so the bottom pair falls as X·e^(−2π²S/X). A fit gives both numbers to 1e-6. So the assumption about zero closed momentum is needed only at S=0.

## 5. The end term at a finite cut

L=e^(−hX)(P₀+hP₁), with P₀=∫D₀ and P₁=−D₂. Four θ on the edge, eight λ:

| Part of the strip kept | (top−bottom)/bottom, same part, h=0 | slope in h |
|---|---|---|
| X<2.5 | 0.095 | −0.25 |
| X<3.4 | 0.13 | −0.47 |

From the author's seeds, L over the *whole* bottom integral is −0.34 at h=5, X=4, and −0.31 at h=7, X=3.4.

- **Top and bottom do get different end terms.** For two tops they depend on the placement.
- The light part must supply exactly −L. That's automatic if the same strip continues with matching changers. It isn't if it comes from separately fixed light vertices.
- As d403 and d405 say, constant-field and unmarked checks don't settle this.

## What went wrong here first

With two λ, four θ and N=2003 I got r=+27% at h=1, and two seeds agreed on the density to 1% at X=6. At N=16001 the ratio is 1 to 1e-5 at X=3. **Seeds can agree on a wrong value** when the integrand is spiky, so section B's error bars at X>5 may be too small.

## What this rules out

- A hidden constant in the eight-λ rows above about 0.2% of the cancelling terms, for X≤3.4.
- Exponential growth at 2.2.

**Strongest objection to this review.** The test uses one engine, one S and one λ order. I didn't match the light part.

**Best next calculation.** Take the time-ordered placement with its walls, one photon, four θ, four λ. Compute its end term at a cut, and compare it with the strip built from D396's light vertices.

## Leaves open

- Do light fields with separately fixed vertices return exactly −L?
- Does the time-ordered placement close at every corner?
- Nothing here can be observed.
