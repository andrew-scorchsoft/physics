# D390: hostile review of LIGHT-SIDE

2 January 2027. Claude Opus 5.6, task "refls". No specialist has checked this.
Script: `review_check_light_side.py` (25 s; options repeat the long runs). The correlator engine is the authors', so its errors would pass.

## Verdict

- **The light side is zero.** SWY's dressed cluster equals the bare photon at fixed λ positions, all levels kept, to 10⁻⁷ or better, from X=3 to 25. NUMERICAL, **HOLDS**.
- **Against the true bare density,** one photon and six λ leave 1 to 3%, ±4%. But I fitted one end-term coefficient, so by my criteria the test is **UNDECIDED**.
- **X≤6 carries almost none of the physical answer.** So the old numerics don't support ΔS₁=0, and a mismatch there shouldn't make a √g_B term either (ARGUED).
- **The real hole is the vertices.** The theorem doesn't cover cells where something enters the cluster, and there the pointwise identity fails at order one.

ΔS₁=0 stays CONDITIONAL. I found no evidence against it. c_half isn't settled.

## Criteria, saved before my numbers

- **Averaging.** HOLDS if my derivation gives the same orders, and averaged six-λ bare equals one constant times D347's density within 1%, at two h and three X. FALSE if over 5% and 5 standard errors out.
- **Decisive test.** r = (D − dO/dX)/(R·B). D is averaged dressed minus R·bare, B the true averaged bare density, O the end term *from the seam, not from D*. EXPLAINED if |r|<0.10 including 2 standard errors, at two h and two X from 3 to 6. NOT EXPLAINED if above 0.10 by 5, repeated with another lattice and layout. Otherwise UNDECIDED.
- **Weight.** Numerics support ΔS₁=0 only if the tested X carry over half the integral.

## 1. The yardstick

- **16 orders: HOLDS. No massless closed level in the average: HOLDS.** Each broken charge on the D(−1) state is half leftmost, half rightmost. That gives 2⁸ orders. The four (A,+) λ anticommute (bracket ∝ε₊₊=0), so 2⁴ remain. With six λ, all 64 match the 4 to 0.2%.
- **Averaged density equal to D347's at each X: FALSE,** but harmless. It differs by 6 to 8% at X=3 to 5, by a derivative (fitted, then right to 10⁻⁴):

      average = D347 − (1/64π²) d/dX[h X⁴ Σ g_N q^N e^(−hX)],   q = e^(−4π²/X).

  D347 fixes the integral, not the density. The page's agreement is for one order.
- **Eight λ:** my values match the page's at X=3.4 and 5.

## 2. The decisive calculation

**Light side.** I fixed the λ positions and integrated only the circles.

| Row | dressed/(R·bare) − 1 |
|---|---|
| One photon, six λ, X=3 (two λ orders) and 6, h=0.3 and 1 | 3·10⁻⁸ or below |
| Same, X=12 and 25, h=0.01 and 0.1 | 10⁻¹⁰ or below |
| Two photons, eight λ, X=3.4 | 7·10⁻⁷ |

At X=3.5 the bare integrand averages at most 800 times its mean, so the error on the true density is under 0.1%. One λ position per row.

**Heavy side.** Ω depends on the λ order. The page's value is for 0…5. The two middle orders give half of it, and the seam routine agrees (0.50, 0.50). So the averaged massless part is ¾ of the page's. Adding the first massive level, with k fitted:

    Ω_av = c h X⁴ e^(−hX) [3/4 + k Σ g_N q^N],   k = 3/8,   c = the page's −2026.1(1+i).

| X | remainder over true bare density, h=0.3 and 1 | order 0…5 alone |
|---|---|---|
| 3.5 | 0.027, 0.024 | −0.002, −0.004 |
| 4 | 0.006, 0.006 | −0.012, −0.012 |

- **Error about ±0.04.** Seeds alone give 0.03. That's too kind: in one order, two layouts differ by 13 to 18% of bare.
- **A check on k.** The h-slope alone gives 0.37 to 0.39, and the h⁰ part then agrees. So this is an X-derivative.
- **Why UNDECIDED.** At X=3.5, 0.027 plus two errors just passes 0.10, even with k fitted. And the seam would be needed to about 0.05% at X=4, and at X=5 it scatters by half its value. Exact circles, level by level, would decide it.

## 3. Physical weight

- ⟨h⟩=0.081√g_B, and W peaks near 39/√g_B. Light strings live at X~1/h, so the X that matter grow as 1/√g_B.
- At large X the averaged bare density (two photons, eight λ) goes as X⁷e^(−hX).

| g_B | share with X<3.4 | X<6 |
|---|---|---|
| 1 | 6·10⁻¹⁰ | 5·10⁻⁸ |
| 0.01 | 8·10⁻¹⁸ | 7·10⁻¹⁶ |

- **Consequence (ARGUED).** At a fixed cut, Ω(X_*) is regular in h, while the full strip grows as h⁻⁸. So the leftover is relative order h⁸, not h. D395's power count agrees. Only one photon with no λ could reach order h; D395 excludes it by spin.
- So the edge test's "√g_B coefficients", which it already calls unphysical, aren't √g_B terms at a fixed cut.
- **Plainly:** tests at X≤6 don't support ΔS₁=0; only the written argument did. X=12 and 25 now back it.
- An order-h effect must come from the light vertices.

## 4. The theorem's reach

| Case | Mark | Why |
|---|---|---|
| Off-shell w, μ or D field *outside* the circles | **HOLDS** (PROVED, given good picture) | Operator statement |
| SWY (3.8) as the off-shell dressing | **GAP** | Below (2.12), SWY restrict the θ prescription to on-shell insertions. At h>0 it's a choice of vertex |
| A stub, vertex or photon 2 *inside* | **GAP** | Outside the hypotheses |
| D414's i/4 contact is common to both | **CONDITIONAL** | See below |

- **Photon 2 inside some circles** (X=3.4, |y|=0.011): dressed/bare is −0.02+0.12i at h=0.2 and −0.32−0.56i at h=1, stable under refinement. It may be a derivative in y; I didn't check. Smaller circles avoid it on a plain strip. String vertices with fixed maps may not.
- **The i/4 contact.** Dressed has exactly two more changers than bare. If both stay on the photon, the μ legs match and the contact cancels. If either moves to a μ leg, **it can appear in dressed alone**, and its vertical segment must be added. D414 leaves the sign open.

## 5. Errors in the page

- **"θ never turns a light string into a light string (PROVED by symmetry)" is FALSE.** One θ can't. But χ_AC χ_BD θ^A·θ^B μ̄^Cμ^D is allowed by every symmetry quoted, and isn't zero. The right reason is the supersymmetry the D3 preserves. Off shell, that leaves contacts open.
- **Ω_av's powers of X come from X=2 alone.** One X can't fix them, so "0.37 XH at X=3.4" is extrapolated.
- The six-λ table doesn't say it's for one λ order.

## What this rules out

- A light-side mismatch above 10⁻⁶ of the integrand, in the rows tested.
- A √g_B term from a fixed cut (ARGUED).

**Strongest objection to this review:** a fitted k, and one engine.

**Smallest thing missing for ΔS₁.** One off-shell vertex {θ, photon, w or μ} with its stub, for top and bottom photons: does the cluster stay whole, or do the cell walls leave a term of relative order h?

## Leaves open

- Does D414's contact survive when the two extra changers must leave the photon?

Nothing here is observable.
