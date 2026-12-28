# How loud is the field, and would we hear it?

28 December 2026. Density is 1 unless stated, so lengths are in units of the discreteness length ℓ. T is the size of the region. **Nobody else has checked my proofs, which are in [PROOF.md](PROOF.md), and no specialist has seen any of this.** I haven't searched the literature.

> **Corrections from [a fresh referee](../referee-5/REPORT.md), 28 December 2026.** Every theorem in PROOF.md holds, with some conditions to add.
> - **"Below about 10 micrometres" is an extrapolation, not a result.** The proof keeps the blob a fixed size while the region grows, and stops working for blobs wider than about 10⁻²³ m. Beyond that we're assuming that the noise stays white, as it does in every test, for blobs up to 3 grains wide.
> - **Only the lower number, about 2 × 10⁵⁹, holds for every state.** The upper one limits the quietest state's average.

## Answers

1. **Would low-energy physics notice? In the Sorkin–Johnston (SJ) state, yes.** The noise is white: it reaches smooth averages at full strength, and it grows with the universe. PROVED to grow without limit for links; the size is NUMERICAL.
2. **Must it, in every state? No, not for any fixed list of smooth averages.** Another state can keep those quiet and hide the noise in grainy combinations. PROVED. So this counts against the SJ state for 4D links on a big web, in flat space. It doesn't rule out low-energy physics on webs.
3. **How big is W(x,x) today?** About 2 to 6 × 10⁵⁹ ℓ⁻² in four dimensions, for *any* state, with ℓ the Planck length. This uses flat space, which isn't our universe.
4. **The rate is PROVED:** W(x,x) grows in step with T for links in D = 4. The other agent's proof of this is right.
5. **Could a covariant rule grow only like ln T in D = 4?** Only if its strength never falls as any power of proper time. PROVED. Linear growth is the rule for anything that fades quickly.

**Does it meet the bar?** No. The people who would use it build quantum fields on causal sets: for them, the SJ state with the published 4D link rule has no sensible large-universe limit, even for smooth averages.

## Do smooth averages notice?

Average the field over a Gaussian blob of width σ in time and space. The ordinary vacuum gives a variance of 1/(16π²σ²) for a massless field in D = 4. White noise of strength w adds w/(16π²σ⁴). So noise over vacuum is w/σ².

### D = 4, links, SJ state (NUMERICAL)

"Noise per point" is measured with a blob that wiggles in space but not in time. The ordinary vacuum gives almost nothing there.

| T | W(x,x), middle | Noise per point, σ = 1.5 | Variance ÷ ordinary vacuum, σ = 1 | σ = 1.5 | σ = 2.5 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 13.2 | 0.254 | 0.240 | 0.95 ± 0.04 | 0.77 ± 0.02 | 0.385 ± 0.003 |
| 15.7 | 0.322 | 0.303 | 1.03 ± 0.06 | 0.87 ± 0.01 | 0.544 ± 0.003 |
| 18.7 | 0.396 | 0.392 | 1.26 ± 0.11 | 1.02 ± 0.06 | 0.72 ± 0.02 |
| 22.2 | 0.490 | 0.493 | 1.41 ± 0.13 | 1.13 ± 0.07 | 0.84 ± 0.02 |

- **The noise per point matches W(x,x) to within about 6%, at every size.** Nothing is spared for being smooth.
- **The variance doesn't settle at the ordinary value. It passes it and keeps going.** At small T it starts below, because a small region cuts off long waves. For σ = 2.5 the rise so far is mostly that effect.
- **Growth without limit is PROVED** (Theorem 3), at a rate proportional to T.

### D = 2 (NUMERICAL)

| Rule, SJ state | Rise in W(x,x), per unit of ln N | Noise per point ÷ W(x,x) | Smooth variance |
| --- | --- | --- | --- |
| Links | Grows as √(ln T), PROVED | 0.8 to 1.1 | Grows without limit, PROVED |
| Massless chains (Δ = ±½) | 0.155 (1/2π = 0.159) | 0.8 to 1.1 | Rises, but it would in smooth space too |
| Massive, m = 0.5, average rule | 0.079 (1/4π = 0.080) | 0.9 to 1.1 | 1.0 to 2.4 times the ordinary value. No clean trend |
| Massive, m = 0.5, sum over chains | 0.15, then 0.19, then 0.29 | 0.8 to 1.0 | 1.2 times at T = 45, 1.9 times at T = 126 (σ = 2 and 3) |

- **In 2D the damage is confined to the grain size.** The noise grows only as a logarithm, so even for T = 10⁶¹ it should only matter for blobs of a few ℓ across. This is for the massless rule and the averaged massive one.
- **The massive chain rule is different.** Its response scatters more and more with proper time, so W(x,x) speeds up. That fits the exponential growth proved in [the other blind report](../../points-glow/blind/REPORT.md), result 3. For that rule, 2D low-energy physics isn't safe in a large region.

### Does a cold, smooth detector click?

A detector at rest with energy gap E, Gaussian in time and space. The ordinary vacuum would leave it silent.

| Clicks per point, D = 4 links, σ = 2.5 | E = 1.5 | E = 2 | E = 3 |
| --- | ---: | ---: | ---: |
| T = 13.2: measured | 1.26 | 0.83 | 0.32 |
| T = 13.2: predicted | 1.43 | 0.87 | 0.27 |
| T = 18.7: measured | 1.45 | 0.95 | 0.46 |
| T = 18.7: predicted | 1.58 | 1.01 | 0.41 |
| T = 22.2: measured | 1.52 | 1.02 | 0.54 |
| T = 22.2: predicted | 1.68 | 1.12 | 0.52 |
| Ordinary vacuum | 0.0000003 | 10⁻¹² | 10⁻²⁶ |

"Predicted" is W(x,x), for white noise, plus the wrong-sign part of the averaged link rule. The match is within 20% everywhere, and nothing is fitted. For massless chains in D = 2 (σ = 6), clicks per point are 1.05 to 1.14 at T = 45, where W(x,x) is 1.06. The two sides agree within errors.

**Both of the earlier claims hold for links in D = 4:**

- **Low-energy modes aren't spared.** The white noise grows with T.
- **Some modes have the wrong sign of energy.** They add clicks that don't grow with T. Below E = 1.5 the ordinary light-cone signal leaks in and hides them, for a detector this small. For bigger, slower detectors they matter less and less, as they stay fixed while the ordinary signal grows like σ².

**For massless chains in D = 2, only the first holds.** Clicks come from white noise alone, about equally on both sides. There's no wrong-sign part, because the averaged rule is exactly the ordinary one (known).

### Is it the fault of the state?

Partly.

- **What every state must pay:** the average of W(x,x) grows. So anything built from the field squared *at single points*, such as a φ⁴ interaction, feels it in every state.
- **What can be avoided:** the commutator of two smooth averages depends only on the points they cover. It doesn't know the size of the universe. So for any fixed, finite list of smooth averages there's a state, finite at every point, that keeps them as quiet as their own commutators allow (Proposition 4).
- **Can one state quieten *all* smooth modes at once? OPEN.** I computed the lowest possible average over the smoothest 2% of modes. It's 0.449 at T = 13.2 and 0.515 at T = 15.2, against 0.617 and 0.704 for SJ. Nearly all of that floor (0.443 and 0.509) comes from the averaged rule, not the randomness. But it's still rising, and my regions are too small to say if it stops ([quiet.txt](quiet.txt), [floor.txt](floor.txt)).

## The size today

Flat space, Planck density, T = 13.8 billion years = 8 × 10⁶⁰ ℓ. **This is only a guide: our universe expands, and links reach back to times when it was very different.**

- The average of W(x,x) is between 0.0226 T and 0.0736 T (Theorem 1), so **1.8 to 5.9 × 10⁵⁹ ℓ⁻²**. A typical field value is about 4 to 8 × 10²⁹ Planck energies. An ordinary cut-off field would have about 0.1.
- **In the SJ state, noise beats the ordinary vacuum for every blob smaller than about √(w) ℓ, or 7 to 12 micrometres** (σ). That's an energy of about 0.02 to 0.03 eV. At the scale of visible light the noise variance would be thousands of times the vacuum's. We'd have noticed, if known fields behaved like this one.
- This is an extrapolation over 59 powers of ten from a proved bound on W(x,x) and a measured match between W(x,x) and the noise. It's for a massless scalar field. Nobody has built a link rule for light here.

## Checking the other agent's proof of linear growth

I had proved the same thing by the same method before I read it. **Verdict on [item 1](../../points-glow/blind/REPORT.md): PROVED. I found no gap that matters.**

| Step | Finding |
| --- | --- |
| SJ has the least total, any state | Right |
| Second moment, order T² per point | Right. Points near the edges only cost a constant |
| exp(−union) ≤ product of exp(−Vᵢ/4) | Right, since the union is at least the average. Extra points can only remove links |
| Q ≤ 24πT/ζ | Right. It covers all orderings: y above both points, below both, or between them. The change of variables cancels exactly in D = 4, with two branches for y. My own version gives the same form |
| ∫Q² ≤ (24πT)² · 4πT² | Right for a diamond, where ζ and the range of times are both at most T |
| Walks with repeated points | Right, but not shown. It needs the mean of (number of links)², which the same bound exp(−(V+V')/2) limits to order T⁴ |
| Hölder, taken over webs and eigenvalues together | Right |

PROOF.md adds explicit constants, D = 2 and 3, the massless chain rule in D = 2, and general rules. I checked the constants by random sampling, with separate code: the three moments head for 5.13, 148.8 and 74.4 as they should ([constants.txt](constants.txt)). At T = 80 they're 5.11, 143 ± 2 and 72 ± 1.

## Checking the no-go for homogeneous states

I went through Theorems 1, 2, 3(a) and 3(b) in [the blind report](../blind/REPORT.md) line by line. **I found no error.**

- The key step is right: averages over forward and backward boosts have the same limit. That forces the averaged neighbour to fail to commute only with its own past, and a second average then sends those points to infinity.
- In Theorem 2, boosting the state leaves the law of W(x,x) at a typical point unchanged, so no mass escapes in the limit. That's right too.
- I read 3(c) and Theorem 4 only quickly.
- I had been told the claims first, so this is a check by an informed reader, not a blind one.

So I dropped the search for an escape.

## Linear growth, or could it be as slow as a logarithm?

Let q(τ) be the mean square strength of the rule at proper time τ.

- If ∫ q τ dτ is finite, W(x,x) grows exactly in step with T in D = 4. This covers links, their average, and smeared versions that fall off. PROVED.
- If the strength falls like τ^(−a) with 0 < a < 1, the average grows at least like T^a. PROVED.
- So logarithmic growth would need a rule that never fades as a power of proper time. Whether one exists is OPEN. It would look nothing like an ordinary massless field in D = 4, which lives on the light cone.

## What this leaves open

1. **Is there one state on a large 4D web that keeps every smooth mode close to the ordinary vacuum?** If not, the link rule is in trouble whatever the state. If so, what picks that state?
2. **Does the same noise appear in an expanding universe,** where links reach back only to a hot, dense beginning?
3. **Is there a covariant rule in D = 4 that never fades as a power of proper time, yet averages to the ordinary massless response?** Only such a rule could avoid power-law growth.

## Files

| File | What it does |
| --- | --- |
| `webs.py`, `links.c`, `big.py` | Webs, rules, sparse links, spectra without a full solve. `big.txt` goes up to 32,000 points in D = 4 |
| `smooth.py`, `run_q3.sh` | Smooth averages by full solve. `smooth.txt`, `smooth_jmass.txt` |
| `detect.py` | Cold detectors. `detect.txt` |
| `quiet.py`, `floor.py` | The quietest any state can be on smooth modes |
| `constants.py`, `massive2d.py` | Checks on the proof's constants, and on the massive 2D rule |

**Limits.** All code here is new and shares nothing with the other folders. `big.py` and `smooth.py` agree on W(x,x) within errors where they overlap. I ran one to twelve webs per size. I stopped the 64,000-point run in D = 4 and the 48,000-point run in D = 3 to save time. The detector runs reach T = 22, with one web at the top size. I also ran a cubic lattice in `smooth.txt`, but its link strength isn't matched to the ordinary field, so I draw nothing from it.
