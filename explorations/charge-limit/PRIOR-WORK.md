# Has anyone already tested the charge limit for 1/r boundary fields?

Searched on 27 December 2026. This is a literature check. No physics claim was proved here.

## The answer

| Claim | Verdict |
|---|---|
| (a) For a 1/r profile and a light scalar (Δ = 2), smooth static hairy solutions exist at any amplitude for charges well below q_W | **Not found.** The gap is stated in print, in Crisford's thesis. |
| (b) For a 1/r profile and a heavy scalar, a charge of exactly q_W does not destabilise the bare solution before the maximum amplitude, and hairy solutions beyond it appear through a jump | **Not found.** A close relative for large black holes follows from a 2009 formula. |
| (c) A c(F²)² term with the physical sign lowers the maximum amplitude | **Published in Born-Infeld form for n = 4, 6, 8, 10** (arXiv:1906.00235, Table 1). Treat it as KNOWN. The 1/r case was not found. |

No paper we found puts a charged scalar on a 1/r profile in AdS4 with gravity included. "Not found" means only that. The searches and their limits are listed at the end.

**The main risk is not priority. It is the word "smooth" in (a).** See "A warning about the horizon" below.

## What the original papers claim

Notation: the profile is p(r) = (1 + r²/ℓ²)^(-n/2), so n = 1 is the 1/r case. Δ is the scalar's dimension.

### 1709.07880, Crisford, Horowitz and Santos (opened in full)

- **Action.** S = 1/(16πG) ∫ √-g [R + 6/L² - F² - 4|DΦ|² - 4m²|Φ|²], with D = ∇ - iqA.
- **The limit.** q_W = Δ/L (eq. III.6), with Δ = 3/2 + √(9/4 + m²L²). It comes from asking when an arbitrarily *small* extremal charged black hole can shed charge by superradiance.
- **Profiles.** Section II takes a profile "that vanishes at large radius faster than 1/r". Footnote 3 covers the horizon condition: "When p(r) falls off like 1/r or slower, this is no longer the case". The profiles used are n = 2, 4, 6, 8 and 10. There is no n = 1 run with a scalar.
- **Masses.** The onset of instability is shown for Δ = 2 and 4 at each n. A scan over Δ, from 1 to 6, is shown for n = 8 only (Fig. 4). Its ratio q_min/q_W "is always less than one". (Corrected on 27 December 2026: we first said it rises towards one as Δ grows, and that the scan reaches 7. It stops at 6 and levels off near 0.83. See [the second search](PRIOR-WORK-HEAVY.md).)
- **Full hairy solutions.** Shown for n = 8, Δ = 2. Other n and Δ are said to have "similar conclusions".
- **How precise the match is.** At a = 10 the singularity appears at a charge "just half a percent lower than qW and this difference is clearly decreasing with a".
- **Necessary as well as sufficient?** Yes, within scope: "both necessary and sufficient to preserve cosmic censorship for this class of examples". Two cautions sit beside it. Footnote 2 says "Since our work is numerical, we cannot establish this rigorously." The discussion says that if hovering black holes form, censorship "might also be preserved for some q < qW".
- **Why it matches.** Only a rough picture is given: a large localised charge whose geometry is "perhaps similar to that outside a small charged black hole", which cannot have smooth scalar hair below the limit. We saw no perturbative or no-force argument.

That picture depends on the localised charge looking like a small black hole. A scale-invariant 1/r source has no such small region, so the picture gives no reason to expect q_W there. This last step is our reading, not theirs.

### The other papers

| Paper | Scalar? | Fall-off | What matters here |
|---|---|---|---|
| 1412.1830, Horowitz, Iqbal, Santos, Way | No | includes 1/r | Exact point-charge solution, maximum amplitude about 0.678, two branches. Its 1/r profiles flow to it at large distance. |
| 1604.06465, Horowitz, Santos, Way | No | n = 8 | Expects the same features "as long as it falls off faster than 1/r". |
| 1702.05490, Crisford, Santos (last page not read) | No | 1/r | Time-dependent violation. Guesses a critical charge-to-mass ratio of order one, tied to charged hovering black holes. |
| 1901.11096, Horowitz, Santos | Yes, with a dilaton or two charges | faster than 1/r in what is shown | "In most cases it is also necessary." For dilaton coupling above 1 they could not show it is necessary. |
| 2008.02513 | Yes, self-interacting | n = 4 to 10, needs n > 1 | At Δ = 2 the smallest charge moves from 2 to between 1.95 and 2.12. A mismatch of a few per cent is therefore already in print, for interacting scalars. |
| 2207.11703 | SU(2) vector field | n = 4 | States that n > 1 is needed. |
| 2401.07866 (most read) | Yes, excited states | n = 2, 4, 8, "faster than 1/r" | Ground state limit 2, higher for excited states. |

## Claim by claim

### (a) Light scalar below q_W: not found

- **The gap is acknowledged.** Crisford's Cambridge thesis (doi 10.17863/CAM.46123, section 7.3) says: "Another problem with the above results is that we always work with n ≥ 2. This is because the numerics for the stationary solutions are easier to handle." It adds that "it is unfortunate that we cannot compare the results of this Chapter directly to the results of the previous one, using the same value of n". The previous chapter used n = 1.
- **The idea was suggested in 2014.** 1412.1830, discussion: "Even in the phase without black holes, if the electric field in the bulk is strong enough along the axis r = 0, one might expect there to be an instability to forming a nonzero charged scalar field there." Credit this.
- **The same mechanism is known without gravity.** Aharony and co-authors (2211.11775, abstract; 2310.00045, part read) study a charge whose field on AdS2 is strong enough to pull out a screening cloud of charged scalar. They do not include gravity, a maximum amplitude or q_W.
- **A lower-dimensional cousin.** 2512.24482 treats a charged scalar cloud screening an extremal charged black hole in AdS3. Only parts were read.

### (b) Heavy scalar at q_W: not found, but expect the comparison

- **It conflicts with how the result is worded.** 1901.11096 says "for all profiles n, Φ perturbations become unstable before a reaches amax". The figures behind that use n of 2 or more. The review 2201.08380 says "for all choices of n", and its definition allows n = 1.
- **A close relative follows from Denef and Hartnoll (0901.1160, section on the weak gravity bound read).** For large flat black holes, their eq. 15 needs (γq)² ≥ 3 + 2Δ(Δ - 3). The small black hole limit is γq = Δ. The two cross at Δ = 3 + √6, about 5.45. So above that mass, a scalar at exactly q_W does not destabilise a large extremal black hole. The crossing is our arithmetic. They do say that their condition is a natural candidate for the weak gravity bound, and that "smaller black holes can require a more stringent condition".
- **Rerunning the project's existing point-charge script** gives a crossing at Δ = 5.19 at the maximum amplitude, stable from 30 to 90 grid points. It is near 5.45 but not equal to it. This is the same code run again, so it is not an independent check.
- **q_W is not the only proposed limit in AdS.** 2503.05862 (part read) argues for a limit that is strongest for the *largest* black holes. A referee could say that a mismatch for heavy scalars only shows q_W was the wrong limit.

### (c) The (F²)² term: known in all but name

- Hu, Song, Sun, Li and Wang (1906.00235, opened in full) use L = (4/b)(1 - √(1 + bF²/2)). Expanding gives -F² + b(F²)²/8, so b > 0 is a positive (F²)² term plus higher powers. The expansion is ours.

| b | n = 4 | n = 6 | n = 8 | n = 10 |
|---|---|---|---|---|
| 0 | 4.95 | 6.53 | 8.06 | 9.13 |
| 0.25 | 4.22 | 5.51 | 6.56 | 7.45 |
| 0.5 | 3.82 | 4.99 | 5.94 | 6.76 |
| 1 | 3.35 | 4.36 | 5.20 | 5.91 |

- They state that the maximum amplitude "decreases with the increasing of the Born-Infeld parameter b". They also find that the smallest protective charge at Δ = 2 rises from 2 to 2.23, 2.43 and 2.708.
- **Left over:** the 1/r case, the exact first-order coefficient, and the link to the sign required by the weak gravity conjecture. The paper says the conjecture in Born-Infeld theory "is still not clear". These are small additions, not a headline.

## A warning about the horizon

Hickling (1504.03723, main sections read) studied static, scale-invariant bulk solutions with no charged scalar. When the source breaks the larger SO(2,1) symmetry, "In place of the extremal horizon they have a null singularity". Tidal forces diverge there.

The exact point-charge solution keeps that symmetry. A hairy solution whose time and radial metric functions differ, or whose electric potential depends on angle, breaks it. So the solutions in (a) may have a singular horizon even though F² and the curvature scalars stay finite. This is our inference: Hickling did not include a charged scalar.

- Compute the tidal forces along a falling path before calling any solution smooth.
- State which test of smoothness is used. The published papers mostly track curvature scalars, and Horowitz, Kolanowski and Santos (2210.02473, abstract) find that almost all extremal AdS black holes have diverging tidal forces with finite scalars. A mild singularity may therefore not count against (a), but it must be reported.
- A static solution existing does not show that the time-dependent problem reaches it.

## How later papers use the match

1. Harlow, Heidenreich, Reece and Rudelius, "The Weak Gravity Conjecture: A Review", 2201.08380, section 7.3: "Thus, there is evidently a one-to-one correspondence between satisfying the WGC and obeying cosmic censorship in this setup."
2. Rudelius, "An Introduction to the Weak Gravity Conjecture", 2409.02161, section 4: "In other words, cosmic censorship is restored precisely when the WGC is satisfied!" It goes on: "this censorship connection seems like an important piece of evidence in favor of the WGC."
3. van Beest, Calderón-Infante, Mirfendereski and Valenzuela, "Lectures on the Swampland Program in String Compactifications", 2102.01111: if the theory includes charged states that "satisfy the WGC, then the theory does not violate Weak Cosmic Censorship any more".
4. Palti, "The Swampland: Introduction and Review", 1903.06239, section 3.3: "a violation of this conjecture could occur unless a charged particle satisfying the Weak Gravity Conjecture is added to the theory."
5. Snowmass TF1 report, 2210.01737: "in the absence of the weak gravity conjecture Einstein Maxwell theory in AdS4 can violate the conjecture".
6. Heidenreich, Reece and Rudelius, 1712.01868: "detailed evidence from numerical GR, has suggested that the WGC could be a consequence of the Weak Cosmic Censorship Conjecture".

**What this means.** Quotes 1 and 2 use an exact match, so (a) would bear on them directly. Quotes 3 to 5 mostly use one direction: enough charge removes the violation. Claim (a) leaves that direction alone. Claim (b) touches it only for the "goes unstable in time" argument, because smooth-looking hairy solutions still exist beyond the maximum.

## What was searched

- **Citations.** Every INSPIRE record citing 1709.07880 (146), 1702.05490 (104), 1604.06465 (97) or 1412.1830 (49): 276 different records. All titles were read. **Abstracts were read for about 60 of them**, chosen by keyword and by hand, not for all 276. The 5 papers citing Hickling were also checked.
- **INSPIRE, by idea.** Point charges, charged defects and localised chemical potentials in holographic superconductors; AdS2 × S1; hovering black holes with a charged scalar; line and monodromy defects; holographic Kondo models; supercritical impurities and atomic collapse; charged hyperbolic black holes; critical charge and censorship; higher-derivative corrections; no-hair and near-horizon theorems.
- **arXiv, newest first.** Thirteen abstract searches on 27 December 2026. The newest related papers, 2612.37595 and 2612.09725, were checked by abstract and treat other problems.
- **Web, GitHub and Zenodo.** Four web searches in all, one aimed at GitHub and Zenodo. No code or data for this problem turned up. GitHub and Zenodo were not searched directly.

**Opened in full:** 1709.07880, 1906.00235.

**Nearly all or all relevant sections read:** 1702.05490, 1604.06465, 1412.1830, 1901.11096, 2008.02513, 2207.11703, 2401.07866, Crisford's thesis (chapters 6 and 7), 1504.03723.

**Part read, or searched for key passages:** 0901.1160, 0908.3677, 2503.05862, 2310.00045, 2512.24482, 1407.5630, 2404.15148, and the reviews quoted above.

**Abstract or contents only:** 2211.11775, 2210.02473, 0906.2353, 1311.3673, 2408.11088, 2405.06014, 2005.03046, 1811.04166, 2012.12892, 2610.40371, 2504.03453, 2407.00151, the holographic Kondo papers (including 1310.3271 and 1612.06860).

**Weak spots**

- About 216 citing papers were judged by title alone.
- Gubser and Nellore (0810.4554) was not opened. Its link to the weak gravity conjecture is unchecked.
- Two theses were only searched for key words: Hickling's, and one on stationary AdS black holes.
- Nobody was asked whether unpublished n = 1 results exist.

## Before spending days on it

1. Check tidal forces on the hairy solutions' horizon. If they diverge, claim (a) needs rewording first.
2. Test a full 1/r profile with a smooth centre, not only the scale-invariant solution.
3. Drop (c) as a result. Cite 1906.00235.
4. For (b), compare openly with the 5.45 crossing and with the other proposed AdS limit.
