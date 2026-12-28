# Claim D: does the charge limit turn over at strong field? Prior-work search

Searched 27 December 2026. Rules as before: every source below was opened, and quotes are from the source files.

**Claim D.** In the set-up of 1709.07880 (AdS4, Einstein-Maxwell, charged scalar with Δ = 2, zero temperature), the smallest charge that keeps static solutions smooth, q_min(a), rises, peaks a little below the weak gravity charge q_W (about 0.98 for n = 8 near a = 9.8), then falls.

## Verdict

**We found no earlier example of claim D. But one published curve goes past a = 10 and contradicts it.** 2008.02513 plots the same free scalar, for n = 8 and Δ = 2, out to a = 11. There it reads 0.998 of q_W and is still rising. Our run gives 0.974 at a = 11. Our notes say the published curves stop at 10, so that needs correcting.

A single point decides it: **a = 11, q = 1.97 (0.985 of q_W).** Claim D says a smooth solution exists. 2008.02513 says it doesn't.

| Question | Answer |
| --- | --- |
| 1. Anyone past a = 10, or a turnover shown? | **Past 10: yes**, four curves below. None is described as turning over |
| 2. The strong-field argument for light scalars? | **Not found.** The parts are KNOWN, but we found nobody applying them to this match |
| 3. The match called a coincidence, inexact or profile-dependent? | **Not found.** Reviews call it exact. The nearest doubt is in 1901.11096, for strong dilaton coupling only |
| 4. An erratum? | **None found.** The corrected plot is only on arXiv, so the journal still has the old one |

## 1. Every published curve

q_min/q_W, read from the figure files. "Vector" means exact plotted coordinates. "Pixels" means about ±0.001.

| Paper, figure | System | Largest a | Near a = 10 | At the end | What they say about the limit |
| --- | --- | --- | --- | --- | --- |
| 1709.07880 v1, last figure (vector) | **Δ = 4**, n = 8 | **13.5** | 0.900 | 0.975, rising | "within a few percent of q_W and this difference is clearly decreasing with a" |
| 1709.07880 v2, Fig. 8 (vector) | Δ = 2, n = 8 | 10 | 0.9950 | **peaks at 0.9953 at a = 9.9, then 0.9950** | "just half a percent lower than q_W and this difference is clearly decreasing with a" |
| 1709.07880 v3, Fig. 8 (vector) | same | 10 | 0.9950 | last step up 0.0001 | same words |
| Crisford thesis, Fig. 7.5 | same | 10 | the v3 figure by eye | same | "appears to approach the dotted line q_min/q_W = 1 as a → ∞" |
| 1906.00235, `qmin` figure (pixels) | Δ = 2, n = 8, Maxwell and Born-Infeld | 10 | 0.991 | rising | "appears to approach some bound q_w as a increases" (2 for Maxwell) |
| **2008.02513**, two phase diagrams (pixels) | Δ = 2, n = 8, **free** and self-interacting | **11** | 0.992 | **0.998, rising** | dotted line at 2 for the free case |
| 2401.07866, Fig. 8 (your own reading) | Δ = 2, n = 8, ground and excited states | 10 | 0.9935 | rising | asymptote drawn at 2, cited to 1709.07880 |
| 1901.11096, dilaton (vector, ±0.002) | Δ = 2, α = 1/√3 | 14 | | 0.985, rising | "both singular curves approach the weak gravity bound" |
| same | α = 0.9 | **60** | | 0.972, rising slowly | "the approach becomes very slow" |
| same | α = √3 | 20 | | 0.862, flattening | "does not seem to approach the weak gravity bound" |
| 1901.11096, two Maxwell fields | Δ = 2, a₁ = 3a₂ | a₂ = 3.75 | | 0.9993 (q₁), 0.9994 (q₂) | "we reach it within 0.07%" |
| 2207.11703 | SU(2) field, not a scalar, n = 4 | about 65 | | **falls** to a floor | "Unlike the results for the charged scalar field, the minimal charge … is a decreasing function" |

**The free-scalar curve in 2008.02513, in full**

| a | 8.5 | 9.0 | 9.5 | 9.8 | 10 | 10.25 | 10.5 | 10.75 | 11 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2008.02513 | 0.956 | 0.976 | 0.985 | 0.990 | 0.992 | 0.994 | 0.996 | 0.997 | 0.998 |
| Ours | 0.955 | 0.975 | 0.981 | 0.982 | 0.982 | | | | 0.974 |

The two agree up to a = 9 and part after that.

**Points against claim D**
- Two separate groups (Santos and co-workers, and the Lanzhou group behind 1906.00235, 2008.02513 and 2401.07866) get 0.991 to 0.995 at a = 10.
- The two-Maxwell curves are a close relative. With the scalars off, the two fields act as one of strength √(a₁² + a₂²), by the symmetry the paper describes. On that measure a₂ = 3.75 is 11.9, and the curve is within 0.07% of the bound and not falling. It isn't the same problem, because only one charge is lowered and the other scalar is present.

**Points that leave it open**
- The published values at a = 10 differ from each other by up to 0.4%. That is close to the size of the gap to q_W, so the approach to exactly 1 isn't settled by these figures.
- Version 2's curve does turn over, by 0.0003 at its last point, while the text says the gap is "clearly decreasing". That is probably numerical noise. Version 3 replaced the curve and its last points are flat.
- Both groups say large a is hard. 1709.07880: "It is difficult to push the numerics to larger values of the amplitude". 2401.07866: solutions "become highly sensitive to changes in q … making it difficult to obtain precise q_c values for very large a".
- 2008.02513 lowers q "until meet an obstruction". If a solver stopped early, its q_min would come out too high. That's our inference, and nothing in the paper shows it happened.
- 2008.02513 isn't fully consistent about its numbers. For λ = −1 at a = 9, a caption says q = 1.947 and the text says 1.9123. The figure agrees with the text.

**Did anyone fit an asymptote?** No fit is described anywhere. The limits are drawn as lines. The "linear extrapolation" in 1709.07880 v3 is a different thing: it finds where 1/K reaches zero as q falls, at fixed a.

**Methods and grids**
- 1709.07880: DeTurck method, spectral collocation. We found no grid size in the text.
- 1901.11096: we found no grid size.
- 1906.00235: finite elements, 120×300, relative error below 10⁻⁵.
- 2008.02513 and 2207.11703: finite elements, 200×300, below 10⁻⁵.
- 2401.07866: 420×300, checked on 400×400 and 450×450.

**Tables.** We found no table of q_min anywhere. Only a_max is tabulated.

**This may tie up one of our loose ends.** Our solvers ran past the published a_max. Others did too:

| | n = 2 | n = 4 | n = 6 | n = 8 | n = 10 |
| --- | --- | --- | --- | --- | --- |
| 1709.07880, table in v3 | 2.64 | 4.88 | 6.48 | 7.97 | 9.02 |
| 1906.00235, Table 1 | | 4.95 | 6.53 | 8.06 | 9.13 |
| 2401.07866 | 2.74 | 4.95 | | 8.08 | |

2401.07866 puts the difference down to "computational accuracy caused by grid precision". In 1709.07880 v3 the corrected Fig. 8 ends at 8.07, but the table still says 7.97.

## 2. The strong-field argument for light scalars

**Not found.** The parts are KNOWN:
- 0901.1160 gives the condition for a large flat extremal black hole. In our units it is q² ≥ 2Δ(Δ − 3) + 3. For Δ = 2 the right side is −1, so any charge will do.
- 2503.05862 and 1509.01647 compare that condition with the small black hole one.

We found no citer of the five papers saying that a strong field makes the middle act like a flat black hole, or that the match must fail for that reason. The argument also gives only the behaviour at very large a. It doesn't say where the turnover comes, and the figures above suggest it may be well past 11.

## 3. How others describe the match

**As exact**
- 2201.08380 (review, section on general relativity): "there is evidently a one-to-one correspondence between satisfying the WGC and obeying cosmic censorship in this setup".
- 2409.02161 (Rudelius): "cosmic censorship is restored precisely when the WGC is satisfied!"
- 2212.06187 (Agmon and others): the conjecture "resolved the puzzle, including the precise numerical factors".
- Crisford's thesis, section 7.2.1: "both necessary and sufficient for the WCCC to hold".

**More carefully**
- 2102.01111 (van Beest and others) and 1903.06239 (Palti) claim only that enough charge removes the violation.
- 1906.02206: theories that violate the conjecture "can also violate cosmic censorship".
- 1906.01477: the suggestion "is weaker in the presence of dilatonic scalar couplings".
- 1901.11096, for α > 1: "It is possible that the singular curve will eventually approach q/q^W = 1 at much larger amplitudes, but if not, cosmic censorship is preserved in these theories for charges slightly less than the weak gravity bound." **This is the closest anyone comes to claim D, but it's for strong dilaton coupling, not the plain Maxwell case.** 2201.08380 repeats it.
- 2008.02513: with self-interaction the limits "are no longer equal to the weak gravity bound for free scalar case".
- The thesis has its own caveat: the bound "may not be necessary. We cannot rule out the possibility that hovering black holes might form even when q < q_W."

**On the profile,** 1901.11096 says of its two-field case: "We have tried a couple of different fall offs, and the results remain unchanged." We found nobody saying that the match depends on the profile.

## 4. Versions of 1709.07880, and the thesis

- **v1, September 2017.** Full solutions for Δ = 4, out to a = 13.5.
- **v2, December 2017.** Full solutions redone for Δ = 2, out to a = 10. We saw no note saying why the Δ = 4 curve was dropped. An n = 10 column was added.
- **v3, July 2019.** "One plot corrected, conclusions unchanged." It is Fig. 8, with the footnote "We thank Yong-Qiang Wang for pointing out an error in an earlier version of this plot." The new curve bends back below a = 8 (to 7.95) and starts near 8.06, instead of rising straight from 8.00. Between a = 8.1 and 8.4 the values change by up to 0.11. At a = 10 they don't change. The stability figure was also redrawn, and the linear extrapolation was explained.
- **Journal, Phys. Rev. D 97, 066005.** Its Fig. 8 is the version 2 plot. Crossref lists no update to the article and INSPIRE lists no erratum. The publisher's page refused us (403), so we couldn't check it directly.
- **Crisford's thesis, August 2019.** Opened from INSPIRE's copy. Chapter 7 stops at a = 10, has no grid sizes and no table. It says other n and Δ "have also been tried and give similar results", without listing them.

## What we searched, and what we couldn't open

- **Citers.** INSPIRE lists 163 records citing at least one of the five papers. 131 have arXiv numbers. One of those (1905.02736) has no text to download. We searched the full text of the other 130 by keyword and read the passages that cite these papers, where the search found them. We didn't read them all from end to end. We also searched the theses of Crisford, Masachs, Markevičiūtė and Jansen.
- **Not opened:** the other 28 records, which have no arXiv number. Most are about thermodynamics. "A Gentle Hike Through the Swampland" (2024) is the one most likely to discuss the match.
- **arXiv:** 11 searches, sorted by newest, including "weak gravity" with "cosmic censorship", "coincidence", "planar", "counterexample" and "amplitude". **Zenodo:** 5. **GitHub:** 4, with no results. **Web:** 2. Nothing closer turned up.
- Santos's August 2017 Copenhagen slides stop before this result.
