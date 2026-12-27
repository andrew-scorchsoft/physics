# K03 referee report on BUNDLE.md and the flat 3+1 fit

27 December 2026. One hostile AI agent, given the question first. It wrote its own code and froze a set of blind results before opening `BUNDLE.md`, `bundle/`, `fit_beta.*`, `chains.cpp` or `runs/`. No specialist has checked anything here. All results are NUMERICAL unless marked. Code: [referee-code/](referee-code/).

## Verdict

The simulation is sound: independent code agrees wherever we overlap. **Two of the interpretations need changing, one side result is already known, and several claims need softer words.**

| # | Claim | Verdict |
|---|---|---|
| 1 | The data, the search and the trimming | **Stands** |
| 2 | Low exponents of 2611.09056 above 1+1 come from finite-size drift | **Stands in 3+1, reworded. In 2+1 drift is only one of two explanations** |
| 3 | "Ellipsoid excluded in 1+1 and 2+1, open in 3+1"; "passes 1/2 near T = 64" | **Wrong variable. Must change.** Against time, which is what the source plots, it's excluded in 3+1 too |
| 4 | p = ξ fails | **Stands in 1+1. Weaker above** |
| 5 | Inner spread about T^(1/2), because 2ξ − β = 1 | **Stands for the root mean square only, and KNOWN** (droplet theory, 1991) |
| 6 | α ≤ 0.699 in 2+1, so not 1/√2 | **Stands.** Say "at most 0.700" |
| 7 | Flat 3+1: 0.171(2), or 0.1845 plus a constant, both fit for t ≥ 32 | **True but says almost nothing.** Any β from 0.15 to 0.22 fits too |
| 8 | The two odd skewness values | **Chance.** Both go away with new seeds |

## 1. Blind measurements

Density 1. L counts points strictly between the two events. My search uses a tree of spatial blocks that store first-arrival times. In 1+1 it is patience sorting. It matched all-pairs brute force on every level of all 14 test intervals (792 to 13,697 points).

| | T | Sprinklings | L/T | Skewness | Mean r, middle third | Same in BUNDLE | Inner rms | Same in BUNDLE |
|---|---|---|---|---|---|---|---|---|
| 1+1 | 128 | 4,000 | 1.3561(5) | 0.22(5) | 5.82(5) | 5.74(3) | 2.22(5) | 2.16(3) |
| | 512 | 4,000 | 1.3906(2) | **0.231(33)** | 14.36(14) | 14.40(9) | 4.25(15) | 4.60(11) |
| | 4096 * | 250 | 1.4080(2) | 0.15(16) | 57.4(2.2) | 53.5(1.3) | 13.1(1.9) | 12.7(1.3) |
| 2+1 | 32 | 4,000 | 1.2982(7) | 0.28(5) | 2.659(15) | 2.663(8) | 1.460(16) | 1.488(7) |
| | 128 | 500 | 1.3877(7) | 0.34(11) | 6.27(11) | 6.10(4) | 2.93(11) | 2.89(4) |
| | 256 | 400 | 1.4087(5) | **0.56(15)** | 9.45(18) | 9.54(11) | 4.00(18) | 4.05(10) |
| 3+1 | 16 | 3,000 | 1.1733(10) | 0.40(4) | 1.887(9) | 1.890(5) | 1.258(11) | 1.268(7) |
| | 32 | 500 | 1.2628(14) | 0.48(16) | 2.72(3) | 2.76(1) | 1.71(4) | 1.76(2) |

\* Chosen after opening the bundle, to test its low point there. In 2+1 from T = 64, in 3+1 at T = 32 and in 1+1 at T = 4096, I kept only a wide tube round the axis. Tube and whole interval gave identical results on the six shared sprinklings I compared. The code and seeds for all the other rows were fixed before I opened the bundle, but 2+1 at T = 128 and 256 and 3+1 at T = 32 finished after. [blind-snapshot.txt](referee-code/blind-snapshot.txt) is what I had before opening it; [results.txt](referee-code/results.txt) is the final set.

**Does a finite T bound the limit?** Yes. Put an event halfway. The two half intervals are disjoint and lie inside the big one, and a chain in one followed by a chain in the other is a chain. So E L(S+T) ≥ E L(S) + E L(T), and the limit v is the supremum of E L(T)/T. Every finite-T mean is a lower bound on v, provided the end events aren't counted. Counting links instead (L + 1) breaks this. The inequality is proved; the value put into it is a Monte Carlo mean with an error bar.

**Limit constants**, fitting L/T = v + aT^(β−1) + c/T:
- 1+1: 1.4140(2), against the exact 1.4142. So the fit form can be trusted.
- 2+1: 1.4413(11), so m = 2.252(2). BUNDLE's 1.4425 and 2.255 agree.
- They are **not equal**. The 2+1 mean at T = 512 already exceeds √2 (section 6).

## 2. Width exponents and the source's low values

- My local exponents for mean r (middle third) agree: 0.63 to 0.68 in 1+1; 0.57, 0.57, 0.67(3), 0.59(4) in 2+1; 0.53, 0.53 in 3+1.
- The source's figure for D = 4 runs only from N ≈ 1,300 to 210,000 (log N from 7.2 to 12.3), **not to a million**. It shows b = 0.115 and 0.116. Its table says 0.111.
- I drew a smooth curve through BUNDLE's widths (KPZ power plus a constant) and fitted it over those plotted sizes, read off by eye. That gives **b = 0.114 and A = 0.333**; the figure's fits have 0.115 and 0.333. So in 3+1 drift accounts for all of the shortfall. This is stronger evidence than BUNDLE offers.
- In 2+1 it's weaker. The source's interval for ξ, 0.523 to 0.610, contains BUNDLE's drifted 0.591 and misses 0.620 by only 0.01. Noise plus a small drift would do. Its 2+1 sizes aren't stated.
- "Climbs steadily with size" is wrong for 2+1. The table reads 0.582, 0.604, 0.591, 0.646, 0.604, 0.50. In 3+1 the last two steps differ by half a standard error.
- The 1+1 table leaves out the rows for 2048–4096, 0.580(39), and 4096–8192, 0.71(8). With T ≥ 1024 only, BUNDLE's rms fit gives 0.622(16), 2.8 standard errors below 2/3. That should be on the page. My new run says it's chance: 57.4(2.2) at T = 4096 gives **0.667(19)** from 512 to 4096.
- Its mean L at T = 4096 is 4.6 steps above mine (5771.6 against 5767.0). That confirms the rounding flaw it reports, at the size it reports.

**Wording:**
- Finding 1: "The exponents in 2611.09056 are low in 3+1 because its intervals are short. Our widths, fitted over the sizes in its figure, give back its exponent. In 2+1 drift of the same sign is there, but its error bar nearly reaches the KPZ value anyway. The local exponent rises with size in 3+1. In 2+1 it scatters about 0.60 to 0.62 from T = 32."
- Replace "the source's sizes only (N below 1.1 million)" with "sizes up to N = 1.1 million; the source's D = 4 figure stops near 210,000".

## 3. Shape: the main error

BUNDLE measures s by **step number**, (k − 1/2)/L. The source plots r against **time**, and its ellipsoid is "in the t-r plane". These differ at finite size, because chains gain fewer steps per unit time near the tips. The effect is large. `bundle/results.txt` already prints the profile against time, but nobody fitted it. I did:

| | T | p by step number | p by time (mean radius) |
|---|---|---|---|
| 1+1 | 64 / 256 / 1024 / 2048 | 0.52 / 0.58 / 0.60 / 0.61 | 0.68 / 0.64 / 0.63 / 0.62 |
| 2+1 | 32 / 64 / 128 / 256 | 0.44 / 0.50 / 0.53 / 0.56 | 0.63 / 0.60 / 0.59 / 0.60 |
| 3+1 | 32 / 64 / 128 | 0.43 / 0.47 / 0.52 | 0.57 / 0.56 / 0.56 |

New seeds, with errors from leaving out blocks and the outer 3% dropped:

| | T | p by step number | p by time | χ² of ellipsoid by time, on 14 |
|---|---|---|---|---|
| 2+1 | 256 | 0.544(11) | 0.576(10) | 181 (best fit 5) |
| 3+1 | 32 | 0.442(7) | **0.584(5)** | 694 (best fit 8) |
| 3+1 | 64 | 0.472(15) | **0.570(8)** | 256 (best fit 7) |

Leaving out the outer 12.5% gives 0.582(12) and 0.536(22) for the two 3+1 rows, so part of the rejection at T = 64 comes from nearer the tips. My blind runs, also by time, gave 0.63 (1+1, T = 512), 0.59 (2+1, T = 256) and 0.565 (3+1, T = 32).

- **"Except by accident at the source's sizes" and "passes 1/2 near T = 64" are artefacts of using step number.** Against time, p never passes 1/2. It starts high and falls.
- **3+1 is not open at these sizes.** At N = 137,000 and 2.2 million, close to the source's 592,000, a true ellipsoid is excluded against time.
- The two choices close in on each other from either side. That suggests limits near 0.61, 0.58 and 0.55 for the fitted p. Only the pair together shows how big the finite-size error is.
- Be fair to the source. It writes "ellipsoidal" in quotation marks and "much like an ellipsoid", about one scatter plot. It never claims p = 1/2.
- "The question of whether this result holds for large intervals is still open" may refer to the growth of the thickness, not the shape: the next paragraphs argue about growth. `PRIOR-WORK.md` states the shape reading as fact.

**Wording:** "Against time, as the source plots it, the bundle's ends are more pointed than an ellipsoid's: p is 0.56 to 0.60 above 1+1 and falls slowly with size. An exact ellipsoid, p = 1/2, is excluded in all three cases at the sizes run. Against step number p is lower and rises. The two should meet at large T."

**p = ξ.** By time, 1+1 gives 0.62 to 0.64 for T ≥ 256, against 0.667: it fails both ways. In 2+1 it's 0.576(10) and 0.60 against 0.620, and in 3+1 0.570(8) against 0.59. That's two to four and a half standard errors, with drift the same size. Say "fails in 1+1, disfavoured above".

The argument for why is reasonable and has support (section 8). The s^(1/3) correction is still a guess.

## 4. Inner spread

- Confirmed for the root mean square: local values 0.46(5), 0.48(5), 0.45(6) in 1+1 from T = 64 to 512, and 0.52(3), 0.48(6), 0.45(9) in 2+1 from 32 to 256. In 3+1 BUNDLE's 0.473(10) is 2.7 of its own standard errors under 1/2, so "in every dimension" is a little strong.
- **It isn't the width of a typical bundle.** In 1+1 at T = 512, 5% of the sprinklings carry 74% of the inner variance. The rms is 4.2, the median 0.9. At T = 256 in 2+1 the 5% carry 35%, in 3+1 at T = 32 17%.
- The argument itself says so. A tie at distance T^ξ has chance T^(−β), so the q-th moment grows as T^(qξ−β). For q = 2 that's T^1. For the mean distance it's T^(ξ−β): **1/3 in 1+1, not 1/2**. I measured 0.33(5), 0.35(6), 0.33(6). Expect 0.38 in 2+1 and 0.41 in 3+1; I got 0.36 to 0.46 and 0.41(5). The source uses a mean radius, so this matters.
- "Most of the thickness isn't thickness" is fair in 1+1 and 2+1. In 3+1, at the source's sizes, the inner part is 35% to 44% of the mean square.

**Wording:** "The root mean square inner spread grows about as T^(1/2). Rare sprinklings with two well-separated groups of longest chains carry much of it; the mean and median grow more slowly. This is the droplet argument of Fisher and Huse (1991) and Hwa and Fisher (1994). KNOWN as an argument. We found no earlier measurement for longest chains."

## 5. Errors and the trimmed cut

- *Cut.* Their own test stopped at T = 32 (2+1) and 16 (3+1). I ran their code at T = 128 (2+1, cut 12.5) and T = 32 (3+1, cut 7) against the whole interval, 60 sprinklings each: no L and no bundle changed. The largest losses were 6.97 and 5.62. My tube has a different shape and gives the same averages. **The trimming is safe.**
- *Rounding.* Real, and confirmed. It pushes L up, the wrong way for a lower bound. At T = 1024 in 2+1 it's about 0.3 steps, or 0.0003 in L/T.
- *Errors.* Leaving out blocks is right. My scatter agrees with theirs. The fit errors hide the drift, as BUNDLE says.

## 6. The length constant

- **Stands.** The inequality is right, L is counted the right way, and trimming can only lower L. BUNDLE has 1.4222(4) at T = 512, 21 standard errors over √2. My own 14 new sprinklings there give 1.4209(13), five over.
- 1.4306(5) allows for neither the rounding nor two standard errors. **Say "at most 0.700 (two standard errors, statistical)".**
- 2401.17376 says α₁ ≲ α₂ ≲ α₃, "smaller or about equal". "Its main text says α doesn't fall" is fair. Its footnote says "seems to suggest", so call it a suggestion.
- Worth adding: 1807.08701 says its data are "consistent with β_d = 2 for all d" (its β_d is our m). The same bound gives m ≥ 2.23 in 2+1, so that is out too. The published 2.296 and the proved range 1.778 to 2.614 don't clash with this.
- 3+1 has only a fit: m about 2.32. We found no published value.

## 7. The flat 3+1 fit

- The numbers in `fit_beta.out` are right: χ² is 0.1 on 4 and 0.6 on 4. No query was flagged late.
- **It can't tell exponents apart.** With a free constant and t from 32 to 128 I get χ² on 3 of 0.4 (β = 0.15), 0.01 (1/6), 0.4 (0.1845), 1.0 (0.195) and 3.6 (0.22). The old 1/6 fits as well as anything. Leaving that out makes the sentence misleading.
- Times in one run aren't independent: neighbouring ones correlate at 0.5 to 0.96 across the seven seeds. So χ² can't be read as a test, and 0.0020 is a little small. The seed-to-seed error is 0.0023.
- The start time matters more than the error: 0.1750(14) from t = 23, 0.1711(20) from 32. From 23, a free constant gives 0.138(15) and 0.1845 does worse (10.8 on 5) than a bare power (7.4 on 5). From 16, nothing fits.

**Wording:** "For t ≥ 32 a bare power gives 0.171(2). With a constant added, anything from about 0.15 to 0.22 fits, including both 1/6 and 0.1845. The run doesn't settle the exponent."

## 8. Skewness

| | New seeds | BUNDLE | All together | Expected |
|---|---|---|---|---|
| 2+1, T = 256 | 0.56(14) on 400, my code; 0.45(8) on 700, their code | 0.04(7) on 1,000 | **0.29(5)** on 2,100 | 0.33 |
| 1+1, T = 512 | **0.231(33)** on 4,000 | 0.304(27) on 8,000 | – | 0.224 |

The new 2+1 value, 0.49(7) pooled, is two standard errors high; theirs was four low. Together they're where they should be. Replace the "one odd point" paragraph with this.

## 9. Is 2611.09056 represented fairly?

Mostly. The definitions, tables, intervals and the Meyer credit are right. Fix these:
- The N range (section 2) and the ellipsoid wording and variable (section 3).
- Its figure caption says "all-element definition", but the plot's title says middle third. The numbers match the middle third, as BUNDLE assumed.
- It says its exponents "seem to match" KPZ. BUNDLE should quote that when it calls them low, since for D = 4 it's fair at its precision.
- For 1+1, its growth claim is already a theorem: Johansson (2000) proved 2/3 for **all** maximal paths at once in this same Poisson model.

## 10. Prior-art search

27 December 2026: INSPIRE full text, arXiv listings and abstracts (including September to December 2026), Zenodo, GitHub and the web. *Terms:* last passage percolation, Hammersley, longest increasing subsequences (all, union, overlap, unique), near-geodesics, twin peaks, multiple maximisers, Bernoulli geodesics, directed polymers with degenerate ground states, causal set longest chain. The INSPIRE search for causal sets with last passage percolation or with KPZ returned only 2611.09056. Several arXiv abstract searches returned nothing, so a miss is possible.

**Thickness of the whole set of longest chains**
- [cond-mat/0602200](https://arxiv.org/abs/cond-mat/0602200), Monthus and Garel (opened). Section on droplet theory: a nearly tied path of size L has chance T/L^θ and size L^ζ, so the mean square is T L^(2ζ−θ) = T L. (T is temperature there.) **That is BUNDLE's argument in other symbols**, credited to Fisher and Huse (Phys. Rev. B 43, 10728, 1991) and Hwa and Fisher. At finite temperature the linear growth is an exact identity, from a symmetry of the noise; Hwa and Fisher give it for any dimension.
- [cond-mat/9309016](https://arxiv.org/abs/cond-mat/9309016), Hwa and Fisher (opened). The same rare near-ties, with a power-law tail of sizes.
- Tang, J. Stat. Phys. 77, 581 (1994) (not opened; cited by the first). Exact ties with two-valued noise in 1+1: chance of two separate best paths falls as L^(−2/3).
- [math/9910146](https://arxiv.org/abs/math/9910146), Johansson (opened). All maximal paths in the Poisson model, exponent 2/3. Nothing on their spread about each other.
- [1607.02219](https://arxiv.org/abs/1607.02219) (opened). All geodesics in Bernoulli percolation lie in a cylinder. Weaker exponent, nothing on inner spread.
- [2101.04205](https://arxiv.org/abs/2101.04205) (abstract and front matter). Near-ties of the maximum in 1+1, proved.
- **What's left:** the measurement for longest chains in 2+1 and 3+1. We found no earlier example. It checks a known argument. It isn't a find about the exponent.

**Width along the chain**
- [2105.15150](https://arxiv.org/abs/2105.15150), Liu (abstract and introduction). Exact law of the geodesic's position at any point along it, in 1+1. The exact 1+1 profile could be computed from this instead of fitted. Nobody here has done that.
- [2609.39675](https://arxiv.org/abs/2609.39675) (abstract). Proves that a geodesic's steps from its starting point follow a different law from those inside. This supports BUNDLE's reason why p = ξ fails.
- [2311.00360](https://arxiv.org/abs/2311.00360) (search summary only). Wander within distance r of an endpoint is of order r^(2/3).
- We found no published p, and no profile above 1+1.

**Length constant**
- [0810.1768](https://arxiv.org/abs/0810.1768) (opened): m₃ = 2.296(12), and 2.278 earlier. No 3+1 value.
- [1807.08701](https://arxiv.org/abs/1807.08701) (opened): bounds 1.77 to 2.62 from Brightwell and Gregory. Sizes 100 to 1,500, 15 sprinklings each, all below 2.
- [gr-qc/0512073](https://arxiv.org/abs/gr-qc/0512073) (searched for the constant): no value found.
- [2610.03247](https://arxiv.org/abs/2610.03247) (searched): about links, no chain constant. Zenodo 22860946 (text searched): 1+1 only for the chain length.
- We found no published 3+1 value. Bachmat and the Bollobás–Brightwell originals weren't opened.

## Not checked

The 1+1 run at T = 8192, 2+1 at T = 1024, 3+1 at T = 128, and the flat runs themselves: I refitted their output but didn't rerun `chains.cpp`. My profile tests reuse BUNDLE's own binned output and code for the new-seed errors; only the central values come from my own code. This report hasn't been refereed.
