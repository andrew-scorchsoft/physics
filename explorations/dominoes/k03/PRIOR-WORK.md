# K03: what is already known about how longest chains vary and spread

Search done 27 December 2026 by one AI agent. No specialist has checked it. No simulations were run for this file.

**Notation.** D is the spacetime dimension (3 means "2+1", 4 means "3+1"). N is the expected number of points in the interval. H is its proper time. L is the longest chain. Papers clash on symbols, so here:

- β is the length exponent: spread of L ∝ H^β, which is N^(β/D).
- α is the roughness exponent, with α + z = 2 and β = α/z (KPZ, the standard surface-growth class).
- ξ = 1/z is the width exponent: width of the bundle ∝ H^ξ.

## Verdict

| Question | State | Why |
|---|---|---|
| Q0058, link to surface growth | **KNOWN** | Prähofer's 2003 thesis, section 7.1, sets up exactly our model and says the height is the longest chain. Bachmat (2007) carried it into causal sets. |
| Q0058, exponent in 2+1 | **Partly known (numerical)** | β = 0.240(1) and 0.2408(12) were measured in 2003 for the same model with square and triangular cones. We found no measurement for the round light cone. |
| Q0058, exponent in 3+1 | **Partly known (numerical), and the old number looks wrong** | 0.1665(20) for the cube-shaped cone, times up to 100 only. Modern KPZ value: 0.1845(4). |
| Q0058, proof | **OPEN** | Only an upper bound, spread ≤ O(N^(1/2D)). |
| Q0061, width growth | **Partly known** | 2611.09056 measured it to about a million points and named the KPZ link. Its error bars miss the KPZ values, even in 1+1. |
| Q0061, shape at large size | **OPEN** | Nothing found beyond the one 60-link picture in 2611.09056. |

**This isn't a discovery waiting to be made.** The expected exponents are twenty-year-old numbers. Our repo's note that no length exponent had been measured above one space dimension is wrong for the wider model, and Q0058 and K03 should say so.

## 1. The four source papers (TeX opened)

**2611.09056** (November 2026), section "Discrete geodesics and the thickness of their tubes".
- *Definition.* Take every element on any longest chain between s and t, leaving out s and t. Find the mean radial coordinate, over all of them or over the middle third by time. Average over sprinklings. That is ⟨δ⟩.
- *Fit.* ⟨δ⟩/H = A N^(−b), so ⟨δ⟩ ∝ H^(1−Db). They call b "β_d".

| D | b, middle third (95% interval) | b, all (95% interval) | A, middle / all | ξ = 1 − Db, middle third | b expected from KPZ |
|---|---|---|---|---|---|
| 2 | 0.149 [0.137, 0.161] | 0.152 [0.144, 0.162] | 0.170 / 0.136 | 0.70 | 1/6 = 0.1667 (exact) |
| 3 | 0.143 [0.130, 0.159] | 0.146 [0.136, 0.157] | 0.306 / 0.254 | 0.57 | 0.1267 |
| 4 | 0.111 [0.105, 0.118] | 0.119 [0.114, 0.124] | 0.321 / 0.287 | 0.56 | 0.102 to 0.103 |

- *Size.* About 100 sprinklings a point, N up to about 10^6, chains up to about 80 links in D = 4.
- *Question.* "The question of whether this result holds for large intervals is still open". "This result" is the ellipsoid-like shape in the t–r plane, shown for 22 sprinklings with N = 592k and 60 links.
- *KPZ.* It credits David Meyer for the D = 2 link, says higher D "strongly suggests" KPZ in D−1 dimensions, and says the exponents "seem to match our results". The last two columns are our arithmetic. **All six intervals miss the KPZ value, including D = 2, where 2/3 is known.** So the runs are too small, or the errors leave out finite-size drift.

**2401.17376.** Here d is the number of space dimensions. Error in proper time ∝ ρ^((β_d−1)/(d+1)). "The exact values of the exponents β_d are only known for d=1, β_1=1/3, whereas for higher dimensions take the approximate values β_2≈1/4, β_3≈1/6 and β_d≈0 for d≥4." It cites Bachmat and measures none of these itself. A footnote says its simulations suggest the length constant α_d is the same (1/√2) in every dimension.

**1510.05612** (Brightwell and Luczak), section on height. Asks for "tight bounds, upper and lower, on the variance of H_X(n)". Talagrand's inequality gives a spread of at most order N^(1/2D). It cites Bachmat for a possible N^(1/24) in D = 4, which is β = 1/6.

**2607.05840.** No measurement. Uses a Bollobás–Brightwell bound: relative error O(N^(−1/2D) log^(3/2) N). It argues in a few lines that the proof carries over from the cube order to the light-cone order.

## 2. The key earlier work

**M. Prähofer, "Stochastic surface growth", thesis, Munich 2003, chapter 7** ([PDF](https://edoc.ub.uni-muenchen.de/1381/1/praehofer_michael.pdf), opened).
- *Section 7.1, "The isotropic PNG droplet".* Islands nucleate at rate one and spread as balls at speed one. The order is |x−x'| ≤ t−t' and the height is the longest directed path. That is the longest chain in a Minkowski sprinkling, in any dimension. It also notes the Lorentz symmetry: h(x,t) depends only on √(t²−x²), so the droplet is a hyperboloid.
- It shows a small picture of the round droplet in 2+1. **It gives no exponent for the round cone.**
- *Section 7.3, cube-shaped islands, flat start.* Times up to 100; substrate side 1280 (2+1) and 128 (3+1).
- *Section 7.4, triangular islands, droplet start, 2+1.* This is the longest chain in the cube order [0,1]^3. Side up to 1200, s up to 1024, so about 10^9 points and chains of about 2,400. Nearly a year of workstation time.

| Case | β | Skewness | Kurtosis | Speed v |
|---|---|---|---|---|
| 2+1 flat, cube | 0.240(1) | 0.40(3) | 0.32(5) in the table, 0.30(5) in the text | 1.567(1) |
| 3+1 flat, cube | 0.1665(20) | 0.41(7) | 0.15(40) in the table, 0.30(15) in the text | 1.646(3) |
| 2+1 droplet, triangle | 0.2408(12) | 0.323(5) | 0.21(4) | 2.3640(3) |

- The thesis itself says its 3+1 value "differs considerably" from others' 0.180(5) and 0.185(1). In 3+1 the variance is below one, so the height sits on two or three integers. **Runs with chains of only about 165 gave a wrong-looking exponent with a small error bar. Ours could do the same.**

**E. Bachmat, "Discrete spacetime and its applications"** ([gr-qc/0702140](https://arxiv.org/abs/gr-qc/0702140), TeX opened). Says outright that PNG "can be described in terms of a discrete spacetime", and quotes the thesis for β_2 = 0.24 and β_3 = 0.165. His 1/4 and 1/6 are Lässig's theory values, not measurements. He notes that the thesis excludes 1/4. So the 1/4, 1/6 and N^(1/24) in the causal set papers trace back to here. Neither 1/4 nor 1/6 survives current KPZ numbers.

**Others opened**
- [0810.1768](https://arxiv.org/abs/0810.1768) (Rideout and Wallden): longest chains in D = 3 up to N = 2^18. Mean only, no variance exponent.
- [1807.08701](https://arxiv.org/abs/1807.08701): L/N^(1/D) for D = 2 to 5, N up to 1,500, 15 runs each. Mean only.
- [gr-qc/0512073](https://arxiv.org/abs/gr-qc/0512073) (Ilie, Thompson, Reid): longest paths approach the geodesic. No width exponent quoted in the parts read.
- [math/0211066](https://arxiv.org/abs/math/0211066) (Seppäläinen): many-dimensional Hammersley process and random-order height. Law of large numbers, no fluctuation exponent above one dimension found.

## 3. Numbers to compare with

**Exponents**

| | α | β | ξ = 1/z |
|---|---|---|---|
| 1+1, exact | 1/2 | 1/3 | 2/3 |
| 2+1 | 0.3869(4) ([1611.08445](https://arxiv.org/abs/1611.08445)) | 0.2414(2) (quoted in [2212.03847](https://arxiv.org/abs/2212.03847)); 0.241(1) ([1605.02620](https://arxiv.org/abs/1605.02620)) | 0.620 |
| 3+1 | 0.3135(15) ([cond-mat/0005105](https://arxiv.org/abs/cond-mat/0005105)) | 0.1845(4) (Halpin-Healy 2025, [abstract](https://doi.org/10.1103/PhysRevE.111.014147) only; quoted in [2607.28106](https://arxiv.org/abs/2607.28106)) | 0.588(1) from β/α, 0.593 from α alone |

- In terms of N, the spread should grow as about N^0.080 in 2+1 and N^0.046 in 3+1.
- α = 0.3869 alone gives β = 0.2398, slightly below 0.2414. In 3+1 it's 0.1859 against 0.1845. Treat these gaps as the real uncertainty.
- Guess formulas: β = 7/(8d+13), so 0.2414 and 0.1892 (2212.03847); 1/4 and 1/6 (Lässig).
- A November 2026 review, [2611.26166](https://arxiv.org/abs/2611.26166), says not one exponent is known exactly above one dimension. Its own bounds, 1/(d+1) ≤ α ≤ 1/d, are argued, not proved.

**Distribution shape.** Chains between two fixed points are the *droplet* (point-to-point) case. Don't compare them with flat values.

| | Mean ⟨χ⟩ | Variance | Skewness | Kurtosis | Source |
|---|---|---|---|---|---|
| 1+1 droplet | −1.771 | 0.813 | 0.224 | 0.093 | thesis, table 7.2 |
| 2+1 droplet | −2.32(6) | 0.335(15) | 0.329(10) | 0.211(6) | [2305.01062](https://arxiv.org/abs/2305.01062), table I |
| 2+1 flat | −0.75(5) | 0.234(15) | 0.424(6) | 0.345(8) | same |
| 3+1 flat | – | – | 0.508 / 0.53 | 0.509 / 0.50 to 0.52 | [1505.01910](https://arxiv.org/abs/1505.01910) / [1405.0974](https://arxiv.org/abs/1405.0974) |
| 3+1 droplet | – | – | none found | none found | – |

- Other 2+1 droplet values agree: 0.328 and 0.214 (1505.01910); 0.328 to 0.336 and 0.206 to 0.21 ([1409.2036](https://arxiv.org/abs/1409.2036)); 0.32 to 0.34 and 0.20 to 0.22 ([1302.3750](https://arxiv.org/abs/1302.3750)).
- Mean and variance depend on a model-specific scale. Only skewness, kurtosis and mean²/variance compare directly. The thesis scales its variance (0.475) differently.

**Proved**
- 1+1: everything needed (Baik–Deift–Johansson for length, exponent 2/3 for width, as cited in the papers above).
- Above 1+1, light cone: spread ≤ O(N^(1/2D)), so β ≤ 1/2. The chain stays within any fixed fraction of H from the geodesic (theorem quoted by Bachmat).
- Lattice last-passage percolation, every dimension: variance O(n/log n) ([0909.1352](https://arxiv.org/abs/0909.1352), theorem 1.3, Gaussian weights). We found no version for the light cone.
- We found no proof that β > 0 above 1+1.

## 4. The length constant m_D (L ≈ m_D N^(1/D))

| | Value | Source |
|---|---|---|
| D = 2 | 2, exact | |
| D = 3, proved | 1.778 < m < 2.614 | formula in 1510.05612, our arithmetic |
| D = 3, numerical | 2.296 ± 0.012 (fit error only), earlier 2.278 | 0810.1768 |
| D = 4, proved | 1.8554 < m < 2.5297 | 1510.05612 |
| D = 4, numerical | none found | |
| Cube order [0,1]^3, a *different* constant | 2.3640(3) | thesis; it also quotes 2.363 to 2.366 from Breimer et al. 2001 |

- **The D = 3 number is probably too high.** Its fit let the correction fall as N^(−0.173), while KPZ expects about N^(−0.253). Redrawing their fitted curve between N = 2^12 and 2^18 with the KPZ power gives about 2.24. That's a rough estimate of ours, not a measurement.
- If 2401.17376's footnote were right (the same α in every dimension), then m_3 = 2.211 and m_4 = 2.351. That is a clean thing to test.

## 5. What a large new simulation would add

1. **The round light cone itself.** A direct β for the causal set case, not borrowed from square or triangular cones. In 2+1 it should be 0.241. To beat 2003 it needs chains longer than about 2,400, or many more samples. Finding 0.24 confirms universality; it isn't news.
2. **3+1 is the better target.** It could replace the 1/6 that causal set papers repeat, and give skewness and kurtosis for the 3+1 droplet, for which we found no published value.
3. **The bundle width.** Do the exponents drift from 0.57 and 0.56 towards 0.62 and 0.59? Use the 2611.09056 definitions, and test in 1+1 first, where the answer must be 2/3.
4. **The shape.** An ellipsoid narrows near its tip as s^(1/2). KPZ scaling suggests s^ξ, so about s^0.62 and s^0.59. This is our expectation, not a published or checked result.
5. **m_3 and m_4**, with the KPZ correction built into the fit.

**Would kill the job:** if the local exponent is still drifting at the largest size in 3+1, the run doesn't settle Q0058. Report local exponents against size, not one fit.

## What was searched, and what wasn't opened

- *Searched:* INSPIRE full text (causal set with KPZ, polynuclear growth, last passage percolation, directed polymer, Tracy–Widom; longest chain), arXiv, OpenAlex, Zenodo, GitHub and the web. Also papers citing the thesis, Bachmat, 1302.3750 and 1505.01910. Terms included Lorentzian percolation, box orders, random partial orders, Hammersley process, longest increasing subsequence and polynuclear growth in higher dimensions. Several arXiv and Zenodo searches returned little or only noise, so a missed paper is possible.
- *Couldn't open:* Breimer et al. 2001 (both hosts failed); Bollobás–Brightwell's originals; Halpin-Healy 2012 and 2013; the full text of Halpin-Healy 2025. Their numbers above come through papers we did open, or the abstract.
- *Not checked:* Seppäläinen's stick and sandpile models beyond math/0211066, and the 2018 to 2021 directed-polymer papers above 3+1.

**Added later the same day.** [The referee](REFEREE.md) points out that the source's question about "large intervals" may be about how the thickness grows, not the shape. It also found that the source's D = 4 figure stops near N = 210,000, and that the argument for the bundle's inner spread is known droplet theory ([cond-mat/0602200](https://arxiv.org/abs/cond-mat/0602200)).
