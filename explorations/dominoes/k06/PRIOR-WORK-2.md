# K06: second prior-work search, on the final claims

27 December 2026, by one agent. It covers the claims in [REPORT.md](REPORT.md), which came after the first search ([PRIOR-WORK.md](PRIOR-WORK.md)). Nobody else has checked this page. It is a search, not a referee report: the proofs were not checked.

## Verdict

| Claim in REPORT.md | Status | Closest paper |
|---|---|---|
| A. λ₁ ≥ s_min²/(2σ_max²) as maths | **KNOWN**, a one-line case of a 2002 lemma | math/0208034 |
| A. A full-range test that rules out eternal inflation | **KNOWN** in a slightly different form since 2006. It already gives the report's numbers | gr-qc/0608019 |
| A. The slope form of the rule | **KNOWN** for a constant slope, and approximately for a slowly varying one | 2507.15522, 2610.27319 |
| B. A CMB-compatible, always-sloping potential with a large share of the dark matter as black holes | **KNOWN** | 2612.03968 |
| B. The same, with a rate above 3 shown over the full range | No earlier example found, but it follows quickly from the rows above | None |
| C. A real dip makes inflation eternal | **PARTLY KNOWN**: shown for parabolas and three models, argued in general | 2507.15522 |
| C, Claim 1. λ₁ ≤ π²σ²/(8ℓ²) for any dip shape, any depth | No earlier example found. The constant is already published for the parabola | 2507.15522 |
| C, Claim 2. Curvature bound at every stationary point | No earlier example found in this form. The limits are known | 2507.15522, 1905.05198 |
| Field plus momentum versions | No earlier example found of either bound | 0801.1854, 2101.05741 |

**In short:** we found nobody who has answered the question in arXiv:2507.15522. But the "yes" half is easier than the report suggests. A 2006 test applied to a potential published this month gives it. The "no" half, the bound for any dip shape, is where we add most.

## 1. The non-eternal example (REPORT section B)

**arXiv:2612.03968, "Agentic program search for primordial black hole models in single-field inflation" (2 December 2026).** It reports "dozens of potentials that generate asteroid-mass PBH dark matter" within the Planck and ACT limits on n_s.
- Its section "Enhancement without ultra-slow roll" gives a "smoothed cusp", a single smooth formula. The slope "falls linearly to *a* and then rises linearly again", with *a* > 0.
- Its table lists n_s = 0.976, r = 0.031 and peak power 5.5e-3. The black holes are tuned to 10^−0.5, about 32%, of the dark matter.
- The word "eternal" does not appear.
- **Our quick check (NUMERICAL, slow roll, unrefereed).** We rebuilt it from the printed numbers and got r = 0.033 and peak power 5.6e-3, so the copy looks right. It slopes downhill all the way from the CMB scale to the end. The slope bound gives λ₁ ≥ 70 over that range.
- So a published potential already passes the test. Its authors don't say so.

Others that are close:
- **2209.14183 (Pi and Wang):** two joined slopes, all the dark matter. The authors say it breaks the gamma-ray limit. No mention of eternal inflation.
- **1910.13235 (Motohashi, Mukohyama and Oliosi):** a constant-roll stage joining two slow-roll ones, which "can produce primordial black holes as all dark matter". No mention of eternal inflation. We did not check that it always slopes.
- **2408.12587 (Autieri and Redi):** potentials rebuilt from a chosen spectrum, including slow-roll ones. No mention of eternal inflation.
- **2612.37263 (22 December 2026):** the potential is "smooth and monotonic throughout the inflationary trajectory", but it needs a second field. No mention of eternal inflation.
- **2609.07401 (Drees and Wang), section "Setup":** the nearest published remark. When quantum kicks beat the classical motion, "This would lead to eternal inflation… We find this generically happens for ΔN ≳ 3. However, such a large value of ΔN almost always leads to PBH overproduction anyway." This compares speeds along the classical path. It is not the rate test, and their potential has an exactly flat stretch, which the rate test treats very differently.
- **1905.05198 (Rudelius), section "Inflection Point Inflation":** "Phenomenologically-viable, small-field models of inflection point inflation are not eternal." There the CMB scale sits at the inflection point, and no black holes are made.
- **2507.15522, section "Discussion":** eternal inflation is "often associated with a curvature power spectrum of order unity, and PBH models keep the spectrum lower, typically at ∼10⁻²". They say this "applies in slow-roll inflation" but fails near a minimum or maximum. That is the idea behind section B, in words.
- **2610.27319 (October 2026), section "Conclusions":** still lists "realistic wells for primordial black holes, entered through a phase of ultra-slow roll" as open.

**What the report adds:** an explicit full-range rate, computed two ways, with a proved lower bound, for nine ways of counting black holes, plus the light-hole limits. The potential itself is not the contribution.

## 2. The slope bound (REPORT section A)

**The maths is KNOWN.** Bessa and Montenegro, math/0208034, "Main Lemma": if a vector field X has inf div X > 0 and |X| is bounded, then

λ₁(Ω) ≥ [inf div X / (2 sup|X|)]²

- Take X as the unit vector pointing downhill, and measure divergence with the weight ρ = exp(2∫s dφ/σ²). Then div X = 2s/σ², and the lemma's proof gives λ₁ ≥ s_min²/(2σ²). This translation is ours, for constant σ. The paper has no weight, but its proof carries over.
- They say the idea goes back to Cheung and Leung. math/0308099 extends Barta's theorem the same way, using div X − |X|². That is the report's proof with X = κ. math/0403436 links these bounds to Cheeger's constant.
- Mu-Fa Chen's work (1206.5069, theorem "Criterion and basic estimates") gives two-sided bounds for one-dimensional diffusions. It could be tighter for uneven slopes.

**The use for eternal inflation is KNOWN too.** Helmer and Winitzki, gr-qc/0608019, section "Self-adjoint form of the FP equation", rewrite the volume-weighted equation as a Schrödinger problem with

U = −3H + v²/(4D) + v′/2 + (terms in D′)

- They state: "If U(x) is everywhere positive, then clearly E₀ > 0". In their set-up that means no eternal inflation. They then use the opposite case, to prove k-inflation *is* eternal.
- Per e-fold with constant σ, the test reads: not eternal if s²/(2σ²) + s′/2 > 3 everywhere.
- **Our check on the nine tuned models (NUMERICAL):** the smallest value of s²/(2σ²) + s′/2 is 46.18 for the first row, and matches the slope bound to within 0.1 in all nine. So the 2006 test already settles section B without the new bound.
- arXiv:0801.1854 (Tolley and Wyman), section "Volume Weighting", has the same operator and asks for its "minimum eigenvalue".

**The slope form is KNOWN in special cases.**
- 2507.15522, section "Constant drift": α²/(2σ²) is "the absolute minimum for the lowest eigenvalue" on a constant slope. 1905.05198 and 0802.1067 have the matching condition on V′.
- 2610.27319, section "The stochastic TCC as an inequality", has a tail bound for a varying slope set by the largest power, 𝒫_max. It says a deep tail "is set by the spectral gap of the whole field range", and "𝒫_max must then be taken over that range". Since 1/(2𝒫_max) = s_min²/(2σ²) in slow roll, this is the same rule. But it is derived "at leading order in the slow variation", and its appendix says the far tail is outside that approximation.

**What the report adds:** a short exact proof for this equation with a varying slope and varying σ, and no s′ term. That is useful tidying, not a new method. Two caveats worth quoting are 2111.09332 and 2212.02535. They argue that the deep tail, and so the onset of eternal inflation, may not be calculable with the standard stochastic equation at all.

## 3. Dips (REPORT section C)

**What 2507.15522 already has:**
- Cutting to a smaller window with absorbing ends can only raise the rate. This is the first step of every bound in section C.
- Section "Linear drift": for a parabola, the eternal border crosses zero curvature at φ_b²/σ² = π²/24. That is φ_b = 0.641σ, **the same number as Claim 1**. By our reading, their equation already makes any parabolic *minimum* wider than this eternal, whatever its curvature, though they don't say it in those words.
- Section "Example PBH potentials": rates at the minima are "exponentially small, guaranteeing eternal inflation". The minimum is "likely to inflate eternally, unless the feature's field range becomes very small so that φ_b²/σ² ≲ 1… The authors don't know if such models exist in the literature."
- For a wide maximum, eternal if η_H > −3. 1905.05198 has the slow-roll version, V″/V > −3.

**Others:**
- gr-qc/0608019 uses the same method, trial functions giving an upper bound on the lowest eigenvalue. So the *method* of Claims 1 and 2 is KNOWN here.
- 2610.27319, section "Outlook: Rough Slopes and Several Fields", says uphill stretches "trap worldlines" and that a trap of depth h empties "at a rate of order e^−h". It calls this heuristic. It has no width limit and no black hole model.
- 0812.2246 works out how a reflecting wall shifts the eternal border on a constant slope.
- 2512.04986 says patches caught on its plateau inflate eternally, with no rate.

**What the report adds:**
- Claim 1 replaces the parabola by any shape that falls, dips and rises, at any depth, with a fixed constant. It turns "likely" into a bound.
- Claim 2 gives a numerical curvature limit at every stationary point.
- The worked loophole, a dip under one kick wide, is an example of the kind the authors said they didn't know.

We found no paper saying that every black hole model with a dip is eternal, and none showing a counter-example.

## 4. Field and momentum

- **0801.1854 (Tolley and Wyman)**, section "Condition for Classicality versus Eternal Inflation": a phase-space Fokker–Planck equation and a local test, kicks against damping. No bound on the rate over a range.
- **1905.03543 (Saitou)** gets a similar local test and says it agrees with the phase-space result.
- **2101.05741 (Pattison and others):** exact phase-space rates for a flat well. The lowest does not depend on the entry speed. It also notes that x − y is constant without noise. That is the report's Z = φ + π/3, so **the variable is KNOWN**.
- **1910.08487 (Prokopec and Rigopoulos):** on an endless flat potential, slow entry leads to eternal inflation and fast entry does not. This looks at odds with "the entry speed drops out", but there the slope is zero, so the slope bound says nothing.
- **2507.15522** says its constant-roll method fails for η_V > 3/4, where field and momentum are both needed.
- Maths work on kinetic (underdamped) diffusions turned up convergence rates, not a bound like this for an exit problem. That was one web search, so it counts for little.

We found no earlier example of the momentum version of A, or of Claim 3.

## 5. What to change in REPORT.md

1. Credit math/0208034 and gr-qc/0608019 in section A. Say the bound is a known kind of result, and that the 2006 test gives the same answer for the example.
2. Cite 2612.03968 in section B, and say that published always-sloping potentials exist. Better still, run the full-range rate on its cusp model. A model we didn't build is stronger evidence than our own.
3. In section C, say that 0.641σ is the source's own number for a parabola, and that Claim 1 extends it to other shapes.
4. Quote 2111.09332 and 2212.02535 under "What isn't shown".
5. Don't describe A or B as new. For Claims 1 to 3, write "we found no earlier example" and point here.

## 6. What was searched, 27 December 2026

- **INSPIRE, citations.** Every paper citing 2507.15522 (13), 2606.30087 (5), 2606.00176 (3), 2606.09690 (2), 2610.27319 (0) and 2512.04986 (16): titles read. The same for 1905.05198 (101), 0802.1067 (118), 0812.2246 (55) and 2402.08642 (51). For 1707.00537, 1912.05399, 2101.05741, 1506.04732, 1601.08140, gr-qc/0608019, gr-qc/0111048, 2209.14183 and 0805.2154 (721 papers between them), we read only titles from May 2026 on, or with words such as eternal, eigenvalue, spectral, bound or trap.
- **INSPIRE, full text.** About 25 searches joining eternal inflation with black holes, inflection points, non-eternal, spectral gap, lowest eigenvalue, variational, phase space, monotonic, local minimum and similar.
- **A trap for the next agent:** `refersto:arxiv:…` fails silently on INSPIRE and returns 25,505 unrelated papers. Use `refersto:recid:…`, and check the total against the citation count.
- **arXiv:** about 20 abstract searches, including everything since September 2026 with "eternal inflation" in the abstract, and since October with "stochastic inflation".
- **Zenodo:** eight searches, nothing relevant. **GitHub:** five searches. PyFPT and numinflationpbh turned up; from their descriptions, neither tests this.
- **Web:** seven searches, two of them in depth. No reply to 2507.15522 found.
- **Opened:** about 80 papers, as TeX. Most were searched for key words and read around the hits, not read in full.

**Not covered**
- Silva Dias (DOI 10.65932/car-2026-1-1) was not reopened. REPORT.md covers it.
- The books and older papers on Barta, Cheeger, Muckenhoupt and Bakry–Émery were not opened. The maths sources above are enough to show the bound is known, but may not be the earliest.
- We found no maths source for Claim 1's comparison, but did not search widely. A referee should ask whether it is a textbook fact about weights with a single peak.
- Of the "dozens" of potentials in 2612.03968, only the cusp was tested.
