# Has anyone already built a wave rule that works on curved webs?

*Full search by a separate AI agent, 28 December 2026. It covers the claims in [the build report](build/REPORT.md) and [the proofs](build/PROOF.md). It didn't check the maths: that's another agent's job. No specialist has read this.*

## Verdict

**We found no earlier rule that gives waves on a causal set the right strength in a curved spacetime. So test W5 stands. But most of the parts are already published, and the report should say so.**

| Claim | Verdict | Who has what | What's left |
| --- | --- | --- | --- |
| **(a) The rule** (G4) | **PARTLY** | The kind of weight is Cleary's (16 December 2026), used in the wave operator. A response weight that uses more than the interval count is in X, Dowker and Surya (2017), for flat 2+1D | Using such weights to repair the strength of a response. No earlier example found |
| **(b) No fixed interval rule is exact everywhere** (Theorem A) | **PARTLY** | Hamilton rules out weights that only count points. Fathi uses the same mechanism, a change too close to the tip for finitely many points to notice, for a different question | The statement for all interval rules, about a response. No earlier example found |
| **(c) Chain counts fix the focusing factor** (Lemma 2, Theorem B) | **PARTLY** | The chain formula for every length is Pellegrin's, for a class of empty plane waves. That *all* finite orders fix the geometry is Braun's theorem. The method of Theorem B is standard in the theory of large graphs | That chain fractions *alone* fix it, for any ray. No earlier example found |
| **(d) The scatter** (Theorem C) | **PARTLY** | For plain links in flat space, the density^(-1/4) law follows from published formulas | The bound for order-dependent weights, and the measured cost. No earlier example found |
| **(e) Reading curvature from order inside an interval** | **KNOWN** as an idea | Myrheim, Meyer, Roy, Sinha and Surya, and at least five 2026 preprints | The particular set of patterns q_jk, and using them to read focusing along a ray. No earlier example found |

"No earlier example found" means exactly that. What we searched, and what we couldn't open, is at the end.

**Most of the closest work is from the last five months, is on Zenodo, and isn't refereed.** This is a crowded corner. Search again before anything is published.

## The finds that matter most

### 1. Cleary has the same ingredient. KNOWN

[Zenodo 25296412](https://zenodo.org/records/25296412), 16 December 2026, 6 pages. Read in full.

- **Definition 1** weights a pair by a function of n times *r/(n choose 2) - 1/10*. Here r is the number of related pairs in the interval, and 1/10 is the flat value.
- That is our q_10 - 1, up to a factor of 10: an unbiased pair ratio, minus its flat value, times a function of n. Our "two-term" rule is built from it. G4 adds three more patterns of the same kind.
- He says why it matters: *w_Z* "depends on r as well as n", so it isn't in the "cardinality-only family". On earlier work: "In these constructions the weight depends only on the cardinality of the interval".
- **He uses it for something else.** He adds it to the causal set wave operator to change its curvature coupling, worked out on de Sitter space. There's no response function, no strength and no expanding universe in general. His treatment of the region near the light cone rests on a rule he says he hasn't proved.
- **His references don't have the idea for a response either.** We went through them.

**Fix for the report:** it says "the same kind of ingredient" and "abstract read". It should say that the unbiased, order-dependent weight is his, and that ours is an application and extension of it.

### 2. Braun and Madsen already recover the geometry from order and number

- **Braun**, [2507.01907](https://arxiv.org/abs/2507.01907), Theorem 1.4. Two spacetimes of the same finite volume, under two causality conditions, are "smoothly isometric if and only if for every k" the random orders of k points have the same distribution. This is the proved form of the sketch by Bombelli that our report cites. **Cite Braun as well.** We haven't checked that a thin interval meets his conditions.
- **Madsen**, [2610.36695](https://arxiv.org/abs/2610.36695), 27 October 2026: "with dimension and sampling density specified, we construct approximate normal coordinates, estimate parallel transport, and recover the full Riemann tensor from causal order and element counts". Theorem 4.9 gives an error that falls as density grows.

**What this does to us.** If you can recover all the curvature, you can work out the focusing along any ray. So it's no surprise that *some* rule using the whole web can be as good as you like. That step is our inference, not Madsen's: the paper has no waves in it. What G4 adds is that one fixed, simple weight does most of the job **using only the points between x and y**. That should be the claim. "The web contains the missing information" shouldn't.

### 3. Pellegrin has the chain formula. KNOWN

[Zenodo 23425395](https://zenodo.org/records/23425395), 16 October 2026. Main text read.

- **Proposition 3.1, eq. (3.10)** gives the average count of chains of *every* length in a thin interval, as an integral of a product of focusing factors along the ray. It covers empty plane waves with fixed polarisation. Our Lemma 1 is the same integral for any ray.
- **Eq. (2.8)** has the unbiased ratios 10 C_2/(N choose 2) and 350 C_3/(N choose 3).
- **Section 8.2** suggests C_3 = sum of n_i^- n_i^+, points below times points above, "once the ancestor and descendant counts are available". That is the raw form of our q_11.
- **Section 8.3** asks "how much waveform information the complete quadratic chain hierarchy retains". Lemma 2 gives part of an answer to a related question: the full chain fractions fix the focusing factor at the far end. He doesn't show that.

[Zenodo 22051160](https://zenodo.org/records/22051160), 22 August 2026, read: chain counts in empty plane waves, corrected and simulated. It uses ratios of averages. There's no response and no weighting by points above and below.

### 4. Fathi has the mechanism behind Theorem A

[Zenodo 23678840](https://zenodo.org/records/23678840), version 3, 26 October 2026. Relevant sections read.

- **Theorem 4.2:** in an expanding universe, the order statistics around two points fix the expansion history, apart from one mirrored pair of cases.
- **Theorem 8.2:** squeeze a change into the tip of an interval, and n points can hardly see it. So no estimator learns the history faster than n^(-1/5). "Taking the causal order or its deck cannot increase this distance."
- Theorem A uses the same argument: a change squeezed into a small part of the ray moves the odds too little. The general tool, comparing two cases that finite data can't tell apart, is a textbook method in statistics.
- **What's left:** he bounds how fast you can *learn* a history. We say no fixed weight gives the right *response*. The text has no propagator and no focusing factor.

### 5. Theorem B's method is standard elsewhere

- **Borgs, Chayes, Lovász, Sós and Vesztergombi**, [math/0702004](https://arxiv.org/abs/math/0702004), Theorem 6.1. For graphs, a quantity can be estimated to within any chosen error from a random sample of fixed size exactly when it's continuous in the right sense.
- **Janson**, [0902.0306](https://arxiv.org/abs/0902.0306), section 1. The same framework for partial orders: the limits form a compact space, and small patterns fix each limit.
- So "a continuous feature of an interval can be read to within any error by a fixed finite pattern count" is what a specialist would expect. Our part is Lemma 2: showing that chains alone are enough. **The report should credit this.**

### 6. X, Dowker and Surya: the closest response rule, and the clearest request

[1701.07212](https://arxiv.org/abs/1701.07212), 2017. Read.

- **Section 4, eqs. (88) to (93):** in flat 2+1D, a pair is weighted by one over the length of its longest chain. So **a response weight that uses more than the interval count has been in print since 2017.** It's for flat space and was tested by simulation.
- **Section 3.2.1**, on small curved regions: "Even this simplified expression is formidable to mimic in the causal set since not only does it require the discrete scalar curvature [12] but also the components of the Ricci curvature for which no expression is known."
- That sets the target. G4 reaches it on average, to second order in curvature, if its proof holds.

### 7. Hamilton has the mismatch and half of the no-go. KNOWN

[Zenodo 23851814](https://zenodo.org/records/23851814), 1 November 2026. Section 8 read.

- "Every interval-size kernel has the same light-cone weight", while the true response "carries the square root of the van Vleck determinant instead". And: "No reweighting of the layers can repair the mismatch, because all of them share the factor c^(-1/2)."
- **On whether he saw the repair coming:** his line about "chains or ladders" is about estimating curvature (R_kk or the Weyl tensor), not about fixing the response. The report already says it was for a different purpose. That's fair.
- His later paper, [24991163](https://zenodo.org/records/24991163) (10 December 2026), reads light directions and tides from overlaps. It has no response rule.

## The rest, claim by claim

### (a) Responses on curved webs

| Source | What it has | Why it isn't this |
| --- | --- | --- |
| Johnston's thesis, [1010.5514](https://arxiv.org/abs/1010.5514), section 3.13 | "It remains possible that without changing the hop and stop amplitudes the model could correctly reproduce the curvature dependence" | An open question. Hamilton's result says no for the strength on the light cone |
| X's thesis, [2105.07241](https://arxiv.org/abs/2105.07241), section 2.4 | The 2017 results, and a request for expanding universes | No rule for them |
| Shuman, [2307.08864](https://arxiv.org/abs/2307.08864) | A family of path weights that match the flat response | Flat only |
| Kastrati and Hinrichsen, [2604.24812](https://arxiv.org/abs/2604.24812); Kastrati, [2608.18753](https://arxiv.org/abs/2608.18753), [2610.26221](https://arxiv.org/abs/2610.26221), [2504.12919](https://arxiv.org/abs/2504.12919) | Link responses in 1+1D and 2+1D with constant curvature | Constant curvature, fewer dimensions |
| Sverdlov, [1805.11420](https://arxiv.org/abs/1805.11420) | A local scalar field without the usual operator | No strength on the light cone |
| Boguñá and Krioukov, [2506.18745](https://arxiv.org/abs/2506.18745) | A local wave operator | An operator tested in flat space, not a response rule |
| Dowker and Glaser, [1305.2588](https://arxiv.org/abs/1305.2588); Aslanbeigi, Saravani and Sorkin, [1403.1622](https://arxiv.org/abs/1403.1622); Belenchia, Benincasa and Dowker, [1510.04656](https://arxiv.org/abs/1510.04656) | Wave operators, right on average in curved space | Inverting one is the known other route. The report covers it |

### (c) Chains and moments

- **Ash and McDonald**, [gr-qc/0209020](https://arxiv.org/abs/gr-qc/0209020), has "moment problems" in its title, but it's about growth models. Not relevant.
- **Ma**, [Zenodo 24688445](https://zenodo.org/records/24688445), 30 November 2026, abstract read: chain fractions of all lengths pick out the dimension and the round light cone among flat cones. The same spirit, but no curvature.
- **In expanding universes, Lemma 2 is the equation of a vibrating string with uneven weight.** The behaviour it needs is the standard Liouville-Green approximation ([DLMF section 2.7(iii)](https://dlmf.nist.gov/2.7#iii)). So specialists would call that part a textbook step. The link to chain counts is the content.

### (d) Scatter

- **Dowker, Henson and Sorkin**, [1009.3058](https://arxiv.org/abs/1009.3058), eq. (63), bound the variance of a detector signal made of links in flat space: at most a constant times the mean. They put the scatter at "about one part in 10^12" for a real source.
- **Tsilioukas and others**, [2612.35925](https://arxiv.org/abs/2612.35925), 21 December 2026, eqs. (25) and (26). For links in flat space, far from the source, the link count behaves like independent counts. Its mean grows as the square root of density, so **the relative scatter falls as density^(-1/4). That's our power for plain links.** Averaged over time, the distance drops out.
- **Johnston**, [1411.2614](https://arxiv.org/abs/1411.2614), section 6: how the variance behaves at high density "is a difficult question to address analytically".
- **X, Dowker and Surya**, discussion: "we have not analysed the fluctuations".
- We found nobody who bounds the scatter of an order-weighted response.

### (e) Curvature from order

- **Roy, Sinha and Surya**, [1212.0631](https://arxiv.org/abs/1212.0631): eqs. (46) and (50) read curvature from chain counts, and eq. (53) gives the shift in the ratio C_2/C_1^2.
- **Alfyorov and Shnyukov**, [Zenodo 19364212](https://zenodo.org/records/19364212), April 2026: a score from the number of paths below times the number above each point. Close in form to our q_jk, but used for vacuum curvature.
- **Pellegrin**, [25229321](https://zenodo.org/records/25229321) and [21866911](https://zenodo.org/records/21866911): chain contrasts that separate kinds of curvature.
- **Ghosh**, [21931074](https://zenodo.org/records/21931074): what chain counts can't tell apart, and how much data the rest needs.
- **van den Berg**, [24733771](https://zenodo.org/records/24733771): blind tests of chain estimators. The abstract calls the test in an expanding universe "undecided".

## Who'd use it

**A few causal set theorists. We found nobody outside that field.**

| # | Who | The need, in their words | Would they do something different? |
| --- | --- | --- | --- |
| 1 | **People building fields on causal sets.** Surya's review, [1903.11544](https://arxiv.org/abs/1903.11544), section 5.1 | "It would be useful to extend this construction to other conformally flat spacetimes of cosmological relevance like the flat FRW spacetimes." X's thesis agrees: "It will be important to identify correct Green functions for astrophysically important spacetimes like FLRW and black hole spacetimes" | **Yes. The strongest case.** They'd stop using links in expanding universes, or use G4 and pay in noise. Black holes stay open where light rays cross |
| 2 | **People computing the Sorkin-Johnston vacuum and its entropy.** Yazdi's review, [2311.14881](https://arxiv.org/abs/2311.14881) | On expanding universes, where the state has been worked out only in the continuum: "It would be interesting to explore the phenomenological consequences of these findings regarding the SJ state" | **Maybe.** That state starts from the response, so a causal set version needs the right one. Nobody has checked that it survives G4's negative weights or its noise. In de Sitter space links already work, so nothing changes there |
| 3 | **Pellegrin, and others asking what chain counts remember** | Section 8.3: "how much waveform information the complete quadratic chain hierarchy retains" | **A little.** Lemma 2 answers a neighbouring question. Useful to perhaps three or four authors |

**Checked and dropped:**

- **Light and gravitational waves from far away.** Dowker, Henson and Sorkin claim that phase is "faithfully recorded at all astrophysical and cosmological distances", from a sum in flat space. Tsilioukas and others also use flat-space links. G4 would close that gap in the argument, but their answers wouldn't change: the scatter is far too small to see, even at 20 times the size.
- **Swerves and the ever-changing dark energy models.** They don't use this response.
- **Random geometric graphs and discrete lensing.** Our searches found no paper that needs this.
- **Vacuum curvature sensors** (Ibrahim and Bombelli, [2611.09056](https://arxiv.org/abs/2611.09056)). They want the curvature itself, not a response.

## What the report should change

1. **Cleary:** credit the unbiased order-dependent weight to him, not just "the same kind of ingredient".
2. **X, Dowker and Surya:** credit the 2017 longest-chain weight. Any claim to the general idea of an "order-weighted response" has to go. The report names an earlier paper with one as something that would change our mind. **This is one, for flat 2+1D.** The claim that survives is about repairing the strength in curved space.
3. **Braun**, next to Bombelli. **Madsen**, wherever the report suggests that the web holding this information is a finding.
4. **Fathi** for the mechanism in Theorem A. **Borgs and others, and Janson,** for the method of Theorem B.
5. **Pellegrin's section 8.2** for points below times points above.
6. **Scatter:** say that the density^(-1/4) law for plain links in flat space follows from published work.

## What we searched

All on 28 December 2026.

| Where | How much |
| --- | --- |
| arXiv | 40 queries: causal sets with van Vleck, focusing, amplitude, Volterra, moments, chains, lensing, FRW, random graphs and poset limits |
| INSPIRE | 20 full-text queries, and the full citing lists of twelve papers: 0806.3083, 0909.0944, 1009.3058, 1212.0631, 1305.2588, 1403.1622, 1411.2614, 1510.04656, 1701.07212, 2506.18745, 2604.24812 and 2608.18753. We read the titles and opened the likely ones |
| Zenodo | About 44 queries |
| OpenAlex | 12 queries |
| GitHub | 6 repository searches. Nothing on responses in curved space |
| Theses | Johnston and X, for the relevant sections |

- **"Causal set" with "van Vleck"** gave nothing in arXiv abstracts or on Zenodo by that search. INSPIRE's full-text search gave 12 papers. None looked like a response rule by title, and we opened only some of them.
- **All eight arXiv numbers we were given are correct.** We opened each one and checked its title and authors.

**What we couldn't check:**

- **Bai, [Zenodo 22810458](https://zenodo.org/records/22810458), "Mean-Preserving Thinning and Response Information in Causal Sets", September 2026. The files are locked.** Its summary mentions "retarded scalar propagation on causal sets" and "controlled stochastic response formulas". **It could bear on (d), and we can't rule it out.** Check it again before publishing.
- Pellegrin mentions a companion paper on exact chain counts in symmetric vacuum plane waves. We couldn't find it.
- Ma, Zenodo 25704177 (28 December 2026, a causal set version of Green's theorem), and Henry, 25425294 and 25467643 (rebuilding curvature in 4D): seen by title only.
- We didn't do a systematic search in languages other than English, or of journals that aren't on these sites.
