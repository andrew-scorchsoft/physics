# Has anyone already found a wave rule for a random web whose mass changes from place to place?

*Full search by a separate AI agent, 28 December 2026. No specialist has checked it. "Opened" means we downloaded the text, searched it, and read the passages quoted here. We didn't read every paper in full.*

## Verdict

**We found no published rule, and no published no-go.** Nobody we found sets the three requirements together: only the order and the labels, the right average for a changing mass, and noise that doesn't grow exponentially. **K3 (already known) doesn't kill the question.** But several parts are known and need credit.

| Candidate finding | Verdict | Why |
| --- | --- | --- |
| **(i)** An order-and-labels rule that is exactly right on average for every background, and quiet when the mass is uniform | **No earlier example found on a random web. The idea behind it is KNOWN** | Computer graphics has the one-dimensional version, for light crossing fog. Its rules are right on average for every fog, and have zero scatter when the fog is even |
| **(ii)** A rule that rebuilds the coordinates, then solves the wave equation | **PARTLY KNOWN. Don't present it as a surprise** | Rebuilding coordinates is published several times. Pellegrin (September 2026) feeds rebuilt coordinates into a massive wave rule, for one fixed mass in two dimensions |
| **(iii)** A no-go for rules that are exactly right on every background | **No earlier example found** | The closest no-gos are about other things: positive estimators, learning a history, and wave operators |

**Three published results do use the noisy method with a mass that varies:** Carone and Donald (2023), Šikula (2026), and the general interacting-field papers. All of them add the mass step by step. None studies how the noise grows.

## The ten closest sources

| # | Source | What it has | What it doesn't have |
| --- | --- | --- | --- |
| 1 | **Šikula**, [zenodo.24427611](https://zenodo.org/records/24427611), 21 Nov 2026, not refereed, section 25 | Waves on one web with a field-dependent force, in 1+1, 2+1 and 3+1 dimensions. A lump of field (a kink) holds together and moves correctly | Any growth law. The mass goes in step by step |
| 2 | **Carone and Donald**, [2310.04319](https://arxiv.org/abs/2310.04319), section III | Two kinds of point on one web, with different weights. The average effect is a shift in the mass | A mass that varies smoothly or at a boundary. Any study of noise |
| 3 | **Hawkins, Rejzner and Zalel**, [2611.38386](https://arxiv.org/abs/2611.38386), and **Albertini and others**, [2402.08555](https://arxiv.org/abs/2402.08555), section 5 | A general quantum theory where the strength of the interaction can differ at every point | Averages over webs, or noise |
| 4 | **Kettunen, d'Eon, Pantaleoni and Novák**, [2102.10294](https://arxiv.org/abs/2102.10294) | Candidate (i) for light in fog | Waves, two dimensions, order only |
| 5 | **Zhang and others**, [2212.09445](https://arxiv.org/abs/2212.09445) | Exact on average for a system that changes in time. Putting the leading part in by hand cuts the scatter "from exponential to polynomial" | A fixed web. It chooses its own time steps |
| 6 | **Pellegrin**, [zenodo.23007130](https://zenodo.org/records/23007130), sections 7 to 9 | Coordinates rebuilt from order and counting, then used in a massive spin-½ rule | A changing mass. It doesn't solve an equation |
| 7 | **X, Dowker and Surya**, [1701.07212](https://arxiv.org/abs/1701.07212), section 3.1 | One fixed mass on any 1+1D spacetime of simple shape. In flat coordinates that is a changing mass (see below) | "We have not analysed the fluctuations" |
| 8 | **Kastrati**, [2608.18753](https://arxiv.org/abs/2608.18753) | A quiet kind of rule, exp(link), where curvature produces a mass by itself: m² = R/6 | A curvature that varies. A mass you can choose |
| 9 | **Dalang, Mueller and Tribe**, [0710.2861](https://arxiv.org/abs/0710.2861), Theorem 3.2 | The exact wave with **any** bounded potential V(t, x), as an average over Poisson events | One fixed web. The events lie along a random path, with a preferred time |
| 10 | **"Ambiguity, Corner Asymmetry…"**, [zenodo.25509850](https://zenodo.org/records/25509850), 22 Dec 2026, not refereed | In two dimensions the order alone fixes both light-cone rankings, up to a swap, with odds of failure about 4/n | Any field |

## 1. Webs with a mass, force or interaction that varies

### Already done, by adding mass step by step

- **Johnston's thesis**, [1010.5514](https://arxiv.org/abs/1010.5514). Section 3.14.1 sketches a field equation with a force term, solved by repeated steps. Section 5.5 builds an interacting quantum field, and "still holds for models in which the interaction is only turned on within a particular subregion".
- **Albertini, Dowker, Nasiri and Zalel**, 2402.08555, after eq. 5.13: "each local Pₓ is a real polynomial, that may vary from element to element". A term in φ² is allowed, so **a changing mass is already covered as a formal rule**. They list "the fluctuations around this average" as future work.
- **Hawkins, Rejzner and Zalel**, 2611.38386, remark after Definition 2.3: "One can choose the coupling constant g to vary from point to point". One web at a time, with no averaging.
- **Jubb**, [2306.12484](https://arxiv.org/abs/2306.12484), and **Zalel**, [2607.04980](https://arxiv.org/abs/2607.04980): interacting fields on a fixed web. Zalel says the right propagator "remains an open question". We searched both texts for variance and noise and found nothing on growth.

### Carone's two kinds of point

- The paper scatters "ordinary and defect points" separately. In its Model E, "if a defect point is reached, there is a different weighting for hopping away". That is a mass that depends on a label.
- It finds "a defect-induced mass and wave-function renormalization of the scalar theory".
- **Scope:** 1+1 dimensions, one sprinkling of 600 points in the figure we read, defects spread evenly. It fits the average and says nothing on growth with time.
- Klinkhamer and Queiruga, [1703.10585](https://arxiv.org/abs/1703.10585), have the same idea without a causal set: Poisson-scattered defects give a scalar field a mass.

### Šikula's kinks: the nearest thing to a working example

Eq. 25.1 is

> χ(v) = χ₀(v) − (1/ρ) Σ G(u, v) V′(χ(u)), summed over the points u before v

with V = μ²(1 − cos χ). **Small ripples on a kink see a mass squared of μ² cos χ, which changes from place to place.** That last step is ours: the paper doesn't put it that way.

- He reports that the kink keeps its rest energy at density 800, with 128 webs. At rest it wanders with "the shot noise with which the order samples the binding of the defect", eq. 25.2.
- In 1+1 his G is ½ on related pairs. **This is the rule our earlier work says must grow noisy.** There's no clash. Taking our rate of about m³/8 at density 1 (from [the escape report](../../named-problems/q0031/escape/REPORT.md)) and scaling it by units to m³/(8ρ), his μ = 1 and ρ = 800 give a growth time of about 6,400 in his units. That's a rough estimate of ours. We couldn't find his run times in the text, but we'd be surprised if they were that long.
- He mentions a "noise-renormalised nonlinear prediction" in 3+1, so he has allowed for noise shifting a nonlinear average.
- The text gives no growth rate. We couldn't read his code.

### Two ways the geometry can carry a changing mass

- **Uneven density, in 1+1.** Every 1+1D spacetime is flat apart from a local stretch Ω. X, Dowker and Surya propose their flat rule (eq. 42) for all those of simple shape, calling the general argument "formal" and checking it to first order in curvature. **Our inference:** in flat coordinates that field obeys □φ + m²Ω²φ = 0. So a changing mass can be swapped for a changing density of points. The rule still adds mass step by step, so it should still be noisy.
- **Curvature, with exp(link).** Kastrati finds "this coupling is not inserted by hand but emerges from the link-based path sum itself". He treats constant curvature only, and derives the coupling to leading order. It's the one published case we found where a quiet kind of rule picks up a mass from its surroundings. We've only proved exp(link) quiet in flat space, so its noise with curvature is unchecked. The mass is tied to the curvature, not free.

### Spin, gauge fields and the Higgs field

- **Spin-½:** Bhatt ([zenodo.23029357](https://zenodo.org/records/23029357)), Pellegrin (below), Noldus ([1305.0443](https://arxiv.org/abs/1305.0443)) and Sverdlov ([0808.2956](https://arxiv.org/abs/0808.2956)). A fixed mass, or none.
- **Gauge fields:** Bhatt, [23374774](https://zenodo.org/records/23374774) and [23374678](https://zenodo.org/records/23374678), and Agnese, [25633770](https://zenodo.org/records/25633770) and [25628276](https://zenodo.org/records/25628276). Actions and responses for the field itself, not a particle moving in it. Summaries read only. Bhatt's title names a "variance obstruction" in 3+1D.
- **Higgs:** de Brito, Eichhorn and Fausten, [2305.07595](https://arxiv.org/abs/2305.07595), is the only one we found. It works on the **averaged** operator in the continuum. Its Higgs value is uniform. It does say that noise about the mean grows with density.
- **Expanding universe:** Albertini and others suggest sprinkling into one. We found no result for a field whose mass changes with time.

## 2. Rebuilding coordinates from the order

**This is a well-trodden route.** It would be odd to present candidate (ii) as a discovery.

| Source | What it has |
| --- | --- |
| **Johnston**, [2111.09331](https://arxiv.org/abs/2111.09331) and [2502.09701](https://arxiv.org/abs/2502.09701) | Coordinates for d = 2, 3 and 4 from order and counting. The reason he gives in the first is fields: he hopes to "make progress in developing higher-spin quantum field theories on a causal set background" |
| **Shuman**, [2405.10574](https://arxiv.org/abs/2405.10574) | Uses those coordinates to take ∂f/∂t and ∂f/∂x on a web, tested in 2D. Says it "may be useful" for quantum field theory. Solves no equation |
| **Pellegrin**, [zenodo.21771630](https://zenodo.org/records/21771630) and 23007130 | The only one we found who puts rebuilt coordinates into a field rule |
| **zenodo.25509850** | The sharp 2D result. It credits Winkler, and El-Zahar and Sauer, with the older theorem that a large random 2D order almost surely fixes the rankings. **We didn't open those two** |
| **Madsen**, [2607.05840](https://arxiv.org/abs/2607.05840) and [2610.36695](https://arxiv.org/abs/2610.36695) | One web can't fit two very different spacetimes; and local coordinates plus full curvature from counting. No fields |
| **Braun**, [2507.01907](https://arxiv.org/abs/2507.01907); **Müller**, [2503.01719](https://arxiv.org/abs/2503.01719); **Desai**, [zenodo.25528850](https://zenodo.org/records/25528850); **Hu, Meyer and Meyer**, [2601.03280](https://arxiv.org/abs/2601.03280); **Boguñá and Krioukov**, [2401.17376](https://arxiv.org/abs/2401.17376) | Reconstruction theorems and distance estimates. No fields. Braun and Müller were opened in an earlier search, not this one |

**What Pellegrin shows, at m = 2 in 1+1D.** With rebuilt separations but known detector positions, errors stay at a few per cent. With both rebuilt, they're 15 and 23% at 2,400 points, or 8 and 14% after a scale fix, and shrink as density rises. He warns that on an infinite web "no equivariant choice of frame exists". The rebuilt frame comes from the finite region. **That warning matters for (ii):** a rule may use the interval between y and x to anchor itself, and must not lean on more.

**What nobody we found has done:** use rebuilt coordinates with a changing mass, or solve the wave equation on them, or measure the late-time noise of such a rule.

## 3. The maths

### Candidate (i) is a textbook trick in one dimension

Light crossing fog of density μ(x) gets through with probability exp(−∫μ). Scatter Poisson points along the ray, read μ at each, and estimate that number. It's our problem with the wave taken out. The words are "ratio tracking" and "Poisson estimator".

- **Ratio tracking**, ∏(1 − μ(xᵢ)/μ̄), is the exact twin of adding mass step by step. It's right on average for every μ.
- **Residual ratio tracking** (Novák and others, 2014) puts a known part μ_c in exactly and scatters off the rest: e^(−τ_c) ∏(1 − μ_r(xᵢ)/μ̄_r). It's the twin of our "part in the kernel, part inserted". We read this through Kettunen's eqs. 7 to 10, not the original.
- **Kettunen and others** choose the known part from the samples themselves and still get the average exactly right. In their words the result "has zero variance for any ray with non-varying extinction". **That is candidate (i) in one dimension.**
- They get the best use of the samples from averages over all subsets (U-statistics), and cite Halmos (1946) for the fact that these have the least variance among symmetric rules. We didn't open Halmos.

**So the idea of (i) must be credited to this literature.** What's left is real: order only, no line to walk along, terms that don't commute, and a web that can't be resampled.

### The time-ordered version

- **Zhang and others**, 2212.09445, estimate a time-ordered exponential, exactly on average, from Poisson-many events. The plain version's scatter is "exponential with respect to the time integral of" the strength. Treating the leading order exactly makes it polynomial. **The catch:** it cuts the time into as many slices as it needs. A web at fixed density can't be cut finer.
- **Kiumi and Koczor**, [2410.16850](https://arxiv.org/abs/2410.16850): the cost of its exact estimator "grows exponentially with the total time T", more slowly for smaller steps. This is about its own family, not a general lower bound.
- **Dai, Hasselgren and Kiumi**, [2606.23544](https://arxiv.org/abs/2606.23544): once the counting noise is removed, what's left "is governed by noncommutativity".
- **Cai, Lu and Yang**, [2006.07654](https://arxiv.org/abs/2006.07654), start with ordinary differential equations. Part-summing the series trades one kind of exponential error for another. Cohen and others, [1510.03534](https://arxiv.org/abs/1510.03534), reuse short-time results to go from "exponential to quadratic" cost. **Reusing results from shorter intervals is an idea the builder could try.**

These are hints, not proofs: all of them pick their own random points.

### No-gos and lower bounds

- **Jacob and Thiery**, [1309.6473](https://arxiv.org/abs/1309.6473), Theorem 2.1: from unbiased inputs that can take any real value, no method gives an unbiased estimate of f that is **never negative**, for any non-constant f ≥ 0. A real no-go, but our rules may go negative, so it doesn't apply.
- **Fathi** and **Hamilton**, in [web-waves/PRIOR-WORK.md](../../web-waves/PRIOR-WORK.md): a change squeezed near a tip can't be seen, and counting points can't fix the strength on the light cone. Useful methods. Neither has a changing mass.
- We found no lower bound on the noise of a rule that has to be right for every potential.

### Waves with random coefficients

- **Dalang, Mueller and Tribe** give the averaged side for any bounded V(t, x), in up to three space dimensions. Good for checking averages.
- **Balan and co-authors** on Lévy and Poisson noise (1505.04167, 2302.14178, 2504.21648) cover growth for a wave driven by random kicks of constant strength. The 2026 papers are on limit laws. The November 2026 growth paper, [2611.37647](https://arxiv.org/abs/2611.37647), is for Gaussian noise (summary only). Nobody there compares ways to add a mass, or uses order alone.
- **Chain counts:** the known second-moment work is still Lifschitz and Pittel, Pinsky, and Hossein and Starr ([2404.05860](https://arxiv.org/abs/2404.05860)). It's all unweighted. We found nothing on chains weighted by a varying label.

## 4. The last few weeks

- **arXiv and INSPIRE, 15 November to 28 December 2026.** Causal set papers: 2611.38386, 2612.06899, 2612.31963 and 2612.35925. None has a changing mass. The third rebuilds a layered 1+1D spacetime from its order, with no field.
- **Zenodo, to 28 December.** The closest are items 1 and 10 above and Pellegrin's [25700168](https://zenodo.org/records/25700168) (27 December), which sorts points by light-cone coordinates to build a state for a massless spin-½ field. Summary read.
- **Other recent Zenodo items** use the words "Higgs", "mass" or "background field" with "causal set": La (15 December, several) and Adamini ([25306553](https://zenodo.org/records/25306553)). From La's summary, and Adamini's file list and overview, neither has a wave rule for a changing mass. We didn't check their other claims.
- **Still locked:** Bai, [zenodo.22810458](https://zenodo.org/records/22810458), "Mean-Preserving Thinning and Response Information in Causal Sets". The summary mentions "retarded scalar propagation on causal sets" and "controlled stochastic response formulas". **It opens on 7 March 2027. Thinning points at random is one way to feed a varying mass into a web, so it could matter. We can't rule it out.**

## What to credit

> Interacting fields on a fixed causal set, with a strength that may vary from point to point, have been set up by Johnston, by Albertini and others, and by Hawkins, Rejzner and Zalel. Carone and Donald gave some points a different weight and found a shift in the mass. Šikula evolved a nonlinear field on sprinkled causal sets. All of these add mass by repeated scattering, and none studies how the noise grows. Building in a known part and scattering off the rest is standard for light in fog [Novák and others; Kettunen and others] and for randomised time evolution [Zhang and others]. Coordinates have been rebuilt from order and number by Johnston and others, and used in a massive spin-½ rule by Pellegrin.

**If a rule or no-go is found, say:** "We found no earlier example of a rule for a changing mass that uses only the order and the labels and is proved quiet, nor of a proof that none exists. We searched arXiv, INSPIRE, Zenodo, GitHub listings and the web on 28 December 2026."

## What would change our mind

- Bai's locked paper.
- A paper in computer graphics, nuclear transport or quantum Monte Carlo that proves a lower bound on the noise of any unbiased estimate of a time-ordered product **from a fixed Poisson set**.
- An unlisted GitHub project. We could read listings, not search code.
- Work in statistics on unbiased estimates from marked Poisson points, in books we can't open.

## What we searched, 28 December 2026

| Where | How much |
| --- | --- |
| arXiv | About 75 queries: causal sets with mass, potentials, Higgs, spin, gauge fields, embedding; Anderson models; Poisson and unbiased estimators; Volterra and Dyson series; increasing subsequences; randomised time evolution. Up to 40 titles each. Many narrow queries gave nothing, which is weak evidence |
| INSPIRE | About 20 title and full-text queries, plus who cites these 17: 2306.12484, 2402.08555, 2111.09331, 2502.09701, 1908.01973, 2611.38386, 2607.04980, 2607.05840, 2610.36695, 2305.07595, 1107.0698, 0909.0944, 1701.07212, 2604.24812, 1411.6513, 2310.04319, 1703.10585. Newest 25 titles each |
| Zenodo | About 35 public searches, up to 25 titles each, and about 25 record pages. Its search matches some queries poorly |
| GitHub | The causal-sets topic page (20 of 25 projects shown) and four web searches. PyCauset has a constant mass only, from a search summary. Gupta's Causal-set-wave has no mass, from its front page |
| Web | 13 searches, counting those four |
| Opened | We downloaded about 65 papers and read passages in about 40 |

**Gaps.** No MathSciNet, zbMATH or Google Scholar. We didn't follow who cites the graphics or quantum computing papers. We didn't open Halmos, Wagner (1987), Novák (2014), Winkler, or El-Zahar and Sauer: we only know them through papers that cite them. We couldn't open the full text of "Cox Sprinklings and Causal Sets from Random Lorentzian Metrics" ([Preprints.org 202609.2384](https://www.preprints.org/manuscript/202609.2384)). From its summary it is about random metrics, not waves.
