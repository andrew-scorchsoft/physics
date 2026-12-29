# Has anyone already published the final claims?

*Second literature search, 28 December 2026, by one AI agent that did none of the proofs. It follows [PRIOR-WORK.md](PRIOR-WORK.md), which covers the causal-set papers in detail. No specialist has checked it. "Opened" means I read the section quoted. Everything here is about random webs, not all grainy spacetimes.*

The claims come from [blind/PROOF.md](../blind/PROOF.md), [build/PROOF.md](../build/PROOF.md), [referee-1/REPORT.md](../referee-1/REPORT.md) and [judge/REPORT.md](../judge/REPORT.md).

## Verdicts

| Claim | Verdict | Credit |
| --- | --- | --- |
| **A. Frozen rule** | **PARTLY KNOWN.** The formula is the parametrix method with unbiased random stops, which is KNOWN. We found no earlier example on a causal set, for a wave equation, or with a count of points as the frozen kernel | Bally and Kohatsu-Higa 2015; Henry-Labordère, Tan and Touzi 2015 |
| **B. Quiet when total variation along chains is limited** | **No earlier example found.** The nearest results bound the noise by how smooth the coefficient is, over a fixed time | Compare Henry-Labordère, Tan and Touzi, Theorem 2.2 |
| **C1. The lower-bound method** | **PARTLY KNOWN.** Exponentially noisy unbiased estimators when data are missing at random are KNOWN. We didn't find this inequality written out | Polyanskiy, Suresh and Wu 2017; Halmos 1946 |
| **C2. The growth rate** | **PARTLY KNOWN.** At m = 0 it's the published rate for a wave in space-time white noise. We found no paper with the mass in it | Chen and Dalang 2014 |
| **C3. The no-go as a statement about causal sets** | **No earlier example found** for a changing mass. A different no-go on unbiased causal-set rules exists | Bhatt, Zenodo, September 2026 |
| **D. Exact rules by random splitting (rule U)** | **PARTLY KNOWN.** Fitting on one part, estimating on the other and averaging over splits is KNOWN, as is the fact that it stays unbiased. We found no earlier example on a causal set | Oates, Girolami and Chopin 2014 |

**What this means for writing it up.** Call A "the parametrix method on a causal set", and D "control functionals with sample splitting on a causal set". Don't present either idea as ours. In C, say that the massless rate is Chen and Dalang's. What we'd be adding is the causal-set setting, the order-only kernels, B, and the sharp statement with mass.

## A. The frozen rule

**Bally and Kohatsu-Higa, "A probabilistic interpretation of the parametrix method"** ([arXiv:1510.06909](https://arxiv.org/abs/1510.06909), Ann. Appl. Probab. 25, 3095). Opened.

- Section 1: "in short time the diffusion X_t(x_0) is close to the diffusion with coefficients 'frozen' in the starting point x_0."
- Equation (1.6) is our identity for diffusions: P_t f − P^x_t f = ∫ P^x_{t−s}(L − L^x)P_s f ds. The frozen operator sits at x, and only the difference L − L^x is inserted. Equation (1.7) calls it a Volterra equation, and it's then iterated, so the freezing point moves to each stop.
- Equation (1.5) samples the stops from a Poisson process, "with no approximation error".
- **Noise:** Section 8 says "the representations presented here have a theoretical infinite variance although the mean is finite."
- **Not covered:** waves, a zeroth-order coefficient such as a mass, or a fixed set of points shared by every pair x, y. They choose the Poisson times afresh, and simulate the path between them.

**Henry-Labordère, Tan and Touzi, "Unbiased simulation of stochastic differential equations"** ([arXiv:1504.06107](https://arxiv.org/abs/1504.06107)). Opened. **This is the closest in shape.**

- Equations (2.6) and (2.7): the weight is a product over Poisson times of [μ(T_k, X_k) − μ(T_{k−1}, X_{k−1})] × (a known factor). That's the frozen rule's product of *differences between neighbouring stops*.
- With a constant coefficient every difference is zero, so no correction is left. That's why ours is quiet at uniform mass.
- **Theorem 2.2** gives finite variance for constant diffusion and a drift that's Lipschitz in space and ½-Hölder in time. Equation (2.8) bounds the second moment by an expression that is exponential in the time T.
- **Not covered:** waves, causal sets, long-time growth, or total variation.

**Others opened**

| Source | What it has | What it lacks |
| --- | --- | --- |
| Andersson and Kohatsu-Higa, "Unbiased simulation of stochastic differential equations using parametrix expansions", Bernoulli 2017 | When the variance is finite or infinite, and importance sampling to fix it (Sections 5 to 8) | Diffusions only |
| [Paulot 2016](https://arxiv.org/abs/1605.01998) | Same scheme written as a time-ordered exponential, with finite variance | Diffusions only |
| Novák, Selle and Jarosz 2014, "Residual Ratio Tracking" (**one of the three we couldn't open before**) | Equation (4) splits the transmittance into a control part and a residual part. "Even a constant control variate" can reduce variance. Section 5 uses a separate control for each block of space ("super-voxels") | Numbers, not ordered products. The control is a stored grid, not the value at the last stop |
| d'Eon and Novák 2021, "Zero-variance Transmittance Estimation" | Transmittance as a Volterra equation, and how residual ratio tracking fits in (Section 3.3.1) | As above |
| [Sawhney et al. 2022](https://arxiv.org/abs/2201.13240) | Moves the varying part of a coefficient to the source side, with a constant-coefficient Green's function, for elliptic equations | One constant reference per problem. No waves |

**Causal sets.** arXiv has nothing for "parametrix" with "causal set". The six INSPIRE full-text hits aren't about causal-set propagators, judged by title. The published rules for a mass or a coupling that varies from point to point add it step by step (see PRIOR-WORK.md: Hawkins, Rejzner and Zalel; Albertini et al.; Šikula).

## B. Quiet when the total variation along chains is limited

**No earlier example found.** We looked for noise bounds using total or bounded variation in the parametrix papers, in fog rendering, and in randomised time-ordered exponentials.

- The parametrix papers use smoothness (Lipschitz or Hölder) and a fixed time. None that we opened uses variation along the path, or gives growth slower than exponential.
- Zhang et al. ([arXiv:2212.09445](https://arxiv.org/abs/2212.09445), opened) go "from exponential to polynomial" for time-ordered exponentials. They do it by cutting time into segments and handling the leading order exactly, not by limiting variation.

The proof is short, and someone who knows the parametrix method could find it quickly. So say "we found no earlier example", not that it's deep. The referee's point must stay attached: it covers a switch in time, not a wall standing still.

## C. The lower bound

### C1. The method

The proof uses random signs, points that miss some cells, and Bessel's inequality.

- **Polyanskiy, Suresh and Wu, "Sample complexity of population recovery"** ([arXiv:1702.05574](https://arxiv.org/abs/1702.05574)). Opened. Each yes/no answer is lost with probability ε. Section 1.4: "when ε > ½, the variance of the unbiased estimator is exponentially large". Section 5 gives its coefficients, (−ε/(1−ε))^j, and calls it the unique unbiased estimator. **This is the same mechanism**: hidden signs, seen at random, and a forced price for exact unbiasedness that a biased estimator avoids. It's about recovering a distribution, not about sums over chains.
- **Halmos 1946, "The theory of unbiased estimation".** The publisher's site blocked us again. Konijn, "On a theorem of Halmos concerning unbiased estimation of moments" (1964, opened) states the result: "symmetric estimates which are unbiased on 𝒟 are unique and have smaller variances on 𝒟 than unsymmetric unbiased estimates", if 𝒟 includes all distributions on finitely many points. That's the general fact that a rich enough class leaves an unbiased rule no freedom. The blind agent's Theorem 4 uses the same argument.
- **Baldin and Reiß** ([arXiv:1502.05510](https://arxiv.org/abs/1502.05510), opened) prove a best unbiased estimator from a Poisson process, by completeness. Their problem is the volume of a convex body.
- **Liu and Brown 1993, "Nonexistence of informative unbiased estimators in singular problems"**, Ann. Statist. 21, 1. **Not opened**, only its abstract through a search. It's the one to read before claiming the referee's four-dimensional point (exact rules have unbounded noise at a fixed time), which looks like a case of it.

**Complexity theory.** Kacewicz ([quant-ph/0405018](https://arxiv.org/abs/quant-ph/0405018), opened) has matching upper and lower bounds for randomised solution of ordinary differential equations. They count samples needed for a given error on a fixed interval, for smooth classes. Biased methods are allowed and samples may be placed at will. Neither unbiasedness nor growth with time comes in. Heinrich's papers on integral equations appear to be of the same kind, but we only saw abstracts.

### C2. The rate κ√(κ² + 4m²) = A²/(2ρ)

**Yes, it's the same renewal equation as a wave in space-time white noise.** W = g + λ g∗W, with g the square of the free wave, is the second-moment equation of the "hyperbolic Anderson model".

- **Chen and Dalang, "Moment bounds in spde's with application to the stochastic wave equation"** ([arXiv:1401.6506](https://arxiv.org/abs/1401.6506)). Opened. For a massless wave of speed c in one space dimension with noise strength λ_n, Theorem 3.1(5) and Corollary 3.3 give the second moment from a point source exactly, as a Bessel function I₀. Equation (3.3) and the integral of the kernel (their Appendix) give growth at rate |λ_n|√(c/2).
- **Check against ours:** put c = 1, λ_n² = A²/ρ and m = 0. Theirs is A/√(2ρ). Ours is κ² = A²/(2ρ). They agree.
- **Balan and Song** ([arXiv:1704.02411](https://arxiv.org/abs/1704.02411), opened) get exact second-moment growth rates by the same Laplace-transform route. Remark 1.6 covers white noise in one dimension. No mass.
- **With mass:** we found no paper with this formula. arXiv abstract searches pairing "Klein-Gordon" with white noise, second moment, Lyapunov exponent, intermittency, parametric noise or random mass gave nothing relevant. The step from m = 0 is one Laplace transform of J₀², so treat the formula as an easy extension of theirs.

What isn't in those papers is the *lower bound*. For them the noise is given. Here it's the least noise that any exact rule can have.

### C3. On causal sets

- **Bhatt, "The retarded Dirac propagator as a sprinkling mean"** ([zenodo.23029357](https://doi.org/10.5281/zenodo.23029357), September 2026). Opened, Section 10. **New to our search, and it must be cited.** Proposition 10.1: every interior chain order of his spin-½ rule has infinite variance at every density. Proposition 10.2: any modification "supported on the event that an all-link two-chain exists" that keeps the average has relative variance of at least about N/4 − 1, by Cauchy–Schwarz. So a published no-go of the kind "right on average forces noise" already exists for causal sets.
- **How ours differs:** his is for one family of rules, constant mass and spin ½, and grows as a power of the number of points. Ours is for any rule, a changing mass and spin 0, and grows exponentially in time.
- **Agnese** ([zenodo.25634202](https://doi.org/10.5281/zenodo.25634202), 25 December 2026, abstract read) gives the exact noise of the smeared causal-set wave operator at one point in four dimensions. It has no mass and no long-time growth. It's useful background for a four-dimensional test.

## D. Exact rules by random splitting

**Oates, Girolami and Chopin, "Control functionals for Monte Carlo integration"** ([arXiv:1410.2392](https://arxiv.org/abs/1410.2392)). Opened. They split the samples into D₀ and D₁, learn the control from D₀ and estimate with D₁, which is unbiased because the two are independent (Section 2). Section 2.3.4 adds: "Several randomly chosen splits of the samples D into subsets D₀ and D₁ may be averaged over to reduce estimator variance. We note that a multi-splitting estimator remains unbiased." **That's rule U's construction**, for ordinary integrals.

- Chernozhukov et al. ([arXiv:1608.00060](https://arxiv.org/abs/1608.00060), passages read) named the K-fold version "cross-fitting". Their aim is small bias, not none.
- Neufeld et al. ([arXiv:2207.00554](https://arxiv.org/abs/2207.00554), passages read) split Poisson counts into independent parts by thinning, which is the other half of the trick.
- Kettunen et al. ([arXiv:2102.10294](https://arxiv.org/abs/2102.10294), opened in round one) estimate the control from the same ray and have zero variance for a uniform medium. That's the light-in-fog version of "quiet at every uniform mass".

**No earlier example found** of an order-only causal-set rule that's exact for every background and quiet at every uniform mass. The Laguerre kernel for a uniform mass is Gravity 13's.

## The works we couldn't open last time

| Work | This time |
| --- | --- |
| Novák, Selle and Jarosz 2014 | **Opened** (author's copy) |
| Halmos 1946 | **Still blocked** by the publisher's bot check. Its result is quoted from Konijn 1964 |
| Wagner 1987 | **Still blocked** (403). Only the citation is confirmed: J. Comput. Phys. 71, 21, doi 10.1016/0021-9991(87)90017-9. A 1988 follow-up on "unbiased multi-step estimators" exists too, also not opened |

## The last few weeks

- **arXiv, to 28 December 2026.** The latest causal-set papers are 2612.35925, 2612.31963, 2612.06899, 2611.38386, 2611.09056 and 2611.06102. By title and abstract, none has a changing mass, apart from Hawkins et al. (2611.38386), which PRIOR-WORK.md covers. The latest "hyperbolic Anderson" papers (2612.23779, 2612.17288, 2611.37647, 2611.37469) show no mass in their titles. 2611.37647 is on super-exponential growth, for a different noise.
- **2612.37980** (22 December, first pages read) uses control variates and random debiasing for transmittance. **2612.28523** (17 December, passages read) uses cross-fitting. Neither touches A to D.
- **Zenodo, to 28 December 2026.** At least seven causal-set records are dated 27 or 28 December. By title they're about dimension, distance, action algorithms and rigidity. Nothing on a changing mass.
- **INSPIRE full text.** "Causal set" with "varying mass" or "position-dependent mass": nothing relevant, by title.

## Search log

All on 28 December 2026.

- **arXiv API**, about 60 queries: parametrix with unbiased, Monte Carlo, probabilistic, wave equation, random, causal set. Unbiased with Volterra, Dyson, wave equation, product integral, transmittance. Null-collision, local majorant. Hyperbolic Anderson, Klein-Gordon with noise terms, telegraph. Lossy population recovery. Cross-fitting with control variate. Causal set, newest first.
- **Zenodo**, 7 public searches, newest first. **INSPIRE**, 4 searches. **Crossref**, 2 look-ups.
- **Web**, about 20 searches, one of them for code on GitHub. That one found no repository with a changing mass, but it's a weak check.

## Gaps

- Narrow arXiv searches that return nothing are weak evidence. The search only sees titles and abstracts.
- We didn't open Halmos, Wagner, Liu and Brown, Heinrich, or any book on the parametrix method (Levi, McKean and Singer, Friedman). None of these is likely to mention causal sets. Any of them could hold B in another form.
- The version of C1 we'd most expect to exist is a textbook exercise on Hoeffding's decomposition with missing data. We didn't find it, and wouldn't be surprised if a statistician could name it.
