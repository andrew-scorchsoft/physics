# Has anyone already shown R101? A proper search

**Not found. We found no earlier example of the headline, or of Theorems 1 to 5(b) as stated. Parts of Theorems 5 and 6 are special cases, or close copies, of published results and should be credited.**

One AI agent searched on 27 December 2026. "Opened" means we downloaded the full text and read the quoted passages. We didn't read every paper in full, and no specialist has checked this.

**Two sources the paper must add**, both missing from our earlier searches:
- **Bhatt, [zenodo.23029357](https://doi.org/10.5281/zenodo.23029357), 29 September 2026** (not peer reviewed). A causal set propagator with mass, whose average is exactly right and whose variance is infinite. It's the closest thing to our headline.
- **Hutzenthaler, Jentzen and Kloeden, [0905.0273](https://arxiv.org/abs/0905.0273).** The mechanism behind Theorem 6.

## Verdicts

| Result | Verdict |
| --- | --- |
| **Headline.** Same average, very different noise, depending on how the mass goes in | **NO EARLIER EXAMPLE FOUND.** Bhatt has the nearby point that a correct average can hide unusable noise. Nobody we found compares two ways of adding mass |
| **T1.** Any bounded count function grows when repeated | **NO EARLIER EXAMPLE FOUND.** The massless 1+1D volume-only cousin is known (Balan and Ndongo) |
| **T2.** Growth exactly when F has a finite radius of convergence | **NO EARLIER EXAMPLE FOUND.** The "entire means safe" half is the standard kind of argument from operator theory. See below |
| **T3.** At most one mass escapes | **NO EARLIER EXAMPLE FOUND.** It's a short step from T2 and Picard's theorem |
| **T4.** Any F(L) whose average has a massive pole grows | **NO EARLIER EXAMPLE FOUND** |
| **T5(a).** A potential confined in spacetime never causes growth | **NO EARLIER EXAMPLE FOUND**, but it's elementary: finitely many scattering events. Don't make much of it |
| **T5(b).** Safe if q + A < 1 | **NO EARLIER EXAMPLE FOUND** of this bound. A small-noise condition of this type is standard |
| **T5(c).** A static box grows exactly when a spectral radius passes 1 | **PARTLY KNOWN.** The rule is a published theorem for finite systems (Bamieh and Filo). A threshold for a finite region is known for heat equations (Foondun and Nualart). Ours is the causal set case |
| **T6.** Explicit cubic step has an infinite first moment, with a cure | **PARTLY KNOWN.** Same mechanism in a known theorem about Euler's method. The causal set version: no earlier example found |

## Closest sources

### Causal sets

| Source | What it has, quoted | What is left for us |
| --- | --- | --- |
| **Bhatt**, "The retarded Dirac propagator as a sprinkling mean: spinor chains on causal sets in 1+1 dimensions", zenodo.23029357, `draft.pdf` | Mass by repeated insertion, K = Φ(1 − bΦ)⁻¹, for a spin-½ field. Proposition 10.1: "For every interior order L ≥ 2 and every ρ > 0, Var K_L(x, y) = +∞." Section 10.5: the mean "is an ensemble-level (or endpoint-smeared) statement" | The cause is different. His weights are unbounded near the light cone, so one term of the sum already has infinite variance. Ours are bounded, every variance is finite, and the growth is in time. He has no growth rate and no comparison of two ways to add mass |
| **Johnston**, 0806.3083, section 3.3 | For m² ≪ ρ, "preliminary results suggest the fluctuations decrease as the density increases". For 3+1D, "further work is needed to check whether this behaviour holds for large density sprinklings into large spacetime volumes" | We answer the large-volume question for the mean square |
| **Johnston's thesis**, 1010.5514, section 3.8.1 and the future-work list | "This behaviour suggests that the variance of the propagator is small provided m² ≪ ρ." Future work: "Calculating the variance of the causal set propagators" | At a fixed density, that can't hold at long times. His runs were short, so there's no conflict with his data |
| **Johnston**, 0909.0944, closing section | "Investigating the variance of K_F for different sprinkling densities is also important." | We treat the retarded case, not the Feynman one |
| **X, Dowker and Surya**, 1701.07212, closing section | "while our analysis has focused on the mean of the causal set Green function, we have not analysed the fluctuations" | The fluctuations |
| **Hinrichsen and Kastrati**, 2604.24812, section V, eqs 43 to 46 | The massive exp(L) propagator by "exactly the same scattering prescription as in the continuum" | T2 and T3 apply to it. Averages only there |
| **Kastrati**, 2608.18753, section VI | "A useful next step would be a systematic comparison of variance, convergence rate, and finite-density bias between link-exponential kernels and earlier causal-set propagators." | **A direct published request for what R101 supplies**, at least in part. Quote it |
| **Albertini, Dowker, Nasiri and Zalel**, 2402.08555, future directions | Suggests "computing the mean of a particular diagram over a sample of sprinklings and the fluctuations around this average" | Not computed there |
| **de Brito, Eichhorn and Fausten**, 2305.07595 | Interacting field on the averaged operator. Says noise in the operator grows with density, but doesn't study it | Everything about noise |

Jubb (2306.12484), Hawkins, Rejzner and Zalel (2611.38386) and Zalel (2607.04980) build interactions by perturbation. Shuman (2307.08864), Kastrati (2610.26221), Pellegrin (zenodo.23007130, zenodo.21771630) and Sereda (zenodo.24094471) build propagators. We searched each text for variance, fluctuations and growth. None has a result like ours. Pellegrin (zenodo.23007130, "Pointwise noise") measured a standard deviation that stays near 0.10 as density rises, for the light-cone part of a Dirac propagator smeared at one end. Sereda says "We have no variance bound".

### Other fields

| Source | What it has, quoted | How it bears on R101 |
| --- | --- | --- |
| **Hutzenthaler, Jentzen and Kloeden**, 0905.0273, Theorem 1 | Main example dX = −X³dt + dW, eq. 1.1. Euler's explicit method has moments that diverge as the steps shrink, for every p ≥ 1. "the Euler approximations grow at least double-exponentially fast", on events "of at least exponentially small probability" | **T6 uses the same mechanism.** Differences: their moments are finite at each step size and diverge in the limit. Ours is infinite at a fixed density, because a sprinkling can hold any number of steps |
| **Bamieh and Filo**, 1806.07473, Theorem 3.2 | A linear feedback system with independent multiplicative noise "is Mean Square Stable (MSS) if and only if ρ(L) < 1", where L is the "loop gain operator" | **T5(c) is the same rule**, with a continuum of noise sources in place of finitely many. Their proof is for finite matrices, so it doesn't cover ours word for word |
| **Foondun and Nualart**, 1412.2343, Theorems 1.1, 1.5, 1.7 | Noisy heat equation on an interval or ball. With absorbing ends the second moment "grows exponentially fast if λ is large enough. But if λ is small, then the second moment eventually decays exponentially". With reflecting ends it grows "no matter what λ is" | The same leak-or-grow picture as our box |
| **Balan and Ndongo**, 1505.04167, Theorem 1.1(c) | 1+1D wave equation with Poisson-type noise: exponential growth for every noise strength, when b ≡ 0 | Already credited. b ≡ 0 means no mass term, so it doesn't cover R101 |
| **Zanchin, Maia, Craig and Brandenberger**, hep-ph/9709273 (eq. 12, Theorem 4) and hep-ph/9901207 (Theorem 2) | A field with a noisy mass. Space-independent noise makes the growth rate "strictly larger". Space-dependent noise: it "can only increase" | **Closest in physics to "a random mass makes a field grow".** They treat typical growth, at the end of inflation, with noise that has a preferred time. No comparison of ways to add mass |
| **Pierrat, Rocha and Carminati**, 2410.18576 | Waves with random kicks in time. The average field is found exactly. In average energy, a noisy oscillator "is always unstable in the absence of internal damping", citing Lindenberg, Seshadri and West (1981), which we didn't open | A clean known case of a calm average with a growing mean square. It also shows that causality makes the averaged series exact, as in our setting |
| **Appleby and Tai**, 2611.41575, Theorems 3.1 and 4.3 (30 November 2026) | Reduces a noisy delay equation to "an exact deterministic matrix Volterra equation for the second moments", with an if-and-only-if test for stability | Shows the renewal method is standard and current |
| **Tian**, 2509.06309, Corollary 2.4, Theorems 3.4 and 3.6 | Functions of random operators measured in mean square, bounded by the same function of a shift | **Closest to T2 as a general theorem.** Gives upper bounds only, under a contraction condition. No growth in time, no converse, no causal order |
| **Khoshnevisan and Kim**, 1302.3266, Theorems 2.5 and 2.6 | How growth depends on the group the noise lives on. Abelian groups only | The Lorentz group isn't abelian, so it doesn't apply |

## Is T2 a special case of a general theorem?

**Partly, and the paper should say so.** This is our own reasoning, unchecked.

- **"Entire means safe" is the expected half.** Give late times a weight e^{−στ}. If U is a bounded operator in that weighted mean-square norm, its spectrum is bounded and every entire function of it is bounded too. That is the ordinary functional calculus. Our proof is an explicit version.
- **"A singularity means growth" is not automatic.** The general rule needs the singularity to lie in the spectrum. T2 says that any singularity will do, anywhere, for any weight in the class. In effect the mean-square spectrum fills the plane as σ → 0. That comes from the infinite volume of boosts. We found no theorem that gives it.
- **The contrast with ordinary Volterra equations is worth a sentence.** For a fixed kernel K, the averaged response 1/(1+K) decays unless the transform of K hits −1 in a half-plane. This is the Paley-Wiener theorem, stated as Theorem C.2 in 2512.17649. So the average has safe couplings and unsafe ones. The mean square has almost no safe ones.

## Recommended credit

> Several authors have noted that the noise of causal set propagators had not been studied [Johnston; X, Dowker and Surya], and Kastrati has asked for a comparison of variances. Bhatt showed that a massive spin-½ propagator on a sprinkling can have exactly the right average and an infinite variance. The cause there is an unbounded weight near the light cone. Here the weights are bounded, every variance is finite, and the question is how it grows with time.
>
> That multiplicative noise can make a mean square grow while the average stays calm is well known for random oscillators and stochastic wave equations [Pierrat and others; Balan and Ndongo], and a noisy mass is known to speed up field growth [Zanchin and others]. The spectral-radius test in Theorem 5(c) is the continuum version of a known stability criterion [Bamieh and Filo], and size thresholds are known for heat equations [Foondun and Nualart]. Theorem 6 uses the mechanism by which Euler's method fails for cubic forces [Hutzenthaler, Jentzen and Kloeden].
>
> We found no earlier example of Theorems 1 to 4, or of the comparison between the two ways of giving a field mass. We searched arXiv, INSPIRE, Zenodo, GitHub, OpenAlex and the web on 27 December 2026.

Three cautions:
- Don't say "nobody has looked at the variance of a massive causal set propagator". Bhatt has.
- Don't say Johnston was wrong. He called his results preliminary and limited them to small volumes.
- Call T6 an application of a known effect, not a discovery.

## What we searched, all on 27 December 2026

| Where | What | Scanned |
| --- | --- | --- |
| INSPIRE, citing lists | 1701.07212 (25), 2604.24812 (4), 1403.1622 (71), 2306.12484 (5), 2402.08555 (9), 1010.5514 (47), 0806.3083 (75), 2307.08864 (4), 1411.2614 (10), 1805.11420 (2), 1107.0698 (56), 2105.07241 (0), 2504.12919 (4) | Every title |
| arXiv API | 67 queries: causal sets, Lorentz-invariant noise, Volterra, parabolic and hyperbolic Anderson models, Lévy noise, bounded domains, noise in reheating, waves in time-varying media, blow-up, catalytic branching, weighted shifts | Up to 20, 40 or 60 titles each |
| arXiv, recent | "Causal set" from 1 October 2026 (18). From 1 November: intermittency and waves, Anderson models, stochastic waves, random Volterra, discrete spacetime, collapse models. From 1 September: Lorentz-invariant and stochastic | Every title returned |
| Zenodo | 39 queries, newest first, including Kaneko, Khedayr, Umemoto, Agnese, Bhatt, Boguñá and Pellegrin by name. Records up to 27 December | Up to 25 titles each |
| OpenAlex | 18 queries on the mathematics | 12 titles each |
| GitHub | 10 repository searches | Names and descriptions only |
| Web | 11 searches | Result lists |

That is about 900 distinct result lines. We downloaded about 50 papers and searched their text.

**What we couldn't do**
- **GitHub contents.** This session can't read other people's repositories. Unread and possibly relevant: `ish66726-a11y/MasterThesis_CausalSet` (updated 26 December, no description) and `arhancanli/quantavane-causal-set-fluctuations` (24 December; its description is about the d'Alembertian and the action).
- **Two Zenodo queries limited by date failed.** Newest-first queries covered that period instead, but only the newest 20 to 25 hits of each.
- **Many arXiv queries with three exact phrases returned nothing.** Read those as weak evidence. We used looser queries and the web to compensate.
- **No MathSciNet, zbMATH or Google Scholar.** Books and older journals on Volterra equations, random operators and radiative transfer were not opened. That is where a general theorem behind T2 would most likely be.
- We didn't go through the citing lists of the mathematics papers.
- Little turned up on second moments for Poisson point scatterers, or on random walks and percolation over the Lorentz group. We can't say those fields are clear.

## What would change our mind

- A theorem that the mean-square spectrum of a causal, Lorentz-invariant random kernel is the whole plane. T2 and T3 would become corollaries.
- A paper on stochastic Klein-Gordon equations comparing noise in the kernel with noise in an inserted mass.
- A Zenodo or GitHub item that measures the variance of the massive exp(L) or Johnston propagator at long times.
- A version of Bhatt's paper that goes on to bounded weights or growth in time. The record was last updated on 1 October 2026. **Check it, Kastrati and Kaneko again on the day the paper goes out.**
