# Has anyone already shown R100? The last search before the paper

**The main result was not found in print. The effect was (Kaneko), and two special cases are published theorems.**

One AI agent searched on 27 December 2026. "Opened" means we downloaded the full text and read the passages quoted. We didn't read every paper in full. No specialist has checked this.

## Verdicts

| Result | Verdict |
| --- | --- |
| **General theorem.** Mean-square growth for every forward-stepping, order-only rule in the class, D ≥ 2, at any noise strength | **PARTLY KNOWN.** The growth was seen in simulations by Kaneko, and something like it in 1+1D by Tsilioukas and others. Two corners are theorems (below). We found no earlier example of the general theorem |
| **Theorem B.** 4D smeared operators: rms rate at least const × √ε as ε → 0 | **NO EARLIER EXAMPLE FOUND** in 4D. The same square root is published for a 1+1D wave equation (Balan and Ndongo) |
| **Kernel times source doesn't grow** | **NO EARLIER EXAMPLE FOUND**, but it's a short counting argument. Don't make much of it |

**What the paper must add or change**

1. **Credit Lifschitz and Pittel, 1981.** Their theorem is our D = 2 case with every weight equal to +1. Our earlier searches missed it.
2. **Say more about 2612.35925.** Their growth is in 1+1D, with an operator whose average is stable. That makes it a second sighting, not only a side remark.
3. **Don't cite 2506.18745 for noise that grows.** [`PRIOR-WORK.md`](../../PRIOR-WORK.md) section G lists it that way. In the parts we read, it reports noise that shrinks as the density rises. See the list of sources below.
4. **Kaneko's code is now open to us.** Three of our guesses about it were wrong (tube, time bin, order of averaging). Their own raw data also support our single-element claim.

## Kaneko

**Record.** Shigeo Kaneko, "Renewal structure and critical dimension of causal set d'Alembertians", [zenodo.23091783](https://doi.org/10.5281/zenodo.23091783), 2 October 2026.

- Independent researcher, Saitama, Japan. ORCID 0009-0008-3403-3659. Not peer reviewed.
- One version only. The record page was last changed on 7 October 2026. The files' own dates run to 5 October.
- Text under CC BY 4.0, code under MIT. Files: the paper (15 pages), `latex_source.zip`, and `paper_code.zip`, which includes the raw run behind figure 1.
- The acknowledgements say the derivations, code and first draft were made with an AI model, and that the author checked the results.

**Nothing later by Kaneko takes this further.** We listed all 30 Zenodo versions under that ORCID, and searched DataCite, arXiv, INSPIRE and GitHub. Three later records are about causal sets:

- [23146498](https://doi.org/10.5281/zenodo.23146498), 5 October: box spaces and growth models. We searched its text. No field is evolved.
- [23128024](https://doi.org/10.5281/zenodo.23128024), 7 October: path sums over layered orders.
- [23249784](https://doi.org/10.5281/zenodo.23249784), 9 October: interval counts in small posets.

The later ones, from 15 October to 21 December, are about curved surfaces, random processes, enzymes and binary matrices. We judged these from their titles and descriptions.

### Exact words

Section 6, "Stable non-minimal kernels in four dimensions", paragraph "Retarded evolution on sprinkled causal sets" (pages 11 and 12):

> For ε ≥ 0.1 all kernels eventually grow. This growth is much weaker when the interval-count weights are replaced by the continuum weight of each pair's volume (rates ≤ 0.12 at ε = 0.1 for the stable kernels), which points to the fluctuations of the interval counts as the main contributor; K = 7 is the least affected. The comparison does not identify the mechanism. On a single sprinkling the operator is random, and averaging the operator before solving is not the same as solving on each sprinkling and averaging, because the solution involves the inverse of the operator. The growth may combine residual modes of the averaged operator, amplification by the random weights, and transients of the finite region and the initial layer; we have not separated these contributions. A scan over ε = 0.01–0.3 and n_k = 10³–10⁴ places the onset of this growth for the stable kernels at ε ≈ 0.05 for n_k = 10³ and ε ≈ 0.03–0.05 for n_k = 3 × 10³. Above the onset the rate rises roughly linearly with ε and depends only weakly on the region size: for K = 7 at ε = 0.1 it is 0.26, 0.29 and 0.23 at n_k = 10³, 3 × 10³ and 10⁴. Within these region sizes and time windows, the continuum stability of the kernels of this section is therefore reflected on sprinkled causal sets once the smearing is strong enough, ε ≲ 0.03–0.05. Whether the decay persists over longer times and larger regions is not settled by these simulations.

Section 7, open problem 4 (page 13):

> Separate the growth of the retarded evolution on sprinkled causal sets (section 6) into residual modes of the averaged operator, amplification by the random weights of a single sprinkling, and transients of the finite region and the initial layer, and derive its rate as a function of the smearing ε and of the region size, and its onset, found numerically near ε ≈ 0.05 for n_k = 10³–3 × 10³.

Section 7, "Limitations":

> Stability of the averaged operator does not imply stability on a single sprinkling, where the operator is random; section 6 tests this only numerically.

**So Kaneko has** the growth, the clue that counts matter most, the list of possible causes, and the question.

**Ours to add:** a proof that random weights are enough on their own, in mean square, with no threshold; the whole class and every D ≥ 2; and a lower bound on the rate as ε → 0. **We don't answer all of problem 4.** We have no exact rate for the full operator at finite ε or finite region size, and no theorem about a typical sprinkling.

### Were our guesses right?

From `retard.c`, `retard.py`, `retard_analyze2.py` and `retard_scan.py`:

| Item | Our guess | Their code | Right? |
| --- | --- | --- | --- |
| Tube | r < 1.5 | r < 0.4 min(t, T − t) + 0.3, so it widens and narrows. At n_k = 3000 it peaks at 2.76 | **No** |
| Time bin | 0.125 | 0.2 | **No** |
| Windows for the rms | 1.25 | 1.25 | Yes |
| Fit range | from centre 3.1 | centres from 3.125 to 8.125 (n_k = 10³, 5 windows) or 10.625 (3 × 10³, 7 windows) | Yes |
| Initial layer | φ = 1 for t < 1 | the same | Yes |
| Order of averaging | rms and slope for each sprinkling, then the mean | median in each bin, **averaged over sprinklings**, then the rms and one slope | **No** |

The third miss matters most. Averaging sprinklings first cancels noise, so their signal decays faster than a single run does. On their own raw data at ε = 0.03, n_k = 3000:

| Kernel | Their definition | Our guessed one | Their table 8 |
| --- | --- | --- | --- |
| K = 5 | −0.082 | −0.031 | −0.08 |
| K = 7 | −0.118 | −0.100 | −0.12 |

Our reading of the raw file reproduces their table and their figure values for both kernels, so we're reading the data correctly. The gap at K = 5 is about the size of the one [our earlier test](../../kaneko-test/REPORT.md) had to leave open.

**Their data also show single elements growing at ε = 0.03. NUMERICAL**, one agent's analysis, not refereed. Slope of the rms of single elements in their tube, last four windows, for each of their three sprinklings:

| | Count weights | True-volume weights |
| --- | --- | --- |
| K = 5 | +0.11, +0.15, +0.11 | +0.09, +0.07, +0.07 |
| K = 7 | +0.07, +0.10, +0.08 | +0.05, +0.05, +0.04 |

Our own runs gave 0.12 and 0.09 with counts, and 0.09 and 0.07 with volumes. The typical size of φ also rises, by 0.06 to 0.18 with count weights. So the decay in their table belongs to the tube median. Their record holds raw data for this one case only.

**Corrected on 27 December 2026.** Over the last four windows Kaneko's median signal rises too, with count weights. So the contrast drawn here compares different windows. See [kaneko-definitions](../kaneko-definitions/README.md).

**Next step:** rerun `kaneko-test` with their exact definitions. Until then, say the comparison used guessed definitions.

## Closest sources

### Physics

| Source | What it has | What is left for us |
| --- | --- | --- |
| **Tsilioukas, Saridakis, Basilakos and Paliathanasis, 2612.35925**, section IV A, 21 December 2026 | A plane wave stepped forward in **1+1D** with the smeared operator, ε = 0.01, 0.02 and 0.05, four sprinklings each. "the correlated variance grows faster than linearly (bottom panel), with e-folding times between 10 and 30 ℓ. The domain is too small to decide whether this is a transient, a diffusion or an instability of the retarded evolution." | The proof that the mean square grows exponentially in this class. 1403.1622 found this 2D operator's average stable, so the average isn't the cause. We can't say their early growth **is** our late-time growth |
| **Khedayr, zenodo.25056533**, version 3, section 9 and open question 4 | Noise from applying an operator **once** grows linearly with depth. Asks: "Can the operator be used for stable discrete evolution on sprinklings?" | In mean square, no, however small ε is |
| **Canli, GitHub `quantavane-stable-causal-set-dalembertian`**, version 2.3, 25 December 2026, open question 1 | "What can be proved about a stable operator of the form (1) on a single sprinkled causal set? For the operators in [13, 14] there are simulations." Also says "Nothing is proved about the operator (1) on a single causal set" | **A second published request for this result.** Worth quoting |
| pikaism, GitHub `Causal-set-wave`, 25 September 2026 | A direct solve in 1+1D with "the field magnitude growing exponentially (O(1) to O(10^25))". Blamed on a missing step-size condition, and damped | The cause. We haven't tested their set-up |
| Canli, `quantavane-causal-set-fluctuations`; Agnese, 25634202; Yan, 25523946; He, 25030467 (removed, description read on DataCite) | Noise from one use of the operator, or in the action | No field is stepped forward |
| Myrvold, 1709.03219, section III; Pearle, 1412.6723, section I | The cause in collapse models: "the absence of finite invariant measures over the space of possible excitations" | Their problem is an infinite rate at once. Ours is a finite mean square that grows |
| Oppenheim and Panella, 2511.10738, eq. (3.26) | White noise added to the Klein–Gordon equation: the second moment "grows linearly with the total time of diffusion" | Added noise, no feedback |

### Mathematics

| Source | What it has, with its limits | Relation to R100 |
| --- | --- | --- |
| **Lifschitz and Pittel, J. Combin. Theory A 31, 1 (1981)**, as stated by Hossein and Starr, 2404.05860, section 2.3 | Let X be the number of increasing subsequences of a random permutation of n. Then ln E X² ~ 2√(2+√5) √n | **Our D = 2 case with U = +1.** Increasing subsequences are chains in a 1+1D diamond. With n = τ²/2 their rate is 2.910693 in τ. Our renewal equation gives the same to 12 digits (NUMERICAL). Here the average grows too, at 2√2 = 2.828 once squared, so noise adds only the difference |
| **Balan and Ndongo, 1505.04167**, Theorem 1.1(c) | 1+1D wave equation, noise from a centred Poisson measure. If v₀ ≥ a > 0, v₁ = 0, **b = 0** (no drift) and L_σ > 0, then E\|u\|² ≥ (a²/2) exp(L_σ (m₂/2)^{1/2} t) for t ≥ t₀ | The massless 1+1D volume-only case, with the square root and no threshold. **KNOWN** |
| **Dalang and Mueller**, AIHP 45, 1150, Theorem 4.1 | Three space dimensions, linear noise, Gaussian, white in time and correlated in space. Under their Assumptions A and C, for even n ≥ 2: E[uⁿ] ≥ (u₀+tũ₀)ⁿ exp(c α₀^{1/3} n^{4/3} t) | Growth without a threshold in 3+1D, but the noise picks a frame |
| Conus and Khoshnevisan, 1001.4759; Conus and others, 1112.1909 | Growth of moments in 1+1D with Gaussian noise | Background |
| Balan, 2111.14242; Balan and Jiménez, 2504.21648; Balan and Stephenson, 2609.21258 | Lévy noise in other settings, and Gaussian noise with a drift. The last is about averages over space | None has Lorentz-invariant noise in 3+1D |
| Dickson, 2412.12854; Abért and others, 2602.18433; Hlyniana and Dorogovtsev, 2611.37298 | Percolation and Brownian motion on hyperbolic space. Repeated sums over one Poisson set on a line | We found no growth theorem for causal rules in the parts we read |

The nearest thing to a general theorem would be "random kernels on a space with a non-compact symmetry always grow in mean square". We looked for it under seven names and didn't find it.

## Sources the paper will cite, checked

All opened on 27 December 2026. Titles and authors are as printed.

| Source | Authors, title, journal | Where, and the exact words |
| --- | --- | --- |
| gr-qc/0703099 | Rafael D. Sorkin, "Does Locality Fail at Intermediate Length-Scales?" | Page 10, just before "Damping the fluctuations": "it might be that the fluctuations in φ induced by those in (1) would remain small when averaged over many Planck lengths … But if this is true, it remains to be demonstrated." |
| 0806.3083 | Steven Johnston, "Particle propagators on discrete spacetime", CQG 25, 202001 (2008) | Section 3.3: "further work is needed to check whether this behaviour holds for large density sprinklings into large spacetime volumes" |
| 1010.5514 | Steven Paul Johnston, "Quantum Fields on Causal Sets", PhD thesis, Imperial College London (2010) | Section 7.2: "Calculating the variance of the causal set propagators and investigating how the variance behaves in the ρ → ∞ limit." |
| 1403.1622 | Siavash Aslanbeigi, Mehdi Saravani and Rafael D. Sorkin, "Generalized Causal Set d'Alembertians", JHEP 06 (2014) 024 | Section 3.5: "we have not been able to find any choice that would make [it] stable." Abstract: "finding evidence that the original 4D causal set d'Alembertian is unstable, while its 2D counterpart is stable" |
| 1411.2614 | Steven Johnston, "Correction terms for propagators and d'Alembertians due to spacetime discreteness", CQG 32, 195020 (2015) | Section 1: "The parameters in the models are chosen so that their expectation value, averaged over sprinkled causal sets, agrees with the corresponding continuum quantity". Averages only |
| 1701.07212 | Nomaan X, Fay Dowker and Sumati Surya, "Scalar Field Green Functions on Causal Sets", CQG 34, 124002 (2017) | Closing section: "we have not analysed the fluctuations" |
| 2604.24812 | Haye Hinrichsen and Arsim Kastrati, "Link-based causal set propagators in 1 + 1 dimensions", PRD 114, 036016 (2026) | Abstract: "good agreement with the continuum propagator after averaging" |
| 2506.18745 | Marián Boguñá and Dmitri Krioukov, "Local d'Alembertian for causal sets", PRD 113, 024046 (2026) | Abstract: "such nonlocal d'Alembertians do not converge to the standard continuum d'Alembertian for some basic fields". Numerical section: "at higher densities, the discrete d'Alembertian values are concentrated more tightly around the continuous values". **So it does not say noise grows.** Their operator uses the past and the future, so R100 doesn't cover it as written |
| 1505.04167 | Raluca M. Balan and Cheikh B. Ndongo, "Intermittency for the wave equation with Lévy white noise", Stat. Probab. Lett. 109, 214 (2016) | Theorem 1.1(c), above |
| 0909.3205 | Günter Last and Mathew D. Penrose, "Poisson process Fock space representation, chaos expansion and covariance inequalities", PTRF 150, 663 | Theorem 1.1, eq. (1.4): "Let f ∈ L²(P_η). Then" E f(η)² = (E f(η))² + Σ (1/n!) ‖T_n f‖². It's an exact identity, and we use it by dropping terms |
| 1412.6723 | Philip Pearle, "A Relativistic Dynamical Collapse Model", PRD 91, 105012 (2015) | Section I: "ergo, all momenta are produced in any frame" |
| 1709.03219 | Wayne C. Myrvold, "Relativistically Invariant Markovian Dynamical Collapse Theories Must Employ Nonstandard Degrees of Freedom", PRA 96, 062116 (2017) | Section III, "Necessity for a stable vacuum": quoted above. The main result isn't a numbered theorem. His Theorem 1 is Reeh–Schlieder |
| 2511.10738 | Jonathan Oppenheim and Emanuele Panella, "Diffusion in the stochastic Klein-Gordon equation" | Section 1.1 and eq. (3.26), above |
| gr-qc/0605006 | Luca Bombelli, Joe Henson and Rafael D. Sorkin, "Discreteness without symmetry breaking: a theorem", MPLA 24, 2579 (2009) | Theorem 1: "In dimensions n > 1 there exists no measurable equivariant map D : Ω → H" |
| 2610.03247 | Marián Boguñá and Dmitri Krioukov, "Sampling biases in sprinkled causal sets" | Abstract: "candidate links populate a non-compact hyperbolic space of rapidities. In dimensions d + 1 with d ≥ 2, this space is boundary dominated" |
| 2612.35925 | Stylianos A. Tsilioukas, Emmanuel N. Saridakis, Spyros Basilakos and Andronikos Paliathanasis, "Can gravitational waves probe causal set discreteness? From particle swerves to motional narrowing" | Section IV A, above |
| doi 10.1214/08-AIHP199 | Robert C. Dalang and Carl Mueller, "Intermittency properties in a hyperbolic Anderson problem", Ann. Inst. H. Poincaré Probab. Statist. 45, 1150–1164 (2009) | Theorem 4.1, above. Read in the authors' preprint. We opened only the title page of the journal version |
| zenodo.23091783 | Shigeo Kaneko, above | Section 6 and open problem 4, above |
| zenodo.24459340 | Ahmed Maged Khedayr, "A stable smeared causal-set d'Alembertian in four dimensions: a computer-assisted proof", 23 November 2026 | Abstract: "its continuum average has no zeros in the cut complex plane other than the infrared zero at the origin". **Version 1**, now superseded |
| zenodo.25056533 | Ahmed Maged Khedayr, "A stable smeared causal-set d'Alembertian in four dimensions: computer-assisted proofs, curvature coupling and fluctuations", version 3, 10 December 2026 | Theorems 1 to 3. Abstract: "The same proof, run unchanged on the six-layer kernel found numerically by Kaneko, shows that it is stable too" |
| zenodo.24782221 | Yoshiyuki Umemoto, "Why two dimensions are special for causal-set d'Alembertians: spectral functions and stability of the generalised operators", version 2, 4 December 2026 | "Proofs at degrees 4 and 5": "No quartic layer function is stable, and a stable layer function of degree 5 exists (both by computer-assisted proofs), so the minimal degree is five." |
| **Add:** doi 10.1016/0097-3165(81)90049-2 | V. Lifschitz and B. Pittel, "The number of increasing subsequences of the random permutation", J. Combin. Theory A 31, 1–20 (1981) | **Not opened.** The journal site gave us no PDF. Cite it "as stated in" 2404.05860, section 2.3 |
| **Add:** 2404.05860 | Samen Hossein and Shannon Starr, "About the Moments of the Generalized Ulam Problem" | Section 2.3: "Lifschitz and Pittel in [9] proved that the logarithm of the 2nd moment for the sum of all increasing subsequences is" 2√(2+√5) √n |

**Two cautions.** Cite 2610.03247 for the geometry only. Its field calculations apply an operator to a constant field and never step a field forward. And the 2D stability in 1403.1622 is for the average, not for one sprinkling.

## What we searched

All on 27 December 2026.

| Where | What |
| --- | --- |
| Zenodo | 31 queries, most limited to October to December 2026: stability, noise, variance, d'Alembertian, sprinkling, propagator, field evolution, mean square, second moment, Lyapunov, and Kaneko, Khedayr, Umemoto, Agnese, Tsilioukas and quantavane by name. At most 25 titles each. About 20 records opened |
| DataCite | 4 queries, including the 269 records since 15 October with "causal set" in the title. We scanned those titles |
| arXiv | 26 queries. "Causal set" from 1 November to 27 December gives 10 papers, five of them about causal sets. Also sprinkling, Poisson and Minkowski, Lorentz-invariant noise, stochastic wave equations, hyperbolic Anderson model, branching walks on hyperbolic space, the Lorentz group, Barak–Erdős graphs, random Volterra equations, moment Lyapunov exponents, directed polymers, increasing subsequences |
| INSPIRE | Papers since August 2026 citing 17 of the sources above |
| Semantic Scholar, OpenAlex | Everything listed as citing 1505.04167 (16), Dalang and Mueller, 1403.1622, and most of those citing 0909.3205. Titles only, then we opened the close ones |
| GitHub | 8 repository searches. Four repositories cloned and their front pages read |
| Web | 9 searches, including two for collapse-style and boost-invariant noise |

**Not reached:** the text of Lifschitz and Pittel; two of Zixuan He's removed papers and a third, which we know only from their descriptions; the full text of two Zenodo records about other operators (24147208 and 24094470), where we read the descriptions; MathSciNet. The literature on stochastic equations is large and we can't claim to have covered it.

## What would change our mind

- A theorem on random causal kernels, or on wave equations with multiplicative Poisson noise in Lorentz-invariant form, in 3+1D. Any second-moment bound there would probably contain Theorem A's volume-only case.
- A later version of Kaneko, Tsilioukas or Canli that goes on to single sprinklings. Canli's repository was updated on 25 December and lists this as open question 1. **Search again on the day the paper goes out.**
- Kaneko's data showing single elements falling again in a larger region at ε = 0.03.
