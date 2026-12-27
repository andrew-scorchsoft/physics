# Source check: every citation in Gravity 13

**Verdict: no citation is made up and no quotation is misquoted, but the paper needs 17 fixes before it goes out.** The most important one is a missing credit. A GitHub report by Shivangi Gupta described exponential growth of a stepped field on a sprinkling, and blamed amplified noise, a week before Kaneko's paper.

One AI agent did this on 27 December 2026. No specialist has checked it. It covers `noise.tex` with md5 `a6fd96383faf3a575379b9d9c327d6fc`; later edits aren't covered.

**How it was done.** We downloaded a fresh copy of every arXiv PDF, both Zenodo records (files match Zenodo's own checksums), the GitHub repositories and the DLMF page. We checked journal details against Crossref. Except where the table says so, we didn't open the journal versions, only the arXiv ones. We read Kaneko's code but didn't run it. We read their raw data file without unpickling it, and worked out the rates with our own script.

## One row per source

| Key | Bibliography entry | Section or number cited | What the paper says about it | Verdict |
| --- | --- | --- | --- | --- |
| `kaneko` | Right. One version, 2 October 2026, "Preprint, not peer reviewed" | Right: section 6 and open problem 4 in section 7 | All quotes word for word. Signal, raw run and rates confirmed. Three places need to be fairer | **FIX** 9, 10, 11 |
| `sorkin` | Title and author right. Book details missing | p. 10 is right | Quote right. "he wrote" assumes gender. Section 5 credits Sorkin alone for the general 4D form | **FIX** 5, 12, 17 |
| `johnston` | Right | Section 3.3 is right | Quote right, but it's about D = 4 and the sentence before it is about D = 2 | **FIX** 6 |
| `thesis` | Right | Sections 3.8 and 7.2 are right | Supported | OK |
| `xds` | Right | None given (it's the last paragraph before the acknowledgements, p. 17) | Quote right. "massive" isn't in the source | **FIX** 3 |
| `tsil` | Right. arXiv only | Section IV A is right | Quote right, but the source gives three possible explanations and the paper gives two | **FIX** 4 |
| `canli` | Right. Version 2.3, 25 December 2026, is the newest | Open question 1 is right | Quote right and fair | OK |
| `kastrati` | Right. arXiv only | Section VI is right | Quote right. "asked for" is a bit strong | **FIX** 13 |
| `hk` | Right | Eq. 46 is right (arXiv version) | Supported. "small mass and short times" needs numbers | **FIX** 14 |
| `bhatt` | Right | Proposition 10.1 is right | It's proved for each term of the sum, not for the whole propagator | **FIX** 7 |
| `bn` | Right | Theorem 1.1(c) is right | Supported, with conditions the paper leaves out | **FIX** 15 |
| `hs` | Right | Section 2.3 is right | Supported | OK |
| Lifschitz and Pittel (1981) | Volume, page and year right (Crossref) | None given | Known not to be open to us | **NOT OPENED** |
| `pearle` | The journal title has no "A" | Section I is right | Reads as if both papers argue against all relativistic collapse models. They don't | **FIX** 8, 17 |
| `myrvold` | That's the arXiv title. The journal title is different | Section III is right (part B) | Same as `pearle` | **FIX** 8, 17 |
| `zanchin` | Journal details missing | Theorem 4 is Furstenberg's theorem, quoted in the appendix. The result is eq. (12) | Supported, for noise that depends on time only | **FIX** 17 |
| `pierrat` | Journal details missing | None given | Supported. The growing energy was shown earlier, by others the paper cites | **FIX** 16, 17 |
| `asl` | Right | None given | Supports the layered family. "Every causal set d'Alembertian" is too wide | **FIX** 2, 12 |
| `lp` | Right | Theorem 1.1 is right (eq. 1.4) | Supported | OK |
| `dlmf` | Right | Eq. 18.14.8 is right | Supported, with α = 0 | OK |

## The passages that support each citation

**Kaneko, zenodo.23091783**
- "This growth is much weaker when the interval-count weights are replaced by the continuum weight of each pair's volume […], which points to the fluctuations of the interval counts as the main contributor […] The comparison does not identify the mechanism." (p. 12)
- "The growth may combine residual modes of the averaged operator, amplification by the random weights, and transients of the finite region and the initial layer; we have not separated these contributions." (p. 12)
- "Whether the decay persists over longer times and larger regions is not settled by these simulations." (p. 12)
- Open problem 4 asks to separate those three causes "and derive its rate as a function of the smearing ϵ and of the region size, and its onset". (p. 14)
- Table 8: both stable kernels grow at ε = 0.1 and 0.3, and decay at 0.01 and 0.03. So "ε ≥ 0.1" and "ε ≤ 0.03" are right.

**Kaneko's code and raw run.** All the paper's descriptions hold.
- *Start.* `retard.c`: "phi(x) = 1 for t_x < t0 (initial layer)", then "solved element by element".
- *Signal.* `retard_analyze2.py`: "Central tube r < 0.4 min(t, T - t) + 0.3, time bins of width 0.2. Per sample: median of phi per bin […] Ensemble: mean over samples of the medians (signal)".
- *Volume weights.* `retard.py`: "no counting noise, only the noise of positions".
- *Raw run.* `retard_3000_0.03_16.npz`: ε = 0.03, three sprinklings, about 100,000 elements each. It's the only raw run in the record. There are seven windows.

Our own calculation from that file, as rates per ℓ_k:

| Weights | Layers | Their signal | Single elements, last 4 windows | Windows 4 to 6 | All 7 windows |
| --- | --- | --- | --- | --- | --- |
| Counts | 6 | −0.082 | +0.112, +0.153, +0.106 | +0.110, +0.110, +0.102 | +0.051, +0.060, +0.044 |
| Counts | 8 | −0.118 | +0.065, +0.103, +0.076 | +0.052, +0.064, +0.076 | +0.004, +0.009, +0.002 |
| Volumes | 6 | −0.207 | +0.090, +0.074, +0.071 | +0.075, +0.069, +0.060 | +0.035, +0.019, +0.019 |
| Volumes | 8 | −0.127 | +0.051, +0.053, +0.042 | +0.040, +0.046, +0.018 | −0.003, −0.012, −0.016 |

The paper's four ranges are right. But the choice of the last four windows does matter, so the paper should say so (fix 10).

**Sorkin, p. 10.** "it might be that the fluctuations in φ induced by those in (1) would remain small when averaged over many Planck lengths, so that the coarse-grained field would not see them. But if this is true, it remains to be demonstrated."

**Johnston, section 3.3**
- D = 2: "preliminary results suggest the fluctuations decrease as the density increases."
- D = 4: "we may very preliminarily say the fluctuations away from the continuum propagator are small for large density. These conclusions hold only for the small volumes considered in the simulations and further work is needed to check whether this behaviour holds for large density sprinklings into large spacetime volumes."
- "in 1+1 dimensions the propagator requires us to sum over chains" (3.2.1), and "in 3+1 dimensions the propagator requires us to sum over paths" (3.2.2), where a path is a chain of links. The weights ½ and −m²/ρ are eq. (3.31), and √ρ/(2π√6) is eq. (3.44). Eq. (3.42) takes ρ to infinity, as the paper says.

**Johnston's thesis.** Section 3.8: "we find that these fluctuations decrease as the density is increased." Section 7.2: "Calculating the variance of the causal set propagators and investigating how the variance behaves in the ρ → ∞ limit."

**X, Dowker and Surya, p. 17.** "Also, while our analysis has focused on the mean of the causal set Green function, we have not analysed the fluctuations. We hope to be able to address these issues in the future."

**Tsilioukas and others, IV A.** "Thirdly, the correlated variance grows faster than linearly (bottom panel), with e-folding times between 10 and 30 ℓ. The domain is too small to decide whether this is a transient, a diffusion or an instability of the retarded evolution." The quantity is the correlated part of the variance of the wave's *phase*.

**Canli, open question 1.** "What can be proved about a stable operator of the form (1) on a single sprinkled causal set?"

**Kastrati, VI.** "A useful next step would be a systematic comparison of variance, convergence rate, and finite-density bias between link-exponential kernels and earlier causal-set propagators."

**Hinrichsen and Kastrati.** Eq. (46) is G = a exp(L)(1 + (am²/ρ) exp(L))⁻¹ with a = ½e^γ. It comes from "the usual mass-scattering series", which is repeated insertion. Figure 4 is an average over 30 runs at ρ = 5000 and m = 5, up to τ = 2.

**Bhatt, Proposition 10.1.** "For every interior order L ≥ 2 and every ρ > 0, Var K_L(x, y) = +∞." The cause: "The divergent factor is the squared hop weight ∆u/∆v of a near-null link". K_L is one term of the sum.

**Balan and Ndongo, Theorem 1.1(c).** "If v₀(x) ≥ a > 0 for all x ∈ R, v₁ ≡ 0, b ≡ 0 and L_σ := inf |σ(x)/x| > 0, then there exists t₀ > 0 such that for any t ≥ t₀", the smallest E|u(t,x)|² is at least (a²/2) exp(L_σ (m₂/2)^{1/2} t). The proof ends "using Feller's renewal theory".

**Hossein and Starr, 2.3.** "Note that Lifschitz and Pittel in [9] proved that the logarithm of the 2nd moment for the sum of all increasing subsequences is 2√(2+√5) √n." We put weight +1 into the paper's formula for σ and got the same rate.

**Pearle, I.** "This amounts to infinite energy/sec-vol which, of course, is unacceptable. […] ergo, all momenta are produced in any frame. Thus, a viable theory must have strictly 0 energy production from the vacuum." The paper then builds a model that does this.

**Myrvold, III B.** "if there is any particle production from the vacuum at all, it cannot be kept finite […] The difficulty is the absence of finite invariant measures over the space of possible excitations."

**Zanchin and others, eq. (12).** "We will show (Theorem 4, Appendix) that in fact μ(q) is strictly larger than μ(0) […] which demonstrates that the presence of noise leads to a strict increase in the rate of particle production." The abstract adds: "at least if it is temporally uncorrelated".

**Pierrat and others**
- "the average Green's function oscillates in time with a constant amplitude", while there is "an average energy of the field growing exponentially at long times, which is consistent with previous works [15, 16]."
- In a second, "peculiar" regime the average grows too. So "calm averages with growing energy" is true of the usual regime, which is all the paper claims.

**Aslanbeigi, Saravani and Sorkin.** Eq. (3.1) defines the layered family, with "up to L_max neighbours". Appendix D gives the general smeared weights, and they match the paper's formula. It adds: "we have not proven here that the fluctuations of [the smeared operator] are actually damped."

**Last and Penrose, Theorem 1.1.** "Let f ∈ L²(P_η). Then" E f(η)² = (E f(η))² + Σ (1/n!) ‖T_n f‖².

**DLMF 18.14.8.** e^{−x/2} |L_n^{(α)}(x)| ≤ L_n^{(α)}(0), for 0 ≤ x < ∞ and α ≥ 0.

## Corrections

Old and new text are in LaTeX. Fixes 1 to 11 matter most.

### 1. Credit Shivangi Gupta (missing source)

[github.com/pikaism/Causal-set-wave](https://github.com/pikaism/Causal-set-wave), "Discrete d'Alembertian and Wave Propagation on a Causal Set: A First Numerical Study", last changed on 25 September 2026. Section 2.4 of the report steps a field forward in 1+1D with the sharp operator: "the field magnitude grew exponentially (from O(1) to O(10^25)) over a handful of time bins […] this recursion has no evident CFL-like stability parameter controlling the amplification of perturbations, so noise is amplified multiplicatively across the many 'generations' of causal depth in the set."

That's earlier than Kaneko, and it suggests a cause close to ours. It has no proof, no rate and no second moment, and we haven't tested their set-up. So we can't say it's the same effect.

- **Old (status box):** `The growth isn't our discovery: Kaneko~\cite{kaneko} saw it in simulations in October 2026 and asked for the reason.`
- **New:** `The growth isn't our discovery: Gupta~\cite{gupta} and Kaneko~\cite{kaneko} saw fields grow in simulations in September and October 2026, and Kaneko asked for the reason.`
- **Old (section 1):** `\textbf{So the effect is Kaneko's.`
- **New:** `\textbf{So the effect isn't ours.`
- **Add after the Kaneko item:** `\item \textbf{Gupta}~\cite{gupta} had stepped a field forward in $D=2$ with the unsmeared operator, and saw it grow ``exponentially (from $O(1)$ to $O(10^{25})$)''. The report suggests that ``noise is amplified multiplicatively across the many `generations' of causal depth in the set'', and cures it by changing the rule. We haven't tested whether this is the same effect.`
- **Add to the bibliography:** `\bibitem{gupta} S. Gupta, \emph{Discrete d'Alembertian and wave propagation on a causal set: a first numerical study} (25 September 2026, not peer reviewed), Section 2.4. \href{https://github.com/pikaism/Causal-set-wave}{GitHub}.`

### 2. "Every causal set d'Alembertian" is too wide

Boguñá and Krioukov (arXiv:2506.18745) have one that isn't built from layers of the past.

- **Old:** `Every causal set d'Alembertian with finitely many layers is covered, sharp or smeared~\cite{sorkin,asl}.`
- **New:** `Every d'Alembertian of the layered kind introduced by Sorkin is covered, if it has finitely many layers before smearing, whether it's sharp or smeared~\cite{sorkin,asl}. The local d'Alembertian of Bogu\~n\'a and Krioukov (\arx{2506.18745}) is built differently and isn't covered.`

### 3. X, Dowker and Surya

- **Old:** `wrote of their massive Green functions that ``we have not analysed the fluctuations''.`
- **New:** `studied the average of Green functions of this kind. They wrote that ``we have not analysed the fluctuations'', and that they hoped to.`

### 4. Tsilioukas and others

- **Old:** `saw the variance of a wave grow ``faster than linearly'' in $D=2$, and couldn't tell whether that was a transient or an instability.`
- **New:** `stepped a wave forward in $D=2$ with a smeared operator. The correlated part of the variance of its phase grew ``faster than linearly''. Their region was too small to tell whether that was ``a transient, a diffusion or an instability''.`

### 5. Sorkin's gender is assumed

- **Old:** `might keep the noise in the field small, he wrote, but`
- **New:** `might keep the noise in the field small, Sorkin wrote, but`

### 6. Johnston: two dimensions run together

- **Old:** `built massive propagators by summing over chains. Small runs suggested that the noise falls as the density rises, but ``further work is needed`
- **New:** `built massive propagators by summing over chains in $D=2$, and over chains of links in $D=4$. Small runs suggested that the noise falls as the density rises in $D=2$, and is small at high density in $D=4$. For $D=4$, ``further work is needed`

### 7. Bhatt: each term, not the whole sum

- **Old:** `showed that a massive spin-$\frac12$ propagator on a sprinkling can have the right average and an infinite variance.`
- **New:** `built a massive spin-$\frac12$ propagator on a sprinkling with the right average, and showed that every term in it after the first has infinite variance.`

### 8. Pearle and Myrvold

- **Old:** `used the infinite range of boosts against Lorentz-invariant collapse models. There it makes the rate of energy production infinite at once.`
- **New:** `used the infinite range of boosts to show that a Lorentz-invariant collapse model can't create any particles from empty space. If it did, the rate of energy production would be infinite at once. (Models that avoid this exist, Pearle's among them.)`

### 9. Kaneko: "found" is stronger than their words, and they named our cause as a candidate

- **Old:** `They found that noise in the interval counts was ``the main contributor'', but that the comparison ``does not identify the mechanism''. They asked for the mechanism, the rate and the onset as an open problem.`
- **New:** `Their comparison ``points to'' noise in the interval counts as ``the main contributor'', but ``does not identify the mechanism''. They listed amplification by the random weights as one of three possible causes, and asked for the causes to be separated, and for the rate and the onset, as an open problem.`
- **Old (section 5):** `This answers part of Kaneko's open problem. Random weights alone are enough, in mean square,`
- **New:** `This answers part of Kaneko's open problem. Of the three causes they suggested, amplification by random weights is enough on its own, in mean square,`
- **Old (`README.md` of this paper):** `showed that noise in the counts is the main contributor`
- **New:** `found signs that noise in the counts is the main contributor`

### 10. Kaneko's raw run: say what the other windows show

Kaneko's figure caption already explains a rise in the last window by "the narrowing of the diamond". The rise in single elements survives without that window, and the paper should say so.

- **Old:** `\emph{rises} in all three sprinklings, at $+0.11$ to $+0.15$ and $+0.07$ to $+0.10$. \lab{NUMERICAL}`
- **New:** `\emph{rises} in all three sprinklings, at $+0.11$ to $+0.15$ and $+0.07$ to $+0.10$. It falls at first, along with the average, so over all seven windows the rates are only $+0.04$ to $+0.06$ and about zero. Kaneko notes that the last window is noisier because the tube narrows. Without it, windows 4 to 6 give $+0.10$ to $+0.11$ and $+0.05$ to $+0.08$. \lab{NUMERICAL}`

For the volume weights, windows 4 to 6 give +0.06 to +0.08 and +0.02 to +0.05. All seven give +0.02 to +0.04 and −0.02 to 0.00. That's worth a short clause too.

### 11. Credit Khedayr for proving one of the averages stable

Kaneko's evidence for stability is numerical, and the paper says so: "it is not a computer-assisted proof". Khedayr's version 3 (10 December 2026) says: "The same proof, run unchanged on the six-layer kernel found numerically by Kaneko, shows that it is stable too". It also asks, as open question 4, "Can the operator be used for stable discrete evolution on sprinklings?"

- **Old:** `For Kaneko's two operators whose averages are stable, which have 6 and 8 layers, $s_*/2$ is 1.259 and 1.040.`
- **New:** `Kaneko found two operators, with 6 and 8 layers, whose averages are stable numerically. Khedayr~\cite{khedayr} has since proved it for the first. For these, $s_*/2$ is 1.259 and 1.040.`
- **Add to the bibliography:** `\bibitem{khedayr} A. M. Khedayr, \emph{A stable smeared causal-set d'Alembertian in four dimensions: computer-assisted proofs, curvature coupling and fluctuations}, version 3 (10 December 2026, not peer reviewed). \zen{25056533}.`

### 12. Section 5 has no citation for the general smeared weights

- **Old:** `Sorkin's smeared operators spread each layer over a longer length $\ell_k>\ell$.`
- **New:** `Smeared operators spread each layer over a longer length $\ell_k>\ell$. Sorkin~\cite{sorkin} introduced them, and the general form is in~\cite[Appendix~D]{asl}.`

The paper also never cites Benincasa and Dowker, Phys. Rev. Lett. 104, 181301 (2010), arXiv:1001.2725, the usual source for the 4D operator. Adding it would be normal courtesy. We didn't open it for this check.

### 13. Kastrati

- **Old:** `asked for ``a systematic comparison of variance'' between propagators of this kind.`
- **New:** `suggested ``a systematic comparison of variance'' between propagators of this kind as a next step.`

### 14. Hinrichsen and Kastrati: give the numbers

- **Old:** `The authors studied averages, at small mass and short times, where the growth is far too small to see.`
- **New:** `The authors studied averages, and their massive run has $m^2/\rho=0.005$ and $m\tau\le10$, where the growth is far too small to see.`

### 15. Balan and Ndongo: conditions

- **Old:** `proved exponential growth of the mean square at every noise strength.`
- **New:** `proved exponential growth of the mean square at every noise strength, for a field that starts at rest with a positive value everywhere.`

### 16. Pierrat and others: credit the earlier energy result

- **Old:** `are known for waves in media that vary at random in time~\cite{pierrat}.`
- **New:** `are known for waves in media that vary at random in time (\cite{pierrat}, and earlier work cited there).`

### 17. Bibliography details

| Entry | Old | New |
| --- | --- | --- |
| `sorkin` | `\arx{gr-qc/0703099}, p.~10.` | `In D. Oriti (ed.), \emph{Approaches to Quantum Gravity} (Cambridge University Press, 2009), 26--43. \arx{gr-qc/0703099}, p.~10 of the arXiv version.` |
| `pearle` | `\emph{A relativistic dynamical collapse model}` | `\emph{Relativistic dynamical collapse model}` |
| `myrvold` | `\emph{Relativistically invariant Markovian dynamical collapse theories must employ nonstandard degrees of freedom}` | `\emph{Relativistic Markovian dynamical collapse theories must employ nonstandard degrees of freedom}` |
| `zanchin` | `\emph{Reheating in the presence of noise}. \arx{hep-ph/9709273}, Theorem 4.` | `\emph{Reheating in the presence of noise}, Phys. Rev. D \textbf{57}, 4651 (1998). \arx{hep-ph/9709273}, eq. (12).` |
| `pierrat` | `random time-varying media}. \arx{2410.18576}.` | `random time-varying media}, Phys. Rev. Lett. \textbf{134}, 233801 (2025). \arx{2410.18576}.` |

## Claims about other people with no citation

- "Averaged over sprinklings, several of these rules agree with ordinary wave equations." Add `\cite{sorkin,johnston,asl}`.
- "Whether the noise on a sprinkling stays small has been an open question for as long as the rules have existed." The Sorkin item just below supports it for the wave operator. Fine as it is.
- "Sorkin's smeared operators": fix 12.
- "Johnston's claim is for the limit of infinite density" is right (eq. 3.42), and Johnston is cited nearby.

## Is it fair and respectful?

Mostly yes. The paper credits Kaneko early, uses "they", and quotes their own caution. Nothing reads as disrespectful. The points that could sting are covered by fixes 1, 8, 9 and 10. "He wrote", about Sorkin, is the only gendered word about an author.

## Anything from the last two weeks?

We searched on 27 December 2026: the arXiv API (nine queries for December), Zenodo (five queries for records dated in December), INSPIRE, GitHub repositories changed since 10 December, and one web search. We read titles, and opened the ones named here.

**We found no new paper that proves or measures growth of a stepped field on a sprinkling**, apart from Tsilioukas and others (21 December), which is already cited. Three recent records study the noise from applying an operator *once* at a point, which is a different question. One sentence citing them would help readers:

- S. Agnese, "Local Fluctuations of the Benincasa-Dowker Operator in Four-Dimensional Minkowski Spacetime", 25 December 2026, [zenodo.25634202](https://doi.org/10.5281/zenodo.25634202). An exact variance for the smeared 4D operator.
- A. M. Khedayr, version 3, 10 December 2026, section 9 (fix 11).
- A. Canli, "Fluctuations of the causal set d'Alembertian and action in regions with caustics", version 4.0, 25 December 2026, [GitHub](https://github.com/arhancanli/quantavane-causal-set-fluctuations).

**Suggested sentence:** "Others have computed the noise from applying such an operator once, to a given field [Agnese; Khedayr; Canli]. Here the noise feeds back."

**One older paper is worth adding too.** R. C. Dalang and C. Mueller, "Intermittency properties in a hyperbolic Anderson problem", Ann. Inst. H. Poincaré Probab. Statist. 45, 1150 (2009), Theorem 4.1. For a wave equation in three space dimensions with Gaussian noise, the even moments have an exponentially growing lower bound. We read the theorem in an earlier download of the authors' preprint, not the journal version.

## What we couldn't check

- Lifschitz and Pittel (1981) wasn't opened. We checked only what Hossein and Starr say about it.
- Journal versions weren't opened, so equation and section numbers are those of the arXiv versions.
- The GitHub repository that the paper says it couldn't open isn't named in the paper, so we didn't check that sentence.
- The paper's own numbers and proofs are outside this check, apart from the rates from Kaneko's raw run and the Lifschitz and Pittel rate.
