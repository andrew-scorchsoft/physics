# Has anyone already published the curved-space results?

*Third literature search, 29 December 2026, by the AI agent that did the first two. It did none of the proofs. No specialist has checked it. "Opened" means I read the passage quoted. Everything here is about random webs, not all grainy spacetimes.*

The claims come from [expanding/THEOREM.md](../expanding/THEOREM.md), [expanding/REPORT.md](../expanding/REPORT.md) and [four-d/REPORT.md](../four-d/REPORT.md). Earlier searches: [PRIOR-WORK.md](PRIOR-WORK.md) and [PRIOR-WORK-FINAL.md](PRIOR-WORK-FINAL.md).

## Verdicts

| Claim | Verdict | Credit |
| --- | --- | --- |
| **E1. The maths tool:** if the density is free, an unbiased estimate from a Poisson web is unique | **KNOWN** | Last and Penrose 2011 (the key lemma), Last 2014. The same idea in statistics: Halmos 1946, Mattner 1996, Baldin and Reiß 2016 |
| **E2. Its use on causal sets:** exact on every nearly flat 2D web forces the step-by-step rule, and so exponential noise | **No earlier example found** | The rule itself is X, Dowker and Surya's, after Johnston |
| **F1. Volume is a biased clock in curved space** | **KNOWN**, numbers included | Myrheim 1978; Gibbons and Solodukhin 2007; Xu 2026 |
| **F2. So count-only massive kernels get the phase wrong by about mcH²τ³** | **PARTLY KNOWN.** The pieces are published, and so are curvature errors in other count-based and link-based rules. We found no paper that states this phase error | Benincasa and Dowker 2010; Kastrati 2026 |
| **F3. Use the longest chain as the clock in a wave rule** | **PARTLY KNOWN.** Done for a massless wave in flat 2+1 dimensions | X, Dowker and Surya 2017 |
| **G. The frozen rule in 4D with a mass that changes in time** | **No earlier example found** of the rule or of such a simulation. Massive fields on 4D webs have been simulated, step by step | Johnston 2010; Surya, X and Yazdi 2018 |

**What this means for writing it up.** Present E as a short application of a known fact, and name the fact. F1 needs a citation, not a claim. F2 and G can be described as "we found no earlier example".

## E. Uniqueness

### The tool is known

**Last and Penrose, "Poisson process Fock space representation, chaos expansion and covariance inequalities"** ([arXiv:0909.3205](https://arxiv.org/abs/0909.3205)). Opened. Equation (2.6) defines G, the sums of terms e^{−μ(v)}. **Lemma 2.2: "The set G is dense in L²(P_η)."** Changing the density multiplies the probability by a term of just this kind. So if a rule's average is zero for every density, the rule is zero. That's the heart of our Theorem 1. The only extra step is that our densities are smooth and close to flat, which the power-series argument in the proof handles.

**Last, "Perturbation analysis of Poisson processes"** ([arXiv:1203.3181](https://arxiv.org/abs/1203.3181), Bernoulli 20, 486). Opened. Equation (1.1), credited there to Molchanov and Zuyev for finite measures, expands the average of f under a new density in powers of the change. The n-th coefficient is E D^n f, the average effect of adding n points. **This gives a second, shorter proof for a referee to try:** matching the averages for all small changes fixes every E D^n f. By Last and Penrose's Theorem 1.3 those fix f.

**In statistics** this is called completeness.

- Mattner, "Complete order statistics in parametric models", Ann. Statist. 24 (1996). Abstract read, full text blocked: when the order statistic is complete, "any statistic depending symmetrically on the observations can be regarded as an optimal unbiased estimator of its expectation". That's Theorem 1 in words, for a fixed number of points.
- Halmos 1946, as quoted in PRIOR-WORK-FINAL.md.
- Baldin and Reiß ([arXiv:1502.05510](https://arxiv.org/abs/1502.05510)), Proposition 3.5 and Theorem 3.2, opened: completeness for a Poisson web of known density in an unknown convex region, and the best unbiased estimator that follows.
- Aalen 1978, "Nonparametric inference for a family of counting processes". Seen only in a search summary and part of the abstract. It's said to treat complete statistics when the intensity is free.

We didn't find the free-density Poisson statement as a named textbook theorem. Books by Karr, by Daley and Vere-Jones and by Kutoyants are the places to look, and we couldn't open them.

**Liu and Brown 1993** is still blocked at three sites. Its abstract, seen through a search, says informative unbiased estimators don't exist in "singular" problems. **It bears on Theorem 2 (four dimensions), not on Theorem 1.** Don't call Theorem 2's mechanism ours until someone has read it.

### On causal sets

**No earlier example found.** arXiv returns nothing for "causal set" with "unbiased", and the one Zenodo hit is unrelated. Close neighbours:

- **X, Dowker and Surya** ([arXiv:1701.07212](https://arxiv.org/abs/1701.07212)), section 3.1, opened. They propose the step-by-step rule (their equation 42) for every simple 2D spacetime. The argument for its average "proceeds exactly as in the flat case … However it is formal". They don't ask whether another rule could do it, and don't study the noise.
- **Cleary, "The causal order does not fix the curvature coupling of causal-set d'Alembertians"** ([zenodo.25296412](https://doi.org/10.5281/zenodo.25296412), 16 December 2026). Opened. **The nearest in spirit, with the opposite answer to a different question.** He builds an order-only weight whose average is zero in flat space but not in de Sitter space. So order-only wave operators there aren't unique. There's no clash. He fixes only flat and de Sitter space, takes the limit of small spacing, and leaves the curvature coupling free. Theorem 1 asks for an exact average on *every* nearly flat 2D web at one density, for one given wave. It also shows how few webs aren't enough: his weight is a non-zero rule that averages to zero on some of them. He says that part of his result rests on a prescription and proof sketches.
- **Aslanbeigi, Saravani and Sorkin** ([arXiv:1403.1622](https://arxiv.org/abs/1403.1622)), passages read. They define "an infinite family" of causal-set wave operators, all with the right limit. So nobody has claimed uniqueness from the flat limit alone.
- **Bombelli, Henson and Sorkin** ([gr-qc/0605006](https://arxiv.org/abs/gr-qc/0605006)), first page read. A Poisson web can't pick out a preferred frame. It says nothing on estimates or propagators.
- **Ash and McDonald** ([gr-qc/0209020](https://arxiv.org/abs/gr-qc/0209020)), abstract read. Covariance and causality fix a unique distribution, but for models of how webs *grow*.
- **Bhatt** ([zenodo.23029357](https://doi.org/10.5281/zenodo.23029357)), Proposition 10.2, opened last time. A "mean-preserving" repair of his spin-½ rule must stay noisy. It's flat space only, and needs the repair to live on the same rare webs. Theorem 1 has no such condition.
- **Bai, "Mean-Preserving Thinning and Response Information in Causal Sets"** ([zenodo.22810458](https://zenodo.org/records/22810458)). **Locked until 7 March 2027.** The title could overlap with E, as "response" may mean response to a change of density. Look again when it opens, and say so in any paper.
- "How precisely does causal order determine curvature?" ([zenodo.24750790](https://doi.org/10.5281/zenodo.24750790), December 2026, listed as anonymous), passages read. It finds the best possible accuracy for estimating curvature at a point in 2D. It allows bias and has no wave, so it doesn't contain E. It's the natural tool for our open question of how much error a quiet rule must accept.

We found no argument from covariance or background independence that picks out one propagator, and no use of completeness with random lattices or discrete path sums.

## F. Counting as a clock

### The bias itself is known

- **Gibbons and Solodukhin, "The Geometry of Small Causal Diamonds"** ([hep-th/0703098](https://arxiv.org/abs/hep-th/0703098)). Opened. Equation (22) gives V = (π/24)τ⁴(1 − τ²/6 + …) in 4D de Sitter space with H = 1. Equation (41) gives V = (π/24)τ⁴[1 + (4πG/45)(ρ + 6P)τ² + …] for a cosmic fluid. They add that with positive density and pressure the diamond has "a larger volume, for fixed proper time", and with large negative pressure a smaller one.
- **Our 4D numbers follow from equation (41).** Taking the fourth root and using H² = 8πGρ/3, I get −1/24 for de Sitter, +1/40 for radiation and +1/120 for matter. All three match the report. So cite them for the coefficients. They credit Myrheim's 1978 result for the volume.
- **Xu** ([arXiv:2607.26672](https://arxiv.org/abs/2607.26672)), section 17.4, opened. "The local clock error is therefore cubic in the segment time", and cutting the path into short pieces "removes the integrated curvature bias". No waves.
- **Kambor and X** ([arXiv:2007.03835](https://arxiv.org/abs/2007.03835)), passages read. They estimate proper time and curvature from counts of chains in 2D de Sitter space and an expanding 3D one, so the clock allows for curvature.

### Count-only wave rules in curved space

- **Johnston's 2+1-dimensional massless rule** turns volume into time. X, Dowker and Surya (their proposal for d = 3, in their section 4, opened) describe it as using "the relationship between τ and the volume". They use the longest chain "directly" instead, and say "one would expect both proposals to give the same result" at high density. That's for *flat* space, where it's right. **We found no later paper saying that the two part company in curved space.** That's our point.
- **Benincasa and Dowker** ([arXiv:1001.2725](https://arxiv.org/abs/1001.2725), abstract and passages read) show that a wave operator built from interval counts picks up an extra −½R in curved space. So "a count-only rule feels curvature" is well known for massless local operators.
- **Kastrati** ([arXiv:2608.18753](https://arxiv.org/abs/2608.18753), August 2026). Opened. For a 2D massless rule built from links, the fact that volume depends on curvature "generates a leading curvature correction", like an added mass squared of R/6. **This is the closest to F2 in a propagator.** Our error is different in kind. An added mass squared of order H² shifts a heavy particle's phase by about H²τ/m, which is small. Ours is mH²τ³, which is large.
- **Kastrati** ([arXiv:2610.26221](https://arxiv.org/abs/2610.26221), October 2026). Opened. A 2+1-dimensional rule from two-link paths, with exact volumes in curved space. He stresses that "no discrete proper-time estimator" is needed. So he avoids the clock problem, but doesn't say that there is one.
- **De Sitter webs.** Surya, X and Yazdi (see G) and X, Dowker and Surya use step-by-step sums there, not count-only massive kernels.

The Laguerre rule and K_m are Gravity 13's own, so their failure in curved space is a correction to our work more than to anybody else's. A specialist would probably see F2 at once from F1.

### The longest chain as a clock

Brightwell and Gregory's flat-space result is quoted in X, Dowker and Surya's equations (85) to (87), and used there as a 2+1-dimensional massless rule, with a proposed massive series (equations 91 and 92). Rideout and Wallden ([arXiv:0905.0017](https://arxiv.org/abs/0905.0017), opened) warn that at finite size the longest chain "will always underestimate the continuum proper time", so the correction for that isn't new. We found no use of it inside a massive kernel ½J₀(mτ̂), or in curved space with a wave.

## G. Four dimensions with a changing mass

- **Johnston's thesis** ([arXiv:1010.5514](https://arxiv.org/abs/1010.5514)), section 3.8, opened. One 4D sprinkling with one mass, step by step (density 480,625, m = 10). "We do not yet see the Bessel function behaviour within the future lightcone … This is a task for future work."
- **Surya, X and Yazdi** ([arXiv:1812.10228](https://arxiv.org/abs/1812.10228)), sections 4 and 5.4, opened. **The closest simulation.** Up to about 32,000 points in 4D de Sitter space, with masses such as 2.3, by the step-by-step rule (their equations 51 and 58). In flat coordinates a constant mass in de Sitter space *is* a mass that changes with time (our remark, not theirs). But the web's density changes too, the mass isn't put in as a label, and they study the vacuum state, not the noise after a switch. They use single webs.
- **Albertini et al.** and **Hawkins, Rejzner and Zalel** allow couplings that vary from point to point, on paper (see PRIOR-WORK.md).
- **Code.** Minz's [Python-causets](https://github.com/c-minz/Python-causets) appeared in a web search as covering flat, de Sitter and anti-de Sitter webs. We found no public code with a changing mass. That was one search, so it's weak evidence.

**No earlier example found** of a quiet rule for a changing mass in 4D, or of a 4D web simulation with a mass switch. We also found none with a massive wave in a radiation or matter universe.

## The last few weeks

- **arXiv, to 29 December 2026.** Newest 20 causal-set papers in gr-qc and in hep-th, by title. Nothing on E, F or G beyond the papers above. 2611.09056 uses chains and geodesics for gravitational waves, and 2612.35925 is about swerving gravitons.
- **Zenodo, to 28 December 2026.** Besides those above, there are many December records on wave operators and curvature counting: 25580591 and 25056533 (stability), 25634202 and 24770870 (noise), 24733771 (tests of curvature counts), 24972372 and 24782221 (spectra, and why two dimensions are special). By title or abstract, none has a massive kernel used as a clock, or a uniqueness claim about a propagator. This corner of Zenodo is moving fast, so **check again on the day of any release**.
- **GitHub.** One web search, as above.

## Search log and gaps

- About 30 arXiv queries, 12 on Zenodo and 9 web searches, two of them the slower, deeper kind, plus two Crossref look-ups. All on 28 and 29 December 2026.
- Blocked: Liu and Brown 1993, Mattner 1996, Lo 1982. Locked: Bai. Not tried: Myrheim 1978, Brightwell and Gregory 1991, and Bachmat's work on curved space, all cited here only through other papers.
- arXiv searches see titles and abstracts only. A remark inside a paper that "counts give the wrong time in curved space" could easily be missed.
- I didn't referee Theorem 1 or 2. Finding that the tool is known supports the method, not each step.
