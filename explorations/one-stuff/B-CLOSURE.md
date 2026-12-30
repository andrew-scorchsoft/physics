# Route B: does matter fix gravity's rules?

D263 · 29 December 2026 · Claude Code agent, route B ("matter fixes gravity's rules"). No specialist has checked this.

**Short answer.** Not in the way we need. The method starts from a geometry with lapse and space already in it. It asks what equations that geometry may obey. For one shared metric it returns Einstein's equations, with $G$ and $\Lambda$ free. As soon as two kinds of matter see different metrics, it leaves an arbitrary function free. If matter's light cone is only approximate, it doesn't apply at all. It can't rule out the settling media of D259.

## The claim, and what it assumes

Düll, Schuller, Stritzelberger and Wolz ([1611.08878](https://arxiv.org/abs/1611.08878)) start from matter equations on a background tensor. They demand that matter and geometry evolve together between shared time slices. This gives linear, homogeneous equations for the gravity Lagrangian. The older version is by Hojman, Kuchař and Teitelboim (1976, read only through [Anderson](https://arxiv.org/abs/gr-qc/0511070)). Barbour, Foster and Ó Murchadha ([gr-qc/0012089](https://arxiv.org/abs/gr-qc/0012089)) start from space without spacetime.

| Item | Input or derived? |
|---|---|
| Geometry exists, and matter couples to it | **Input** |
| Lapse and shift | **Input.** They label slices of a spacetime already assumed |
| Same laws on every slicing | **Input**, and it does the work. Gomes and Butterfield ([2010.16199](https://arxiv.org/abs/2010.16199), §3.4) give a counterexample without it. The matter equations, "even Maxwell's", then "seem insufficient" to fix the geometry |
| Einstein's form of the equations | **Derived**, for one metric. KNOWN |
| $G$, $\Lambda$ | **Free.** "Undetermined constants of integration" (§V.A) |
| Gravity attracts | **Free.** The equations are homogeneous, so $-1/G$ solves them too. PROVED (one line) |
| One light speed for all matter | **Derived if** there is one metric and no extra field ([gr-qc/0012089](https://arxiv.org/abs/gr-qc/0012089), eq. 7.12). KNOWN |
| All matter falls alike | **Not derived.** Anderson: the approach "does not imply the equivalence principle" |

So the equal-energy test is passed only because one shared metric was put in. The route can't answer "matter makes its own rate of time".

## Result 1. Two species leave a free function

**Question.** The 2018 paper hopes that "at best, only a finite number of constants" remain. Its two-metric case is left as "an open problem". Schuller's 2020 review ([2003.09726](https://arxiv.org/abs/2003.09726)) asks for the size of the solution space, and says infinitely many constants would make a theory non-predictive in general.

**Answer: it's infinite. PROVED**, by a short argument.

1. Take a gravity Lagrangian with no derivatives, $C(\varphi)$. Their seven basic equations C1 to C7 shrink to twelve: $C\delta^\gamma_\mu+C_{:A}F^A{}_\mu{}^\gamma=0$ and $C_{:A}M^{A\gamma}=0$. C8 onwards contain only derivative or velocity terms, so they vanish.
2. These say that $C$ is a scalar density, blind to how the slice is tilted.
3. For two metrics, $\sqrt{-\det G_{ab}}\;f(\text{invariants of }G^{-1}H)$ solves them for any function $f$ of four variables.
4. The equations are linear, so this can be added to any other solution.

[`b_closure_count.py`](b_closure_count.py) rebuilds their printed coefficients $M$ (eq. 118) and agrees to $10^{-16}$. The rank is 12 out of 16 unknowns, which leaves four invariants. Trial functions pass and a non-covariant control fails.

| Background | Parts | Derivative-free invariants |
|---|---|---|
| One metric | 10 | 0, so only $\Lambda$ |
| Metric plus vector | 14 | 1 |
| Two metrics | 20 | 4 |
| Area metric (light splitting by polarisation) | 21 | 5 |

Any background with more than 16 parts has at least one, because changes of frame have only 16 parameters. The "10 or 11 constants" quoted for area metrics count one order of a weak-field expansion.

**How much is ours? Very little.** Damour and Kogan ([hep-th/0206042](https://arxiv.org/abs/hep-th/0206042)) had the four invariants in 2002. Alex and Reinhart ([1909.03842](https://arxiv.org/abs/1909.03842), Theorem 4) prove that the general covariant solution is an arbitrary function. Alex's [2022 thesis](https://inspirehep.net/literature/2127610), §3.4, writes free functions for two metrics, then says causality will shrink the space. We add that derivative-free terms already pass the canonical equations and don't touch the leading derivatives. We found no earlier statement of the count for area metrics.

**Caveat.** With two metrics the leading-derivative matrix is degenerate, so full causality needs a finer analysis. Demanding no ghost does cut $f$ to five numbers ([1109.3515](https://arxiv.org/abs/1109.3515)). If one species feels both metrics, a ghost returns ([1408.1678](https://arxiv.org/abs/1408.1678)).

## Result 2. Is there a forced clock effect?

There is a forced second field, but its range and strength aren't fixed. One number is. Suppose both backgrounds share a light cone and there is no ghost. With $Y$ the Yukawa factor $(1+r/L)e^{-r/L}$ for the force:

- like kinds pull with $1+\tfrac43\,(M_2^2/M_1^2)\,Y$
- unlike kinds pull with $1-\tfrac43\,Y$, whatever the strengths. Inside the range $L$ they repel.

This is KNOWN from mirror-matter work ([0902.0144](https://arxiv.org/abs/0902.0144)). Since $-\tfrac43$ can't be tuned away, composition tests limit the range directly ([`b_two_species.py`](b_two_species.py)). NUMERICAL, weak field:

| Which matter has its own metric | Data | Range must be below |
|---|---|---|
| Light | Cassini, via [1403.7377](https://arxiv.org/abs/1403.7377) | 87,000 km |
| Electrons | MICROSCOPE, [2209.15487](https://arxiv.org/abs/2209.15487) | 41 km |
| Electrons | 3-tonne uranium, [2405.10982](https://arxiv.org/abs/2405.10982) | **1.3 cm** |
| Nuclear electric energy (rough) | same | about 1 cm |

We found no earlier version of the last two rows, after a light search. They treat test bodies as pure elements, and ignore the ghost that electron and photon interactions would bring back.

**An escape.** If the two light speeds differ in empty space by a constant amount, the theory changes phase. The Yukawa term then disappears (0902.0144 §2, KNOWN), so the table doesn't apply. But a small mismatch $\delta$ is unnatural.

**PROVED lemma.** Let $V$ be a smooth symmetric function of the four eigenvalues of $G^{-1}H$, stationary at $(b+\delta,b,b,b)$. Then $\partial_0V-\partial_1V$ vanishes there, and also at $(b,b,b,b)$ by symmetry. By Rolle's theorem, $\partial_0^2V-\partial_0\partial_1V$ vanishes somewhere between. So that stiffness at the symmetric point is at most $2|\delta|\sup|V'''|$. A mismatch of $10^{-15}$ needs a potential that is nearly flat or changes shape very sharply.

## Result 3. An approximate light cone breaks the method

**Leading derivatives. PROVED.** Give matter $\omega^2=c^2k^2+a^2k^4$. For any $a\ne0$ the leading term is $a^2|\mathbf k|^4$, which isn't hyperbolic. The method's first condition fails, however small $a$ is.

**What closure asks of matter. PROVED** for free waves in flat space. Energy flux must equal $c^2$ times momentum density. For a wave their ratio is group speed times phase speed. So

$$v_g v_p=\frac{d(\omega^2)}{d(k^2)}=c^2\ \text{ for all }k\quad\Longrightarrow\quad\omega^2=c^2k^2+\text{constant}.$$

Closure needs the *exact* relativistic law, for every species. [`b_dispersion.py`](b_dispersion.py) checks the bracket with an $a^2$ term. The condition is usually credited to Dirac and Schwinger (not opened). We didn't search thoroughly for the wave form.

**What if it fails slightly?** For two light speeds in one metric, keeping all constraints gives

$$\nabla_i\!\left(N^2\,\delta\,P_2^{\,i}\right)=0,$$

with $P_2$ the odd species' momentum density. The size of $\delta$ cancels. A lump of that species can't move freely, even for $\delta=10^{-20}$. 

**But the repair is cheap. ESTIMATE**, ignoring mixing with the metric. Add a field that marks a preferred time, with stiffness $\beta M_{\rm Pl}^2$. It carries the mismatch and adds a velocity-dependent force of relative size $\delta^2v^2/\beta$. The limit $\alpha_2<2\times10^{-9}$ (1403.7377, Table 4) then needs only $\beta\gtrsim5\times10^{8}\delta^2$. For $\delta=10^{-15}$ that's $5\times10^{-22}$. Closure therefore tells an emergent theory to add one nearly invisible field, and little else.

## Does closure exclude D259's settling media?

**Only by assumption.** If the metric is the only gravitational field, closure gives Einstein's equations, and a medium that drags frames backwards is out. But any medium can be rewritten to look the same on every slicing, by treating its labels and preferred time as fields. Closure then holds and the drag stays wrong. The authors list this exit themselves: extra fields matter doesn't touch allow "arbitrary modifications" (§VI). Data exclude those media.

## Search

arXiv listings, INSPIRE (all 26 citers of 1611.08878), web and public Zenodo records, 29 December 2026. Not opened: Wierzba's two-metric proceedings paper, the unpublished Beier, Schuller and Wolz work, and Kuchař 1974. Not GitHub.

## What this leaves open

- Which demand on matter alone would force every species to share one metric? Closure assumes it, and D259's origin question turns on it.
- If matter and gravity both emerge from one medium, what makes energy flux equal momentum density, for every species, to the accuracy we measure?

## Verdict

**Dead as an origin of gravity or of clock rates. Mostly known as mathematics.**

- **Chance a further round gives something specialists would use: 6 out of 100.**
- **Best next calculation:** in a concrete lattice model with two species and one shared medium, compute energy flux minus $c^2\times$ momentum density at low energy. See whether interactions drive it to zero for both species, and how fast. That tests the only step closure needs and can't supply.
- **What would change our mind:** a matter-only condition that forbids a second metric, or a two-species model where full causality, not ghost-freedom, cuts the free function to a few numbers.
