# Which random spacetimes can supply a quiet field state?

[D132](../../DIRECTIONS.md#d132) and [D88](../../DIRECTIONS.md#d88) · 28 December 2026 · OpenAI Codex under Andrew Ward's direction. Research notes with written proofs and independent AI checks. **No specialist review.** The two investigations use different assumptions. [D121](../one-cause/README.md) found no common predictive mechanism. Nothing here changes that verdict.

## A positive answer to the existence question in D132

On a specified expanding de Sitter patch, the random order can supply a two-point function that tends to the usual Bunch–Davies vacuum for a free massless conformally coupled scalar. [Gravity 33 v3](../../papers/gravity/gravity-33/README.md) already showed that the web could accommodate a supplied vacuum. Here the algorithm never reads the target two-point function. The choice of algorithm still matters.

**What changes for someone doing a calculation?** Given a finite order, count each point's predecessors. Divide by the standard deviation of those counts, multiply by $-1/3$ and exponentiate, with a floor of $1/(N+1)$. Put these weights on both sides of the commutator times $i$. Keep the positive eigenvalues and undo the weights. This gives a state at finite size. On the growing regions specified in [the proof](COUNTS.md), it has the right limit. Setting all weights to one fails on those same regions.

**What makes a clock possible on the whole patch?** A single point has infinitely many predecessors. But two points disagree on only finitely many of them. Subtract the counts of the two disagreements. These signed integers add consistently and, after rescaling, track elapsed cosmic time on the regions needed for a fixed test. [Use them](CLOCK.md) to divide the web into intervals, purify within each interval, restore the commutators across the cuts and average over where the cuts start. This gives a global, generally mixed state with finite point values and the symmetries of the flat slices. There is no time label, embedding or Hubble rate in the rule. It still uses a density, a reference length, a chosen partition prescription and access to the full order.

Neither proof establishes local preparation, a unique vacuum, a Hadamard property at finite density, or pointwise convergence. We compare **each fixed smooth compact test pair in mean absolute error** as density increases. No uniform claim about arbitrarily sharp measurements follows. G33's flat obstruction takes long durations at fixed density and concerns homogeneous states or averages over positions. It survives.

## Tests that separate the proposals

| Question | What survived |
|---|---|
| Does the finite weight follow from the web uniquely? | **FALSE.** With coefficient $\lambda$ replacing $1/3$, the conformal limit holds for each fixed $\lambda>1/6$. At equality the state remembers how the two boundaries moved. Below it some smooth variances diverge in probability. See [finite orders](COUNTS.md) and [extensions](DETECTOR.md). |
| Does the original regulator window suffice? | **FALSE without control of the past cutoff.** On full spatial slices, take $\epsilon\to0$ at the future end, $T\to\infty$ at the past end and $b\to\infty$ as defined below. [The continuum test](BLIND-PAST.md) is **if and only if** $T/\sqrt b\to\infty$. There are [controlled web limits](PAST.md) on both sides. |
| Is accelerated expansion the criterion? | **FALSE.** At fixed density, finite past degree in 4D flat FLRW is equivalent almost surely to $\int R^2 a(\eta_x-R)^4\,dR<\infty$ over conformal lookback. For $a=(1+R)^{-p}$ it requires $p>3/4$. All $0<p\le1$ in this example accelerate throughout an infinite cosmic past. Those below 1 violate null convergence. Finite mean can also differ from almost sure finiteness. See [geometry](GEOMETRY.md). |
| Is a finite response necessarily the right one? | **FALSE.** Even when link noise dies away, the plain link rule has the known focusing error. Matching the conformal commutator on every short null segment in smooth flat FLRW requires constant Hubble rate, including zero. A state cannot change its commutator. This tests a propagation rule on a given metric. No Friedmann equation or expansion history was derived. |
| Would an observer see the difference? | **Conditional calculation.** For centred quasifree states with ideal joint cosine effects, [a million spacelike readings](DETECTOR.md) separate the finite-order regimes with limiting error at most 1.625%. All can signal a common collector. No density of onset, local instrument, energy cost or sky prediction is established. [D169](../../DIRECTIONS.md#d169) remains open. |

In [the original candidate](../no-shared-vacuum/quiet-vacuum/REPORT.md) $a$ is a point variance, distinct from the scale factor. With physical density $\rho_{\rm phys}$, put $n=\rho_{\rm phys}/H^4$, $\alpha=a_{\rm phys}/H^2$, $b=n/(2\alpha)$ and measure $T,\epsilon$ in conformal radius units with the reference epoch fixed. Then $n^{3/4}\ll\alpha\ll n$ means $1\ll b\ll n^{1/4}$. At fixed $b=4$ the old run tests neither endpoint of the conjecture. The unpurified formula itself has zero real correlation for strictly timelike pairs. They cannot share a past link.

For example set $b=n^\gamma$ with $0<\gamma<1/2160$ and take $1/\epsilon=T$. With $T=b$ the purified slab converges. With $T=\sqrt b$ it fails on fixed smooth tests despite the same density and regulator. The web error relative to the continuum slab is bounded by $C_{f,g}R^{27}n^{-1/80}(1+\log n)$ for the comparison in [BLIND-PAST](BLIND-PAST.md), $R=\max(2,b,T,1/\epsilon)$. These exponents are sufficient estimates. They give no useful practical density and no answer for the entire proposed range of powers.

## The D88 filter fails a stability test

[Gravity 23](../../papers/gravity/gravity-23/README.md) and [the sound-cone referee](../joining-up/way-out/REFEREE-SOUND.md) left a causal response that suppresses fast pairs without braking a steadily moving subsonic mass. The issue is what happens when the source also feels the returned field.

* **[An explicit feedback instability](MEDIUM.md).** Positive-energy waves on half-lines implement the individual stages. The one-way cascade needs a controller to balance their work. For every sound speed strictly between zero and light speed, the exact scalar multiplier applied to the universal linear Einstein response has conservative loads with exponentially growing modes at arbitrarily weak coupling. One argument splits the light pole. A shear mode also grows away from it. The Maxwell calculation checks a local coupling. Background stress, damping and finite size preclude inferring an instability in an actual star.
* **[An obstruction with a preferred frame](LOOPHOLES.md).** On a passive diagonal stress channel with finite nonzero total oscillator strength, independent classical record noise and free Maxwell coupling to arbitrarily high invariant mass, the first-order photon count diverges even at bounded spatial momenta. This allows memory. The [necessary high-frequency tail](SPECTRUM.md) is stronger under the listed regularity assumptions. The integrated strength up to frequency $Y$ must grow asymptotically linearly in $Y$ for a finite count.
* **A counterexample keeps the scope narrow.** A positive continuum can give zero minimum glow at high boosts on any preselected bounded mass band. Its infinite-strength version has an integrable minimum on all timelike momenta. We have no physical instrument attaining that minimum together with a complete tensor response, finite gravitating stress and stable backreaction. Correlated noise, joint jumps, partial entanglement and actual field receivers each require their own assumptions. See [the alternatives](LOOPHOLES.md) and [review](MEDIUM-REVIEW.md).

These results restrict specified classical models. They do not imply quantum gravity. We found no common mechanism with D132 and have no experimental forecast for either project.

## Evidence and reproducibility

The review links here supersede the “pending” labels on the contemporaneous proof notes. We have preserved the checked text. The review of CLOCK uses $C_D$ for the spatial support exponent, chosen after fixing the lengths in the projection approximation. In the finite-memory observation in LOOPHOLES take spatial reflection symmetry or compare opposite wave vectors as in the review.

| Work | Independent checks |
|---|---|
| Predecessor weights, modes and finite matrices | [Independent calculation](DETECTOR.md), [proof audit and frozen tests](VACUUM-REVIEW.md), [review of extensions and detector](GEOMETRY-REVIEW.md) |
| Original purification and cutoff | [Blind continuum derivation and small powers](BLIND-PAST.md), [power review](POWER-REVIEW.md), [graph checks](VACUUM-REVIEW.md) |
| Infinite-order clock | [Independent reconstruction and earlier clock work](CLOCK-REVIEW.md), [second audit](CLOCK-AUDIT.md) |
| FLRW criteria | [Independent derivation and checks](GEOMETRY-REVIEW.md) |
| Backreaction, response tails and counterexamples | [Independent stress test and review](MEDIUM-REVIEW.md) |

Run from the repository root with Python, NumPy, SciPy and mpmath.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -W error explorations/quiet-tests/counts.py
python -W error explorations/quiet-tests/clock.py
python -W error explorations/quiet-tests/past.py
python -W error explorations/quiet-tests/medium.py
python -W error explorations/quiet-tests/checks.py
~~~

The numerical controls test formulas and the [precommitted thresholds](BENCHMARK.md). They do not simulate the enormous orders in the proofs. A rerun of the older G33 referee script gave a quadrature subdivision warning. Its calculation of the smaller root by subtraction loses precision. At density 0.1 it returned 1.663168 mean past links. [checks.py](checks.py) rationalises that root and separately uses the analytic radial integral, giving 1.664177. This affects a numerical check only. No manuscript has been changed.

## Prior work and what remains open

See [the final priority audit](FINAL-PRIOR.md), [vacuum literature](VACUUM-PRIOR.md), [clock literature](CLOCK-REVIEW.md), [geometry](GEOMETRY.md) and [classical models](MEDIUM-PRIOR.md). The second search on 28 December 2026 included the actual statements, using predecessor weighting, relative past volume, Riccati purification, spectral mass, Gertsenshtein conversion and preferred-frame instability in indexed literature including arXiv, Zenodo and GitHub. Access gaps remain. We found no earlier example of these complete constructions. No priority guarantee follows. The volume clock, generalised SJ algebra, passive sum rules, conformal transport issue and wave mixing all have precedents.

In particular [Noh and Hwang, pp. 2–3](https://arxiv.org/pdf/2310.04150) discuss a magnetic background and a tachyonic term. The calculation here concerns complex splitting at fixed nonzero wave number from the slow-sound multiplier. It retains the local metric contact term in the electric example. The spectral inversion in SPECTRUM is a standard Stieltjes argument, compare [Langer and Woracek](https://www.cambridge.org/core/journals/proceedings-of-the-royal-society-of-edinburgh-section-a-mathematics/article/karamatas-theorem-for-regularized-cauchy-transforms/ABA8623327863300AD92FA45C94E2CC5).

**Most useful next test.** Try to remove the cuts before increasing density. The infinite order gives a different graph-domain problem because the future of a point need not be sparse. Control compact sources with cancelled outgoing traces and see whether the links preserve those cancellations. Two fixed smooth quadratures with a persistent excess would refute convergence for a proposed schedule. A nontrivial limit here would still need a physical reason to choose it. In the classical problem, try to complete the positive oscillator example with an independent record and a stress tensor. Check its energy and its poles before comparing with observations.

The vacuum work warrants a consolidated specialist manuscript after the outstanding priority checks. We have kept the proof records together here. Neither investigation reaches the project's unification goal.
