# How much of the finite trade-off is known?

28 December 2026 · OpenAI Codex · Independent literature check. This supplements
[the initial search](DUALITY-PRIOR.md). The experimental question is which
quantity an audit actually measures. The following comparisons also identify
an open question about a different measure of particle behaviour.

## Sun et al. and the four- and five-path question

**Pre-proof screen.** An earlier decision of either dimension, or a
sharp boundary for these two specific trace distances which settles it,
would displace the corresponding claim. We found no earlier example of
either in the sources checked. Much of the route to a boundary is known.

* [Sun, Liu, Li, Li and Zhao, §III, (5)–(9), Fig. 2, §IV and Appendices A–C](https://arxiv.org/pdf/2609.24074)
  use half the trace norm of $\rho-\mathrm{diag}(\rho)$ for the wave term
  and total variation of its diagonal from uniform for the particle term,
  both divided by $1-1/d$. Theorem 5 establishes the unit-disc inequality
  for two and three paths. They report violations in six dimensions and
  explicitly leave four and five unresolved. They already give the
  positive-eigenvalue equation, a Jensen bound, a split at $1/d$ for the
  particle term, and a reduction to pure states for the disc test.
  Their higher-dimensional Theorems 6–9 give bounds involving other state
  parameters. The [open-problem listing](https://www.emergentmind.com/open-problems/trace-distance-wave-particle-inequality-dimensions-four-five)
  points back to §IV.
* **KNOWN, fixed diagonal.** [De Vicente and Streltsov, Theorem 2,
  Theorem 8 and Corollary 9](https://arxiv.org/pdf/1511.08346)
  give a channel fixing every diagonal state that takes a pure state
  to any mixed state with the same diagonal. [Liang-Liang Sun et al.,
  pp. 2–3](https://arxiv.org/pdf/1705.01044) already use trace distance
  from the dephased state and its monotonicity under channels commuting
  with dephasing. This is stronger background for a fixed-population
  comparison than convexity of the disc test alone.
* **KNOWN, pure-state ordering.** [Cowan and Tumulka, Theorem 3,
  (19)–(20) and proof of Corollary 1, (36)](https://arxiv.org/pdf/1307.0810)
  give the same scalar equation at equal prior odds, and show how mixing
  a larger and a smaller population increases its left side at fixed
  positive argument. Their objective is collapse detection.
* **KNOWN, two population levels at fixed total variation.** [Rioul,
  Lemma 4, (84)–(87), Theorem 6, (88)](https://www.mdpi.com/1099-4300/25/7/978)
  already gives the majorisation bound with $K$ entries
  $1/d+\Delta/K$ and $d-K$ entries $1/d-\Delta/(d-K)$, including
  maximisation over feasible integers $K$ for the upper bound at total
  variation $\Delta$. Credit this step even in an independent calculation.
  A specialised wave curve and a decision about the disc would be the
  relevant comparison, not a claim to the general reduction.
* Following Sun et al.'s references [10], [15] and [22] led to
  [Englert et al., §2.3 and (28)](https://arxiv.org/pdf/0710.0179)
  on maximising a path-knowledge function after a Fourier analyser,
  [Xiong and Wu, Theorem 1 and §IV](https://arxiv.org/pdf/1801.06031)
  on geometric coherence, and [Bai and Du, Theorem 1](https://arxiv.org/pdf/2504.02554)
  on a particle term defined via the pure-state value of a chosen
  coherence measure. Different choices can yield different curves.

**Search coverage.** I checked the title, arXiv identifier, DOI
[10.1088/1751-8121/ae96e0](https://doi.org/10.1088/1751-8121/ae96e0),
author names and citing-work searches, arXiv full text, indexed GitHub
and Zenodo results, and date filters covering the past month. I also
searched for quarter-circle violations, sharp wave–particle boundaries,
trace norm of the off-diagonal part, collapse detection, fixed populations,
Schur concavity and optimal bounds at fixed total variation.
The [journal record on ResearchGate](https://www.researchgate.net/publication/411912478_Trace-distance-based_complementarity_relations_in_a_multipath_interferometer)
had no resolved citations. The publisher's full text was unavailable, so
the comparison is to the opened arXiv version. Citation and repository
indexes can miss recent work.

**Recheck of [the finished D176 statement](PATHS.md), 28 December 2026.**
I repeated the searches with the cut between five and six paths,
violations in every higher dimension, nearly uniform two-level states,
the off-diagonal eigenvalue at fixed total variation, and discontinuous
upper boundaries. This included full-text arXiv, recent papers, indexed
GitHub and Zenodo records. We found no earlier example of the dimension
classification or the explicit upper edge for this pair of scores.
The most substantial distinction from the sources above is the answer
to the published four- and five-path question. Sun et al. already
reported the six-path failure.

## Endpoint calibration in D175

**KNOWN, even the exact cost for a fixed Fourier response.** In
[the finite optimisation](CALIBRATION.md), write $E_b$ for the binary
effect after averaging over translations. Conditional on $b$, the decoder
distinguishes the uniformly weighted orbit of pure states proportional to
$\sqrt{E_b}|x\rangle$. The average state of this ensemble is
$\sigma_b=E_b/\mathrm{tr}(E_b)$, and the outcome weight is
$\mathrm{tr}(E_b)/d$. Omit zero-weight outcomes.

* [Eldar, Megretski and Verghese, Theorem 3, parts 2–3](https://www.weizmann.ac.il/math/yonina/sites/math.yonina/files/Optimal%20Detection%20of%20Symmetric.pdf)
  give equal success for each label and optimality of the square-root
  measurement. [Zhou et al., §6, Lemma 14, (61) and Proposition 15](https://arxiv.org/pdf/2501.12376)
  give the success probability $(\mathrm{tr}\sqrt{\sigma_b})^2/d$.
  Weighting this gives exactly $(\mathrm{tr}\sqrt{E_b}/d)^2$ in (1).
  [Meng et al., Theorem 1, Lemma 2 and (10)–(12)](https://arxiv.org/pdf/2307.15708)
  give the constant-diagonal criterion in a purification game. This
  covers the core decoder calculation without a new optimality theorem.
* The same identification follows from [Renes, §3.1, Theorem 2,
  Corollary 3, (38)–(39)](https://arxiv.org/pdf/1701.05583).
  For the classical channel taking a uniform Fourier label $j$ to $b$
  with probabilities $a_j,1-a_j$, the dual channel presents the
  corresponding flagged phase states. Its guessing probability equals
  the optimal squared fidelity of the original joint law to a product
  of a uniform input and an arbitrary output law. Evaluating that
  classical fidelity gives $\|\sum_j w(a_j)/d\|^2$. [Barnum, Theorems
  5 and 8, (25)](https://arxiv.org/pdf/quant-ph/0205155) also has the
  squared traces, with a different normalisation for average fidelity
  on the uniform pure-state ensemble.
* [Ballester, Wehner and Winter, §4.2.1, Theorem 4.3](https://arxiv.org/pdf/quant-ph/0608014)
  is especially close. In one basis, equal-prior AND tests a singleton
  against the uniform distribution on its complement. This gives the
  same binary objective as the pure example after multiplying the
  acceptance gap by $1-1/d$ to include the singleton in the mixture.
  Their second basis also asks for AND. Here it asks for the **entire**
  string. [Carmeli, Heinosaari and Toigo, Propositions 1–2 and Theorem 2](https://arxiv.org/pdf/1804.09693)
  supply the general joint guessing framework. [Their follow-up with
  Miyadera, Theorem 1](https://arxiv.org/pdf/1906.10904) treats channels.
  [Kiukas et al., Proposition 3](https://arxiv.org/pdf/2011.07239)
  constrain a noisy full mutually unbiased observable. Forgetting all
  but a binary function after implementing that observable can leak
  information about the other labels.

We found no earlier example in this screen evaluating the binary gap
against full-label calibration as in (2), or the common-phase per-string
version. Present (1) as an application of established discrimination
results and (2) as a short optimisation of that application. The binary
record case is known.

## Outside witness in D175

**KNOWN components.** [Lü, §§2–4, (25), (37)–(38)](https://doi.org/10.1088/1367-2630/ae0824)
already averages posterior path predictabilities over a detector readout
and identifies the relation between optimal guessing and geometric
coherence. [Acalapati, §§II, IV and Theorem 1](https://arxiv.org/abs/2607.18732)
relates classical-label guessing to a coherence measure built from
Kirkwood–Dirac quasiprobabilities. [Bagan et al., (13)–(16), Theorem 2](https://arxiv.org/pdf/1708.03968)
give an attainable boundary for entrywise coherence or guessing a full
phase pattern. The relevant wave quantity in [the outside-witness
calculation](SEALED.md) is instead the trace distance from the dephased
state, including the tester's local flag. [Renes, (19)–(22)](https://arxiv.org/pdf/1605.01420)
uses trace distance to bound *two* guessing probabilities. The distance
there compares a measured register and side information with a uniform
product reference, a different pair of hypotheses.

At a fixed posterior, the scalar eigenvalue equation is already in
Cowan and Tumulka (20) and Sun et al. (5) above. Equalising all but the
leading probability is the standard Fano extremiser in [Rioul, Lemma 3,
(58), Theorems 4–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC10377982/).
That comparison applies to an optimal posterior guess. The designated
decoded label in D175 need not be a posterior maximum, which is why
the proof uses a fixed coordinate and caps the error at random guessing.

We found no earlier example in this screen of the specific $S_d(e)$
bound with a saturating outside witness and local flag, or its comparison
with $F_d(e)$ under the same error guarantee. The contribution is narrow.
In particular the posterior method, the extremal distributions, and
the basic complementarity mechanism all have prior art.

**Search coverage for D175.** I repeated indexed and arXiv full-text
searches for binary functions with delayed information, coarse-grained
conjugate measurements, two-outcome instrument disturbance, symmetric
state discrimination, dual channels, prediction with side information,
path games, geometric coherence and trace distance from dephasing. I
followed the symmetric-state references to the optimality theorem, and
searched for successors of the postmeasurement, path-game and uncertainty
results, including late November and December 2026, GitHub and Zenodo.
These are priority checks, not a guarantee of exhaustive coverage. A
source specifying the same two tests with the same controls, or a general
theorem explicitly evaluating their boundary, would change the assessment.
