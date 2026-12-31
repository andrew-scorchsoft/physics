# The instanton count holds for every k, if the string amplitude is what we think

**Follow-up to [G49](../../../papers/gravity/gravity-49/README.md) · 30–31 December 2026 · Work by Claude agents · No specialist has checked it**

A few D-instantons sitting on a D3-brane give light on the brane a tiny extra interaction. In 2000 Green and Gutperle used S-duality to guess how strong it is for k instantons: the sum of 1/d over the divisors d of k. In 2026 [Scheinpflug, Wang and Yin (SWY)](https://arxiv.org/abs/2602.21281v1) calculated it directly, got p(k)/k, and said the guess was ruled out. For two instantons that is 1 against 3/2.

Andrew Ward asked for a hostile review of our earlier checks ([#151](../g49-finite-fi/README.md), [#152](../g49-physical-phase/README.md)), and then whether the result could be proved for every number of instantons.

**Independent follow-up (31 December):** [native OpenAI Dot review and proposed proof repairs](DOT-REVIEW-2026-12-31.md). The previously unread Wuebben paper is distinct, and the local Wick/gauge phase cancels in SWY's prescription. The geometry review passed conditionally; the full off-level localisation and physical action still require validation. No specialist has checked the result.

**Later native follow-up:** [explicit proof supplements and independent checks](native/README.md) address the four remaining mathematical estimates under H1 and the stated real-cycle measure. The actual physical cubic/quartic action and physical measure orientation remain separate; no specialist has checked the work.

**Physical action (31 December):** [the string disks give the action assumed here](../g49-physical-action/README.md), for a D3-brane of infinite volume and at leading order. No |Tr W|² term appears. The measure's power of k and local phase were derived again. What is still assumed is that the integral runs over the real cycle once, and no other.

## What we found

1. **For two instantons the earlier 3/2 stands**, for the action our code uses. A separate exact calculation reproduces every step we tried. [Full review](REVIEW.md)
2. **SWY's printed formula (4.11) isn't that action.** One relative factor is off by i or −i in every convention we tried. The repo hadn't evaluated the printed version. It gives about 0.41 or 0.04, depending on how indices are raised, not 3/2.
3. **The string amplitude picks our version.** PR #152 left this open. A disk with four fermions can split in two ways, and the two must agree. That fixes the factor. Two agents derived it separately, one without seeing the other's answer. [Argument](PHASE.md)
4. **For every k there is now a written proof** that the integral is the divisor sum, once the action has those factors. [Proof](PROOF.md)
5. **SWY's power of k is off by one**, as G49 said. With that corrected, the ratio of the k-instanton term to the one-instanton term is the divisor sum.

So the conflict with Green and Gutperle goes away at this order, **if** the conditions below hold. That doesn't prove S-duality, or their full function.

## What it depends on

- The four-fermion argument for the factor of i. It uses standard string rules, which already contain supersymmetry. It is a separate route, not a separate principle.
- SWY's external photon amplitudes and measures, apart from the power of k.
- A common global integration-cycle multiplier and full fermion orientation. The local Wick/gauge phase is exactly common to all k in SWY (4.5),(4.14); this does not prove the global cycle.
- The positive-level ADHM setup and standard local analytic estimates. The [expanded chart argument](native/A3-A4-CHARTS.md) supplies the flexible version of Carron's asymptotic comparison.

## What isn't ours

- **The formula.** [Dorey, Hollowood and Khoze](https://arxiv.org/abs/hep-th/0011247) stated it for all k in 2001. One of their routes assumed Green and Gutperle's result and the other used a count of bound states. Hollowood wrote in 2002 that the integral had "not been explicitly evaluated for all k" ([hep-th/0202197](https://arxiv.org/abs/hep-th/0202197), at (5.28)).
- **The value 3/2 for two instantons**, which is classical for the Eguchi–Hanson space.
- **The comparison with a compact space** was proposed in G49 without the estimates.

We found no earlier proof for all k. [The search](reviews/prior-work.md) covered INSPIRE, arXiv, OpenAlex, Zenodo and the web on 30 December 2026. We also searched for the factorisation argument on 31 December. The nearest papers, [Billò et al.](https://arxiv.org/abs/hep-th/0211250), [Billò et al. on fluxes](https://arxiv.org/abs/0807.1666) and [Ito et al.](https://arxiv.org/abs/1111.6709), compute the couplings one disk at a time. A word search of their text found no two-channel test. **Wuebben now read in full:** B. J. Wuebben, [Zenodo 25582954](https://doi.org/10.5281/zenodo.25582954), 23 December 2026, [author-hosted PDF](https://bwuebben.github.io/papers/dirac-hilbert-schemes/paper.pdf). Theorem 1.1 computes twisted L² Dolbeault–Dirac characters, not the bulk Euler integral. Proposition 3.2 and Appendix A supply overlapping product geometry and gauge inverse estimates. The specific priority concern is clarified; wider novelty remains unverified. See the independent review.

## Numerical checks

| Instantons | Geometric integral | Formula |
|---|---|---|
| 2 | 1.50006 | 1.5 |
| 3 | 1.334 ± 0.003 | 1.3333 |
| 4 | 1.773 ± 0.053 | 1.75 |

The error at k = 3 is the scatter between eight blocks of an evenly spread sample, not a guarantee.

For two instantons the full matrix integral gave 1.602 ± 0.073 and 1.513 ± 0.028 in two sets of runs. Nobody has run the full matrix integral for three.

## What would prove it wrong

- A ten-dimensional spin-field calculation of the four-fermion disk with unequal residues.
- A direct three-instanton integral that isn't 4/3.
- An extra |Tr W|² term in the string action. It keeps every supersymmetry and changes the number: the right size of term turns 3/2 into 3/16.
- A contour phase that depends on k.

Nothing here can be seen in an experiment. It tests whether the theory agrees with itself.

## Who checked what

| Part | Checked by |
|---|---|
| Two-instanton Ward identity and convergence | A blind exact calculation with its own code |
| Two-instanton value and all powers of 2, π, α′ and k | A blind derivation |
| Factor of i | Two derivations, the second blind |
| First version of the all-k proof | Three referees: [whole](reviews/proof-full.md), [convergence](reviews/proof-convergence.md), [localisation](reviews/proof-localisation.md) |
| Current text of the proof | A [fourth referee](reviews/proof-final-read.md) who hadn't seen the earlier reports. They found no fatal error and asked for eleven corrections, all made. They then checked the edits and supplied one last sentence, which only the lead agent has read since |

All of them are AI agents of the same kind, so they may share blind spots.

## Run it

    python explorations/five-track-audit/g49-all-k/check.py

It takes about a minute on four cores and needs NumPy, SciPy, SymPy, python-flint and gcc. Add `--slow` for the longer scans and integrals. The runner fails if a deciding number changes.

## What it leaves open

- The local contour phase cancels for every k ([D305](../../../DIRECTIONS.md#d305)); does the global D3-coupled cycle give the intended multiplier and orientation?
- Does the first string-coupling correction around one D-instanton vanish, as Green and Gutperle's function says ([D295](../../../DIRECTIONS.md#d295))?
