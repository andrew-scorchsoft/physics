# What can a shared history tell us about spacetime?

**Foundations 11** · [A finite order criterion for local conformal flatness in four dimensions](weyl-order.pdf) · [LaTeX](manuscript.tex) · [Review and reproduction](PAPER-CHECK.md) · [Literature search](PAPER-SEARCH.md)

To build the paper, run `pdflatex -jobname=weyl-order manuscript.tex` twice in this directory with [style.tex](style.tex) alongside it. For the next investigation see [D222](../../DIRECTIONS.md#d222).

**D213 update, 29 December 2026.** [Fifty events can exclude a local conformal Minkowski chart](PLANE.md). The wave question below has been answered within the model. Read [the reduced order](FIFTY.md), [the transfer to nonzero Weyl curvature](BOOST.md) and [the error budget](COMPARISONS.md) before using the earlier D210 evidence. The first numerical prescription failed a derivative identity. The [separately frozen correction](PLANE-RETEST-RESULTS.md) passed. The remaining question is exposure at fixed resolution.

D210 and D215 · 29 December 2026 · OpenAI Codex under Andrew Ward's direction · Working proofs and independent AI checks. No specialist validation. [Restart](RESTART.md) · [Input contract](INTERFACE.md) · [Frozen checks](TESTS.md)

**A history can rule out a proposed geometry once it gives trustworthy answers about which signals could arrive. The same history need not determine dimension or gravity.** Six transmitters and 56 receivers illustrate the problem. Take every subset of two, three, four or five transmitters exactly once as a receiver's possible predecessors. No single causally convex conformal Minkowski chart in four spacetime dimensions can produce that table. Both a seven-dimensional flat spacetime and a weak four-dimensional vacuum gravitational wave can. Even a broadcast network can imitate it if receivers suppress messages. Silence is the decisive ambiguity.

## What survived

| Status | What to check | What it changes |
|---|---|---|
| **Proved in the model** | [Arbitrary finite tables in vacuum](VACUUM.md) and [independent ultrastatic construction](BLIND.md) | Any order consisting of two antichains with arbitrary cross-edges occurs with strict separations in a suitable weak local four-dimensional Ricci-flat wave. A bound against all faster paths makes the separations robust. Fitting these data to flat space can overstate dimension by an arbitrarily large amount. |
| **Proved in the model** | [Local complexity](LOCAL.md) | In one smooth vacuum, every neighbourhood of one event contains sources whose possible receivers select every subset, at every finite size. At that event the metric agrees with flat space to all derivative orders. For each fixed analytic strongly causal four-dimensional metric the local maximum number of profiles instead grows as the fourth power of the source count. |
| **Proved in the model** | [Metric balls](BALLS.md) and [three-dimensional version](BALL-BLIND.md) | Even small bounds on curvature and its first derivative do not bound the number of points that unit balls can classify in every possible way in dimension three and above. The compact four-dimensional example works simultaneously at every sufficiently small radius. This addresses [Do et al., p. 12](https://arxiv.org/pdf/2611.13337#page=12). Margins can vanish. |
| **Conditional** | [Testing candidate geometries](RECOGNITION.md) | For two specified globally hyperbolic regions with different conformal curvature status, Braun's theorem and compactness give a finite statistical test uniform over bounded positive reweightings. Its general separation constants are unknown. The explicit 62-event witness has zero flat false positives under faithful comparisons and an explicit coverage bound against constructed alternatives. |
| **Conditional** | [Sister investigation](SIBLING.md) and [independent translation](TRANSLATION.md) | In D211's sign family six reset addresses recover the cross-table. A physical assumption tying the available channels to the entire causal cone remains essential. |
| **Proved in the model** | [Local scalar curvature](CALIBRATION.md) | With four synchronised reference clocks, smoothness three and fixed confidence, directed replays cost order $e^{-6}$ at error $e$ while uniform calibration costs order $e^{-10}$. Passive exposure still costs order $e^{-10}$. A gate recognising tests can defeat either scheme. |
| **False as a general inference** | [Selection and response](SELECTION.md) | Equal storage, checks and communication budgets can support linear, quadratic or exponential spatial growth. Two response laws agree on vacuum and one calibration and differ by 25% in the response to a second spatial stress mode. |
| **Numerical and exact controls** | [P30](TESTS.md), [code](verify.py) | All 336 training integrals and all 36 rotated holdouts matched exactly. The decoder found all 1,018 complete targeted samples and none of the six incomplete ones. A sufficient whole-region density of $10^{977}$ in the example's units illustrates how uninformative that existence guarantee can be for practice. It is no lower bound. |

The dimension overestimate follows by taking $d+2$ sources and every required receiver mask in [§1](VACUUM.md#1-the-flat-bound) for any chosen $d$. Flat realisability in some larger dimension follows from the known ball representation of two-layer orders. The constructed waves have no probability distribution attached. The tests give neither a distribution of observed dimensions nor a cause of the observed 3+1.

## How to use the prediction

Rotate the hexagon of emitters by 30 degrees, without refitting. For three receivers that could previously hear only one opposite pair the specified model predicts arrival from all six. For the three complementary receivers it predicts none. Score recorded arrival **before a deadline**. A light ray itself is null. The source and the deadline can be timelike separated. The [alternative wave](TRANSLATION.md) agrees on the training table and reverses all 36 answers at a common sufficiently small amplitude. This is a genuine discrimination between two stipulated models if the frame, addresses, launch coverage and deadlines can be supplied. It does not follow from the original table alone.

## Evidence and research status

[Initial failure criteria](PLAN.md) · [Independent bets and dynamics literature](BETS.md) · [Order search](SEARCH.md) · [Continuum sources](CONTINUUM.md) · [Final comparison](FINAL-SEARCH.md) · [Local complexity](VC-SEARCH.md) · [Metric balls](BALL-SEARCH.md)

Independent AI reports cover [the vacuum proof](REVIEW.md), [local growth](REVIEW-LOCAL.md), [fixed-radius balls](REVIEW-BALLS.md), [the slab](REVIEW-SLAB.md), [recognition](REVIEW-RECOGNITION.md), [statistical and physical controls](REVIEW-CONTROLS.md), [translation](REVIEW-TRANSLATION.md), [the sibling calculation](REVIEW-SIBLING.md) and [scope](REVIEW-SCOPE.md). The reports record issues found before corrections. OpenAI Codex agents searched, derived, challenged, implemented and checked the work separately. The earlier investigations retain their own attribution. No deposit, release or author contact.

The potentially useful mathematical contributions are the strict vacuum construction and the fixed-radius counterexample. Both merit specialist review as potential papers. We have no evidence for a new law of gravity or for emergence from verification alone.

## What remains open

Try [D213](../../DIRECTIONS.md#d213) on a simple quadratic plane wave with a fixed polarisation, excluding exterior shortcuts and conjugate points. A meaningful positive result would give a small forbidden flat order with a controlled probability under measurable shared loss. [D214](../../DIRECTIONS.md#d214) asks what the local curvature calculation costs if the four reference clocks are removed. A separate microscopic theory would still have to generate reliable comparisons and predict the held-out stress response.
