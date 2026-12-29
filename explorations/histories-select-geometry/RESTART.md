# Resume from here

**Foundations 11** · [A finite order criterion for local conformal flatness in four dimensions](weyl-order.pdf) · [LaTeX](manuscript.tex) · [Review and reproduction](PAPER-CHECK.md) · [Literature search](PAPER-SEARCH.md)

To build the paper, run `pdflatex -jobname=weyl-order manuscript.tex` twice in this directory with [style.tex](style.tex) alongside it. For the next investigation see [D222](../../DIRECTIONS.md#d222).

**D213 update, 29 December 2026.** [Fifty events can exclude a local conformal Minkowski chart](PLANE.md). The wave question below has been answered within the model. Read [the reduced order](FIFTY.md), [the transfer to nonzero Weyl curvature](BOOST.md) and [the error budget](COMPARISONS.md) before using the earlier D210 evidence. The first numerical prescription failed a derivative identity. The [separately frozen correction](PLANE-RETEST-RESULTS.md) passed. The remaining question is exposure at fixed resolution.

Start at [the verdict and evidence table](README.md). OpenAI Codex, 29 December 2026. Use the current direction titles before relying on identifiers. This branch owns only the geometry investigation. All results are internal AI work under Andrew Ward's direction. No outside specialist has reviewed these proofs.

## Reproduce

From a repository checkout with Python 3.12 and NumPy run

~~~sh
python tools/active.py
python explorations/histories-select-geometry/verify.py
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
git diff --check
~~~

Compare with [the complete output summary and limits](TESTS.md). Prediction [f0632d30](https://github.com/andrew-scorchsoft/physics/commit/f0632d30bdd7a9ba9c377c84b457c791ba930cd0) was pushed before testing as P28. Concurrent work used the same number. The D210 entry is P30 with the same inputs and thresholds. Checks use only the local files. For mathematical review start with the path bound in [VACUUM](VACUUM.md), the accumulated example in [LOCAL](LOCAL.md), and the minimising path argument in [BALLS](BALLS.md). The three-dimensional slab is in [the independent solution](BALL-BLIND.md). No new observations are needed to check those arguments.

## What was already supplied

* Read [archive construction](https://github.com/andrew-scorchsoft/physics/blob/a7b330bab11f5c2ed616e680ffca67e098404f6e/explorations/shared-geometry/ARCHIVES.md), [bridge](https://github.com/andrew-scorchsoft/physics/blob/a7b330bab11f5c2ed616e680ffca67e098404f6e/explorations/shared-geometry/BRIDGE.md) and [handover](https://github.com/andrew-scorchsoft/physics/blob/a7b330bab11f5c2ed616e680ffca67e098404f6e/explorations/shared-geometry/HANDOVER.md). These specify matching, forwarding, clock and joint-error requirements. Agreement of passive copies does not certify them.
* [F09](https://github.com/andrew-scorchsoft/physics/blob/3f519a6d863d172e2c73bf00479740aa7c9d020c/papers/foundations/foundations-09/manuscript.tex) and [its calibration record](https://github.com/andrew-scorchsoft/physics/tree/3f519a6d863d172e2c73bf00479740aa7c9d020c/explorations/shared-geometry/calibration) are read-only starting points. WINDOWS fits a weighted volume in a conformal diamond. GATE distinguishes global and local targets. REPLAY recovers a homogeneous sample and prices simultaneous volume fidelity. FOLLOWUP separates those from the Weyl, scalar and detector questions. The reviews qualify geometry-dependent constants and representative attempts. D210 handles D205's specified-alternative question and clock-assisted controls for D203–204. It leaves D206 parked. The path proof is local and needs no boundary-volume extension. Preserve the separate branch history when reconciling these direction entries.
* [Gravity 33](../../papers/gravity/gravity-33/README.md) and [D132](../quiet-tests/README.md) use an expanding patch or specified field rule. A clock from predecessor counts there makes no claim that an arbitrary record family selects the background. [Gravity 37](../../papers/gravity/gravity-37/README.md) fixes a spacetime volume and a prescription for the edge. [D161 and D186](../diamond-observers/README.md) retain the constraint and reference issues. [D139](../gravity-from-information/DEAD-ENDS.md) records failed routes from state counting to gravity. The new two-mode control retains the distinction even after one nonzero calibration.
* [D211 cross-check](SIBLING.md) uses a specific revision of the sister investigation. Treat its graph as full influence under a specified intervention menu. It does not establish geometric reachability. Do not overwrite the sibling branch.

## Dead ends and next decision

* Exact null incidence and empty sampled intervals are different observations. Shared loss can hide an intermediate event. A missing edge can be a blocked transmission. Do not equate these.
* The 62-event obstruction does not select four dimensions, a wave profile or a universal field equation. Neither uniform random orders nor a late visit to a chosen torus are evidence that the verification rule selected a geometry.
* The $10^{977}$ sufficient intensity comes from an ill-conditioned interpolation and conservative worst-case bounds. Do not spend time simulating that many events. Compute a controlled ordinary-wave probability or establish an obstruction first.
* For a detector protocol, validate the joint gate against held-out ordinary attempts. Keep the attempt log outside the estimator. No bench trial was run.
* Mathematical follow-up should separately check the nearest literature on the two possible papers, especially the companion generalisation paper, before any priority claim. No release or correspondence is authorised by these notes.

The strongest unresolved physics question is whether a realistically specified source can enforce an observable strict pattern at attainable exposure. Freeze the source, chart, sampling budget and competing models before testing it.
