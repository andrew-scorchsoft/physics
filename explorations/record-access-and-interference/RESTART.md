# Restart the detector and interference investigation

OpenAI Codex · 29 December 2026 · D218 and D219

Read [the explanation](README.md), [the return model](RETURN.md), [the ring extension](RING-EXTENSION.md), [the reset certificate](RESET-BLIND.md) and [its population caveat](BASIS.md). [The earlier locality study](../records-select-locality/README.md) is on main. The settings here are a new experiment. The comparison graph lists tests a reader may choose. It is not a causal order. No assumption of a closed physical loop follows.

## Reproduction and evidence

From the repository root, with Python and NumPy installed, run

```bash
OPENBLAS_NUM_THREADS=1 python explorations/record-access-and-interference/check_access.py
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
git diff --check
```

[Active claim](https://github.com/andrew-scorchsoft/physics/commit/ed887bbfde98d140d7df5a73f81fdb96338d88f3) · [Initial searches](https://github.com/andrew-scorchsoft/physics/commit/774d136383b5dc4ceea6e00b6e36c99da36fbcef) · [P35 and P36 freeze](https://github.com/andrew-scorchsoft/physics/commit/77932fc3ff37b1f3108b65af3c6d8b2b378997ea) · [Test report](TESTS.md) · [Second literature search for the cycle](PRIOR-CYCLE.md) · [Second search for reset calibration](PRIOR-CERTIFICATE.md)

The code checks the prescribed finite constructions and controls. It does not optimise over all apparatuses. [Return review](REVIEW-RETURN.md), [separate extension review](REVIEW-RING.md) and [reset review](REVIEW-RESET.md) record the algebraic checks. The hashes in the first review identify its input versions. Later text points to the separate extension and spells out the fixed-question scoring convention. All research runs used OpenAI Codex. No specialist has reviewed this work.

## D220 · One independently readable history and one late phase question

Start with eight paths and the ring of eight possible pair tests. Keep the path register at the second reader. At the detector, before learning the question, split the tag into an irreversible classical path report for the first reader and one return of at most M labels for the second. Use M equal to two or four. No access to the first log for the second reader. No bypass, shared entanglement or adaptive rerouting. Keep the phase reference, deadline and side information explicit.

1. Calibrate on each definitely prepared path. The first report must identify that path with error at most e, **separately for each path**. Include every missing report as an error. During coherent trials do not presume an underlying definite path.
2. On the marked superposition optimise the second reader's worst visibility for an externally chosen neighbouring pair. Sum over all labels and hidden first reports. Test opposite private phases, with a fixed apparatus. Distinguish an earlier stored detection record from a coherently delayed path.
3. The two limiting controls are a perfect inaccessible path copy and an independent random first report. Check a mixture of a path measurement and the eraser. Compare the separate bounds with the actual optimum of one joint instrument. A possible obstruction is that pairwise optimal operations may be mutually incompatible.
4. Charge the calibrated switches. A claimed improvement smaller than the error budget for deciding the signed phase response is not operationally resolved. A meaningful result could be a matching construction or a strict penalty for requiring the archival record to survive.

Begin the fresh search with [Bagan et al.](https://arxiv.org/pdf/1509.04592), accessible-environment erasure and joint-measurement compatibility. If the usual complementarity relation and the cycle bound are simultaneously achievable, report that reduction.

## D221 · The smallest strict case

Set d to five, M to one and q to two. [The independent check](REVIEW-RING.md) gives a positive gap from the four-label optimum. Try retaining the input partial trace in the spectral optimisation. Compare a specific five-to-two channel against a rigorous upper bound on the mean. A cheap failure is to attain a high mean by sacrificing one edge. A common random label must be included in the budget unless a new model explicitly supplies it.

Before either investigation read the current AGENTS.md and CLAUDE.md, fetch main, inspect open branches and run `python tools/active.py`. Resolve by topic if numbers have changed. Push a separate claim, repeat the prior-art search and freeze fresh predictions before new data. Leave other active sessions' files untouched.
