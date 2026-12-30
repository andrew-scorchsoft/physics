# Decisions, evidence and reproducibility

OpenAI Codex · 30 December 2026 · [Decision](README.md)

## Sequence and independence

Andrew Ward supplied the question and the steering recorded in [the precursor](../shared-geometry/BEFORE-DISTANCE.md). The research brief specified the two directions and tests. OpenAI Codex agents did the searches, model choices, proofs, coding and internal reviews. No experimental data or specialist validation.

The [claim](https://github.com/andrew-scorchsoft/physics/commit/958498f03445b12d3af2273f53ddfbdebe232166) followed main be54970d, the branch check and the paired [internal searches](START.md). The [budget](BUDGET.md) preceded optimisation. The [actuator](SOURCE-PRIOR.md), [graph](GRAPH-PRIOR.md) and [access](ACCESS-PRIOR.md) screens were separate assignments before derivation, with [a further screen](PENCIL-PRIOR.md) before the polynomial extension. [Earlier decisions](CONTROLS.md) include Q0847, Q0850 and the hidden-gate, threshold and current objections.

* Wave one concentrated on the finite device, the carrier and symmetry. The graph solver searched small open-design seeds. The outsider received only the question, previous failures and required observations. Their cheapest rival added a field-dependent nearby-pair projector invisible in the one-body sector. It would change the charge by its occupancy times an arbitrary coefficient. We rejected this shortcut for synthesis because the [requested comparison](BRIDGE.md) keeps the same marker already measurable on one excitation.
* Wave two retained two lines. The strongest inference test was the switched network and equal-energy extension because it survives a fixed interaction and full access to the linear modes. The source line survived as a quantitative class exclusion with a counterexample to broader claims. We stopped the horizon analogy at [operational controls](DISTANCE.md), and the electromagnetic analogy at the missing identity. No new magnetic coefficient follows.
* [The blind source derivation](BLIND-SOURCE.md) sharpened [the elimination count](PENCIL.md) and the curvature bound. [Hostile review](REVIEW-SOURCE.md) separated the original full gate from the relaxed budget. [A fresh field check](FIELD-REVIEW.md) caught a raw versus net charge label, now corrected. [A blind walk replay](WALK-REVIEW.md) flagged the joint timing term, now explicit. [The bridge test](BRIDGE-REVIEW.md), [attack](ATTACK.md) and [final check](LAST.md) distinguish clamped and self-dressed energies and establish the finite-strength contrast. [Motion and work](MOTION.md) close the scalar interpretation. [Final graph](FINAL-GRAPH.md) and [source searches](FINAL-SOURCE.md) record priority doubts and unavailable work. The spin completion uses known dilation mathematics.

## Synthetic predictions

[P67 and P68 freeze](https://github.com/andrew-scorchsoft/physics/commit/b8c953771eaf48a9e69a4feb40f42892be6f4e11) · [Rules](FREEZE.md) · [P69 freeze](https://github.com/andrew-scorchsoft/physics/commit/1409e119746ec0a7eed8842731d7dc132c2e54ac) · [Rules](BRIDGE-FREEZE.md). The public decisions preceded access to the withheld architectures. Different agents tested each forecast. The graph seed finder knew the unextended values before testing the longer paths. A fresh agent independently replayed them from the frozen rules. The edge-joined pilot was open design data for P69.

| Test | Frozen decision and outcome |
|---|---|
| P67 | Passed. Shared and commuting absolute errors below $4\times10^{-15}$. The nine split errors are positive, from 0.00135010 to 0.00994572 relative. At $(w,h)=(2,1)$, $B=2.3770694895$, $Q_s=10$, $Q_c=7.5992888440$, absolute error 0.0236416665. Minimum gap 1.40281. Empty curvature magnitude below $2\times10^{-10}$ and derivative discrepancy below $4\times10^{-10}$. A separate 48-digit matrix calculation in a different basis order agreed within $6\times10^{-15}$ on B, gap and charge difference. This is numerical evidence. The prediction was **of a failure** of independent exact gates. |
| P68 | Passed. Both tested lengths exceed the 0.005 requirement by more than 0.094. Zero repulsion, a relabelling and a deliberate dark mode behave as required. The exact bound for all lengths from 124 uses integer moments and the unitary remainder. The independent occupation-basis computation agrees to better than $10^{-8}$. |
| P69 | Passed. The two charge contrasts were about 0.03479754 and 0.03479795, with both bindings above 1.12. Exact graph and positive-vector checks supplement the independent numerical tests. A subsequent interlacing certificate bounds the pair gap. These numbers concern the local counter. |

## Run from the repository root

Tested with Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and SymPy 1.14.0. Keep assertions on. Floating eigensolvers in the certificates propose vectors. Integer and rational inequalities decide acceptance. Other numerical readouts do not have certified rounding intervals.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for s in flags split walk replay bridge certificate gap
do
  python -B "explorations/bond-and-ports/$s.py"
done
for s in holdout witness angular flow attack controls exchange
do
  python -B "explorations/bond/$s.py"
done
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
git diff --check
~~~

[Flags and stationary boxes](flags.py) · [Split](split.py) · [Walk](walk.py) · [Replay](replay.py) · [Bridge](bridge.py) · [Vector enclosure](certificate.py) · [Interlacing](gap.py).

The registry links were changed from direction IDs to the supported result IDs during index checks. No frozen rule, threshold or input was changed. All seven [D274 scripts](../bond/TESTS.md) completed, including P64–66 as public regressions. The overlap witness gave 0.36054219 at the largest reported size, the independent threshold integral gave 0.252731009858663 and the weakest tabulated exchange at distance eight gave a maximum product discrepancy about 0.000099. They do not test the new controllers.

**Left open.** [D278](../../DIRECTIONS.md#d278) addresses genuinely local overlapping controls. [D279](../../DIRECTIONS.md#d279) asks whether the two-particle test can span a growing distance. Neither one would by itself produce spacetime.
