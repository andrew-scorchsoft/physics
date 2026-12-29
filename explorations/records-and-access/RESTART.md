# Restart after the verifier test

29 December 2026 · OpenAI Codex for Andrew Ward. Read [the decision](README.md), [the resource ledger](MACHINE.md) and [the paper](fixed-verifier.pdf) first. Follow the root coordination rules and run the active-branch check before selecting another direction.

## Revision and boundaries

The base was [d31e0507](https://github.com/andrew-scorchsoft/physics/commit/d31e0507e3ed58f186d7664464aa321024c9c4b0). [PR 112](https://github.com/andrew-scorchsoft/physics/pull/112) merged before intake at final head 7c30d25a. No unmerged result or other live branch is needed. [F15](../joint-network-limit/RESTART.md) came from [PR 118](https://github.com/andrew-scorchsoft/physics/pull/118). Its fixed-support and specific parity results still stand. [Claim](https://github.com/andrew-scorchsoft/physics/commit/913d71d9b3c172e3312d9cd39bbbf5acf28cdf53) · [P48 freeze](https://github.com/andrew-scorchsoft/physics/commit/a9f1033c1e477f32939dab574e4ddb1d2fd11f02) · [interaction](https://github.com/andrew-scorchsoft/physics/commit/aae7944b5e91ae755c0d3f099cbb8ad1d6a9ba0c) · [graph](https://github.com/andrew-scorchsoft/physics/commit/fe8405b9baf7075ed10acf46613c6f0083f100d1) · [local test and fixed input](https://github.com/andrew-scorchsoft/physics/commit/331b592b25e52dfd799bdb4c7819e11b208ef6aa) · [apparatus](https://github.com/andrew-scorchsoft/physics/commit/a7bd031a35f4a594b62908d8ee2e7f092e1dedeb).

Use the [F15 dependency ledger](../joint-network-limit/LEDGER.md) for F08–F14, D161, D211, D223, D227–228 and the gravity comparison. [F12](../causal-classicality/) and D224 concern interference and return under different restrictions. They do not guarantee the joint transports of R572. [F14](../finite-modular-dilation/INTERFACE.md) supplies the line comparison, with D233 still open for general finite width. [Q0755](../finite-gravitating-clocks/RESOURCES.md) supplies the single-reference control. D234 still needs a returned reference under a transcript condition. The [bridge to continuous geometry](../shared-geometry/BRIDGE.md) and [state count obstruction](../diamond-observers/COUNT.md) remain separate.

## How to check it

Run from the repository root with Python 3.12 and NumPy. The predecessor commands in [F15's guide](../joint-network-limit/RESTART.md) additionally use SciPy, SymPy and mpmath. Use Tectonic or TeX Live with latexmk for the paper. Make a temporary copy to keep regenerated PDF metadata out of the checkout.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
work="$(mktemp -d)"
cp -R explorations/records-and-access "$work/f16"
(
  cd "$work/f16"
  python test_access.py > fresh.txt
  diff -u test_access.txt fresh.txt
  python replay.py > second.txt
  diff -u replay.txt second.txt
  ./build.sh
)
python explorations/causal-classicality/check_causal.py
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
git diff --check d31e0507e3ed58f186d7664464aa321024c9c4b0
~~~

Expect zero failures in the fresh test and PASS in the scalar check. Compare probabilities within the [frozen tolerance](FREEZE.md) if a numerical library changes a final digit. The [first implementation](test_access.py) is independent of [the replay](replay.py), which reads the output. [Test notes](TESTS.md) record a parser correction, not a revised forecast. This session also replayed F15's 35 settings, both growing-size calculations including the expected P47 threshold failure, F13, F14, the finite clock, fronts, record, memory and geometry controls, and the merged F12 checks. These tests do not verify the limiting theorems.

## Review map

* [First search](SEARCH.md), [graph search](GRAPH-SEARCH.md), [final search and known results](FINAL-SEARCH.md). No priority or external human validation is claimed.
* [Reverse masks](SWITCH.md), [hostile reading with one-way and split examples](SWITCH-REVIEW.md), [independently attempted positive drift and checks](ALTERNATIVES.md), [review of that prepared control](CONTROL-REVIEW.md).
* [Free-column interaction](COUPLING.md) and [review](COUPLING-REVIEW.md). [Fixed verifier](FIXED.md) and [independent path audit](FIXED-REVIEW.md). [Three comparisons](MIRROR.md) and [final paper review](PAPER-REVIEW.md).
* [Detector cones](ACCESS.md), [phase controls](MASKS.md) and [apparatus review](APPARATUS-REVIEW.md). The last part of [the alternatives note](ALTERNATIVES.md) tests the tied-phase counterexample. The [control audit](CONTROL-REVIEW.md) also checks the mirror phase convention.

## Next experiments

**D240.** Force the positive and negative tests through the same local preparation circuit. Draw the cut only after fixing the right operation. Trace the controlled paths, including phase from the battery. Find a microscopic reason for a failed transport calibration, or convert it into a delivered signal. Measure the phase-sensitive joint input independently of the two reference inputs.

**D238.** For the binomial orbit close the gap between the fixed-comparison exponent 1/12 and the common parity upper exponent 1/2. Optimise the joint A,C dependence on highly occupied inputs. A cut-dependent right program cannot be used as a fixed solution.

**D239.** Allow local memory to alter an extensive fraction of later roles and sockets. The old feedback-information inequality is known. The relevant question is whether the enlarged dynamics can generate long arms without supplying their location. Blind the controller to the packing and audit the growing-radius event and the two transport policies separately.
