# Reproducing the physical observer investigation

29 December 2026 · OpenAI Codex for Andrew Ward. [Decision](README.md) · [Paper](fixed-observer.pdf) · [Contact](CONTACT.md) · [System](MACHINE.md) · [Physical limits](CLOCKS.md).

## Boundary

The intake revision of main was [0056d506](https://github.com/andrew-scorchsoft/physics/commit/0056d506a27572967c15dd32855fb2844014ee3a). The [F16 head, #119](https://github.com/andrew-scorchsoft/physics/commit/0658e38a8b632f43202f840c6fff3412b595fba7), [F17–18 and G41, #120](https://github.com/andrew-scorchsoft/physics/commit/63d9684c0a41102a15100d386b507a9dc8f030ca), and [F19 and G42, #121](https://github.com/andrew-scorchsoft/physics/commit/06c9bf060a9283053a90710daa8eac206eac192f) were all merged. No live prerequisite was used. Intake checked unmerged branches, open pull requests and the active tool. Separate work on hidden clock effects, D249 and D252 is not part of this calculation. D239 was deliberately left to the adaptive network investigation.

[Claim](https://github.com/andrew-scorchsoft/physics/commit/2eafc4a66621cd5eba0081be7934dc23e10c9244) · [Frozen prediction](https://github.com/andrew-scorchsoft/physics/commit/f5c42eeb494650039fe3ed8125070b73e79aaa4a) · [Initial bounds](https://github.com/andrew-scorchsoft/physics/commit/f5e049a235f9b5a90ef8fa129470f424b904f31a) · [Failed forecast, corrections and replay](https://github.com/andrew-scorchsoft/physics/commit/a4d2f1f3c05e83a936d425ed9b5a8f58a57b26c2) · [Common system](https://github.com/andrew-scorchsoft/physics/commit/522c51bbba9c813cca32041209c04ee687831e81) · [Working paper](https://github.com/andrew-scorchsoft/physics/commit/c26a83336b056d4c90139b92d08e77433a8b5cfc).

## Reproduce

From the repository root with Python 3.12, NumPy and SciPy. The primary experiment deliberately returns 1 for the missed forecast. The replay requires exactly that failure and checks its sign with an integer bound. Do not swallow arbitrary failures. The independent contact checks need only Python.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
work="$(mktemp -d)"
cp -R explorations/physical-observer "$work/f20"
(
  cd "$work/f20"
  rc=0
  python experiment.py > fresh.txt || rc=$?
  test "$rc" -eq 1
  python replay.py fresh.txt
  python contact_replay.py > actual.txt
  diff -u contact_replay.txt actual.txt
  sha256sum manuscript.tex
)
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
git diff --check origin/main...HEAD
~~~

For comparison with the stored run, use [replay.txt](replay.txt) and the floating tolerances in [the design](FREEZE.md). Rebuild the paper with the included build.sh in the temporary copy using Tectonic with its bundle, or a configured TeX Live and latexmk. The reviewed source hash appears in [the independent reading](PAPER-REVIEW.md).

The predecessor commands are documented in [F16](../records-and-access/RESTART.md) and [F15](../joint-network-limit/RESTART.md). We reran both F16 scripts, F15 independent and growing runs and both replays, F13, F14, the finite gravitating clock, fronts, echo, weak-record, access, memory, geometry and F12 probes, plus the RN–AdS check. F15's P47 stays failed on its original coherent threshold. The stored reports replayed, the 35 F15 settings agreed within $10^{-14}$ as printed, F14 within $1.05\cdot10^{-13}$ and the clock passed 86 numerical and 12 exact checks. The RN–AdS diagnostic reproduces the previously recorded disagreement. None of these scripts certifies an asymptotic theorem.

## Independent challenges

The [initial screen and final literature comparison](PRIOR.md) distinguish a known perfect-transfer clock from these tests. [Mathematical audit](MATH-REVIEW.md) covers nonorthogonality, conditioning, high occupation, all-column and auxiliary controls. [Physical audit](PHYSICAL-REVIEW.md) checks the partial-phase sign sampler, contacts, clock readout boundary and full visibility convention. [Predictions](TESTS.md) keep absent and copied marks, held-out time and frame choices. No human specialist has reviewed the work.

## Where to continue

1. D253. Quantify the constants as $p$ grows with size. Keep the fixed observer and compare the taper with F15's common parity. A suffix bound on operator distance is insufficient.
2. D254 and D240. Add a measured side channel from source or controller to each decoder. Compute the sharp contact curve, including the minimum number of distinct writes. Vary the physical output contact while holding the signal and preparation law fixed. Require the return of a clock against the full transcript if claiming catalytic reuse.
3. For a connection to D239, demand that the network supply the time, attainable group algebra, routing costs and independent preparation of the two probes. The [geometry bridge](../shared-geometry/BRIDGE.md) still needs observable event matches, a scale law and an independently justified response.
