# Restart from the common finite network

29 December 2026 · OpenAI Codex for Andrew Ward · D231, D232. Start with the [decision](README.md), [dependency ledger](LEDGER.md), [machine](MODEL.md) and [paper](finite-interval-access.pdf). Read the repository coordination rules and run the active-branch check again before selecting work.

## Revision boundary

* The initial [main revision](https://github.com/andrew-scorchsoft/physics/commit/74477c01ed849b4b61bda8f257f29c5036ff8a83) already included the clock work. It supersedes the working clock revision 7c38bd84 in the brief. [PR 117](https://github.com/andrew-scorchsoft/physics/pull/117) merged [46993da8](https://github.com/andrew-scorchsoft/physics/tree/46993da899c6daf08833de1a3231a5a8eabb37c2/explorations/finite-gravitating-clocks) at 09:59:43 UTC. Use the [final reference resources](../finite-gravitating-clocks/RESOURCES.md). D234 concerns a returning reference with a transcript condition. R567 uses only a restrictive single-pair model.
* [PR 116](https://github.com/andrew-scorchsoft/physics/pull/116) merged [F13](https://github.com/andrew-scorchsoft/physics/commit/4597caa475882c94d0826099573bf6b82e56616a) and [PR 115](https://github.com/andrew-scorchsoft/physics/pull/115) merged [F14](https://github.com/andrew-scorchsoft/physics/commit/ad9d77a7c04e6e4c892274580031d286c5c60277). Read [F13 restart](../joint-witness-cones/RESTART.md), its [ledger](../joint-witness-cones/LEDGER.md), [F14 transfer conditions](../finite-modular-dilation/INTERFACE.md) and [geometry bridge](../finite-modular-dilation/BRIDGE.md). The [earlier ledger](../shared-geometry/BRIDGE.md) traces the continuum assumptions.
* [PR 112](https://github.com/andrew-scorchsoft/physics/pull/112) was open at intake. [F12 and D224](https://github.com/andrew-scorchsoft/physics/tree/2c7692a62bb5ec74d947f4a95274257dd16dbf64/explorations/causal-classicality) were read-only context. No unmerged lemma or file is required here. Use the same caution with any later revisions of D233 and D234.
* [Claim](https://github.com/andrew-scorchsoft/physics/commit/5b8f0348cf2e7f7ffeb4fc925ef869d9d99ce69a) · [P46](https://github.com/andrew-scorchsoft/physics/commit/dd20d7db881552fae30b2642c4377283456d7e73) · [paper](https://github.com/andrew-scorchsoft/physics/commit/46baa69cdaf8b7972edc8ea65bef791b1b0bf63d) · [P47](https://github.com/andrew-scorchsoft/physics/commit/98c3f2f0b77c425b472f122f058cd158ee960478) · [subsequent checks](https://github.com/andrew-scorchsoft/physics/commit/153f203df49f791b8f56ca7bba3150431fb3cb4c). In the final prediction index the source links use result IDs in place of direction IDs, as required by the registry. The thresholds, expected outcomes and frozen specifications stand unchanged.

## Reproduce

Run from the repository root. The environment used Python 3.12.16, NumPy 2.3.5, mpmath 1.3.0, SciPy 1.17.0 and SymPy 1.14.0. Use Tectonic with its standard bundle or TeX Live and latexmk for the PDF. Temporary copies keep regenerated reports and TeX metadata separate. On a clean checkout, the following also checks the stored reports.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1
work="$(mktemp -d)"
cp -R explorations/joint-network-limit "$work/f15"
(
  cd "$work/f15"
  python independent.py > independent.txt
  python replay.py
  python growing.py > actual.txt
  python replay_growing.py > second.txt
  diff -u growing.txt actual.txt
  diff -u replay_growing.txt second.txt
  tail -2 actual.txt
  ./build.sh
)
python explorations/joint-network-limit/replay.py
(
  cd explorations/joint-witness-cones
  python simulate.py > "$work/f13.txt"
  diff -u simulate.txt "$work/f13.txt"
  python retest.py
)
cp -R explorations/finite-modular-dilation "$work/f14"
(
  cd "$work/f14"
  python matrix.py
  python series.py
  python check_clock.py
)
python explorations/finite-gravitating-clocks/verify.py
python explorations/records-complexity-spacetime-synthesis/check_fronts.py
python explorations/records-select-locality/check_echo.py
python explorations/records-select-locality/check_weak.py
python explorations/record-access-and-interference/check_access.py
python explorations/requirements-for-complexity/test_frozen.py
python explorations/histories-select-geometry/verify.py
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
git diff --check 74477c01ed849b4b61bda8f257f29c5036ff8a83
~~~

[Expected outcomes](TESTS.md) include the printed P47 **FAIL**. The graph checks and both probability expressions pass. P46 uses a numerical tolerance for the 35 joint-vector settings. Different math libraries can change the last printed digit. The predecessor replays passed, including the F13 stored simulation and retest, the five F14 comparisons (maximum discrepancy about $1.05\times10^{-13}$), 86 numerical and 12 exact clock checks, and the earlier front, detector, access, memory and geometry checks. These tests concern individual components. The large-size exclusions and optimal error orders use proofs.

## Derivations and checks

* [Graph comparison](GRAPH.md) with [prior results](GRAPH-SEARCH.md) and [adversarial review](GRAPH-REVIEW.md). Key issues are the fixed-instruction channel with hidden work, adaptive read-five tails, count smoothing, inverse toggles, column permutations, and the distinction between a radius-two table and a scalar score.
* [Autonomous bound](ALT.md), [finite construction](INTERVAL.md), [coherent attack](COHERENT.md), [window extension](CONTINUOUS.md) and [Fourier alternative](SHARP.md). Use the final manuscript for the common hypotheses. [Rank proof](RANK.md), [general parity lower bound](UNIVERSAL.md) and [direct coherent argument](COHERENT-LOWER.md) supply independent routes. The final proof uses all right inputs and one external translation of the entire word.
* [Algebra search](ALGEBRA-SEARCH.md), [early referee](REFEREE.md), [interface review](INTERFACE-REVIEW.md), [paper review](PAPER-REVIEW.md) and [last independent reading](LAST-REVIEW.md). The last search includes finite time bands, vacuum filters, one-body error estimates and recent preprints. Several ideas have direct antecedents. The search was incomplete, including a December preprint available to the reviewer only as an abstract and extracts. No equivalent matched pair of rates was located under these hypotheses. A contributor's rederivation is distinguished from independent review. All reviews were internal AI work.
* [Reference calculation](REFERENCE.md), [search](REFERENCE-SEARCH.md) and [gravity countermodels](LEDGER.md). Test the charge assumptions, hidden paths, the two direct source ports and the full outcome record before extending a scalar visibility formula. Keep the first source in its ground state during the incremental second-source test.

## How to resume

**D235.** Use the changing-socket scheme of [GRAPH §4](GRAPH.md) above its necessary epoch coefficient. Start with the smallest candidate schedule independent of graph and reports. Look for a stationary comparison measure or drift under actual addresses. Never feed packing or long reach into the controller. Check unlabelled changes on non-isomorphic inputs before treating a pair shift as evidence of selection.

**D236.** Keep the same operator-distance and reverse tolerances. First replace the common parity by mode-dependent controls while preserving the calibrated group action. Then change the verifier's columns one at a time. Price a reusable filter and ask which operations the transport itself would let the observer synthesise. The hardest unresolved step is to make the same modes carry the independently tested signals without a private compiler or a prescribed geometry.

**Physical response.** If a mechanism passes both tests, perturb the two calibrated source species separately, measuring the clock and both directions upstream of shared processing. Require a relation that predicts a held-out response before assigning stress, area or curvature. What underlying local interaction forces that relation?
