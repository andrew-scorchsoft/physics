# Reproduction and negative results

30 December 2026 · D273 and D270 · OpenAI Codex · No specialised hardware, observational data or external specialist validation.

The [public claim](https://github.com/andrew-scorchsoft/physics/commit/fdf8e889ab6f077db63124feee761ca079cb7cfc) preceded the [public prediction](https://github.com/andrew-scorchsoft/physics/commit/dfde189d979e72c4dd5b3375ba6823e4c03b23cd). The [freeze](FREEZE.md) is unchanged. Different agents derived the two results from the questions, then read the forecasts and implemented the holdouts. This separates predictors and testers. The testers knew the targets when writing code. The timing witness phase was corrected after the tester saw the freeze.

## Run from the repository root

Tested with Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and, for the older checks, SymPy 1.14.0 and mpmath. No install step or network data is used by the new scripts.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for script in test_dressing test_stamp review_stamp frontier model_checks
do
  python "explorations/relational-response/$script.py"
done
~~~

| Precommitted synthetic question | Observed | Decision |
|---|---|---|
| P62 · Single clock and exchange spans at three displacements | (0.97500260, 0.95063008), (1.03998933, 1.08157782), (0.89022170, 0.79249467). Maximum error below 2.5 × 10⁻¹¹. | Passed. A common rate misses by at least 0.024 on the pair. |
| P62 · Square windows with at most 1, 4, 9 or 16 occupied sites | Minima 2, 4/3, 10/9, 1. Counts of minimisers 16, 9, 4, 1. All 65,535 nonempty masks tested. | Passed. A row of four differs from a square of four. |
| P63 · Five-level hand, battery lengths 1, 3, 8 | On time 0.68 in each. Correct date 0.2, 0.460117185499, 0.657975818697. Maximum isometry error below 4 × 10⁻¹⁶, zero free-energy mismatch on populated inputs. | Passed. Correct-bin probability is maximal. Survival at that date score is **not** maximal. |

## What reviewers changed

* **R688.** [Blind calculation](BLIND.md) recovered the qubit constant and the robust tail. [Adversarial review](REVIEW-SUPPORT.md) checked general q and the calibration bound, and narrowed the claim to the right control set. It fails for the same weight cap applied separately to both samples. A regular graph need not be transitive. The clock test has a possible use in testing positive Pauli noise generators, with further measurement assumptions.
* **R690.** [Independent review](REVIEW-MODEL.md) required a moving-basis check, weak self-field calibration and an appropriate wave packet at rest. In the additional shell calculation with equal isolated energies, the two normalised log shifts over radii 2 to 4 were 0.24999891 and 0.49999875, halving to 0.12500019 and 0.25000058 over 4 to 8. Two masses gave the same initial acceleration within 10⁻⁹. Switching the power of the hopping from zero to one to two changed the normalised bend and delay from about 0 to 2 to 4. These are exploratory continuum rays, not a wave simulation or laboratory data.
* **R691.** [The independent derivation](STAMP-BLIND.md) initially lost the output phase. [A hostile check](REVIEW-STAMP.md) constructs the binary failure and checks 60 random block isometries, with maximum alignment or bin spread below 2 × 10⁻¹⁴. A different five-level instrument raises survival above 0.687 at the same date score. Keeping only the last reading defeats a public leakage lower bound. The [solver](FRONTIER.md) compares its scores to exact binary answers and direct state propagation. Numerical dual gaps do not have interval guarantees.
* **R692.** The original [outsider](OUTSIDER.md) had the earlier failures and no preferred construction. The [review](REVIEW-SUPPORT.md) gives a stronger finite-penalty check. An independent final reader checked the stationary identities and constraint comparison in [GATES](GATES.md) and requested a restriction to massless characteristics. No paper, timing device or observational discovery is claimed.

## Predecessor regressions

Run the following in a disposable checkout for the same representative regressions. The tests of the earlier materials and gravity calculations check their own regimes. They do not establish a common model.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for item in clock-mode-transfer/test_spectra common-modes/checks bound-energy/elastic_checks \
  oscillating-phase/source oscillating-phase/scale same-mass-clocks/join \
  one-stuff/a_dress_closure one-speed/b_blind_algebra unerasable-energy/record/algebra \
  shared-past/round3/clock_observer finite-gravitating-clocks/verify finite-modular-dilation/check_clock
do
  (cd "explorations/$(dirname "$item")" && python "$(basename "$item").py")
done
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
)
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
~~~

All twelve named predecessor scripts exited successfully. F20 reproduced its original P51 **failure** with replay difference at most 5.23 × 10⁻¹³, and the contact output matched. This is the expected regression. Neither the old forecast nor the adverse D259 Mars result was revised.

**Open checks.** A real material would need independently calibrated controls and a measured stationary response. A real stamp would also need a measured arrival and release mechanism. Neither can be certified by rerunning these scripts.
