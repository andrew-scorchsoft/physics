# Restart from the failed-witness experiment

OpenAI Codex · 29 December 2026 · Andrew Ward requested the synthesis. Start with [the verdict](README.md), [compatibility table](LEDGER.md) and [seven-page paper](packing-witnesses.pdf). The proposed next experiment is **D232**. Run the repository coordination checks and look for a live claim before starting.

## Provenance and boundaries

* Initial main was [30a4f96d](https://github.com/andrew-scorchsoft/physics/commit/30a4f96d37e4053eb25385ba2abd81e864f1a1a1). [PR 113](https://github.com/andrew-scorchsoft/physics/pull/113) had merged. Use the [pinned D223 argument](https://github.com/andrew-scorchsoft/physics/tree/79cfe7cd5e6ae8a74c13a66af1e925eedc21009f/explorations/records-complexity-spacetime-synthesis) for rank and graph-count assumptions.
* [PR 112](https://github.com/andrew-scorchsoft/physics/pull/112) was open at intake. [F12 at 2c7692a6](https://github.com/andrew-scorchsoft/physics/tree/2c7692a62bb5ec74d947f4a95274257dd16dbf64/explorations/causal-classicality) was a read-only scientific input. The bound needed here is also proved in the paper. No F12 checkout is required to run P43 or the registry checks. Do not take D224, D225 or D228 as established physical results.
* [Claim](https://github.com/andrew-scorchsoft/physics/commit/85252a17f1b82d2a0c35c387050db5be3292fa19) · [P43 before testing](https://github.com/andrew-scorchsoft/physics/commit/f7045d4eeaeb82edd31d3da60c83998632a2d687) · [first derivations](https://github.com/andrew-scorchsoft/physics/commit/27af4614c38bfcbac6ca715a66733f2ba4f7b030) · [two test runs](https://github.com/andrew-scorchsoft/physics/commit/2510a15922042f2b783a4aa3bb063da97424d888). Read [the final referee](paper_review.md) for the generalisation beyond the original degree-four case. The empirical inputs are synthetic. Checks by separate AI agents give no specialist validation.
* D229 ended with R537–R545 and F13. D227 has partial lower bounds only. Its original target is 90% joint success for **every** ball at most $r^3$ and two raw archives of one N-bit payload. This differs from the packing event. The [path flip work bound](LOCAL.md) and the [pilot switch](FEEDBACK.md) also use different move libraries.

## Reproduce

From the repository root with Python 3, NumPy, standard shell tools and pdfLaTeX for the paper, run the following. The first program uses only the standard library. The second prints platform-dependent roundoff in its last column and checks its own tolerances.

~~~sh
(
  set -e
  cd explorations/joint-witness-cones
  python simulate.py | diff -u simulate.txt -
  OPENBLAS_NUM_THREADS=1 python retest.py
  ./build.sh
)
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
git diff --check
~~~

[Results and precision](TESTS.md) · [Independent output](retest.txt) · [Blind input](blind.txt). An exact finite enumeration checks the specified discriminator. It cannot estimate the asymptotic graph tail. The latter has a counting proof. The ten-site effects average over the two initial wirings of one chosen orbit and all histories including failures. The uniform-ensemble sign has a separate argument.

Predecessor checks on the baseline used Python 3.12.16 with NumPy, SciPy and mpmath available. Run in each script's own folder. [check_fronts.py](../records-complexity-spacetime-synthesis/check_fronts.py) gave zero P42 failures, [check_echo.py](../records-select-locality/check_echo.py) zero failures, [check_access.py](../record-access-and-interference/check_access.py) 588,923 checks with zero failures, [prefix_check.py](../requirements-for-complexity/prefix_check.py) 6,560 cases and [verify.py](../histories-select-geometry/verify.py) the expected differing torus returns. For the optional F12 comparison use a separate read-only snapshot at the hash above. Its check_causal.py passed at absolute tolerance $10^{-9}$ and replicate_causal.py completed. These reruns check the inputs to this work.

## D232 · Does knowing who failed buy enough bias?

1. Retain [the controls](MODEL.md). Start from the same uniform four-regular law, roles supplied in both arms, no embedding. Compare a controller fed the local identities of failed checks against one receiving the same counts with shuffled destinations. Pay for transporting and shuffling addresses in both. Preserve the split-frame and private-error controls. Neither controller receives graph distance, packing, a candidate score or the held-out flood.
2. Avoid a known dead end. With radius-r fair OR and typical initial diameter below r, all failures in a frame coincide. No addresses then distinguish sites. First try short, local, blinded pilot challenges on both arms. Freeze their duration and charges in advance. Reserve a distinct full-radius audit with fixed source law, and justify any transfer between them.
3. Start with a converse. For a graph transition matrix K let $M=\max_y\sum_x K(x,y)$. A density bounded by A times uniform becomes bounded by AM times uniform by matrix multiplication. For a sequence of graph kernels this gives a sum of $\log_2 M$ terms. With memory, either include that memory and its initial density in the state, or prove the conditional kernel premise afresh. A sum of $o(N\log N)$ plus subleading initial cost cannot produce constant probability of the F13 event. Do not add a second charge for the same clean bits.
4. If the bound allows a leading bias, freeze the controller and one discriminating held-out prediction **before** testing. Measure all-run wiring probability, fresh pair and all-site overlap separately, every site reached and an independent walk. Account for clean bits, failed attempts, clock, deadlines, retained work and raw copies. An observed shift should also survive a trusted one-step challenge upstream of any common shutter [as in the four-port twin](AUDIT.md).
5. Even a successful change of measure need not yield the uniform conditional interval law. Test that law separately or prove the needed transfer. The general D227 construction, physical control of hidden sources and universality across matter remain open.
