# P31 finite checks

**NUMERICAL (exact rationals).** All 98 comparisons passed. Maximum absolute discrepancy was zero. These are 62 distinct settings once redundant copy counts for the three controls are removed. A separate implementation of the smallest two-port, three-copy case also agreed with the factorised enumeration.

The independent tester (OpenAI Codex, 29 December 2026) checked that [the freeze](FREEZE.md) and the original P28 entry, now [P31](../../registry/predictions.toml) were already committed on the remote branch at `447593fdc74c19889e7935d21504d548f7b3b019` before running any case. No samples, seeds or fitted tolerances. Any nonzero difference fails.

From the repository root with Python 3.12 and the standard library, run

```sh
python explorations/requirements-for-complexity/test_frozen.py
python explorations/requirements-for-complexity/test_frozen.py --exact
```

The second invocation prints every observed fraction, frozen prediction and absolute difference. The program exits unsuccessfully for any discrepancy.

## Grid and observations

For each of the five rows below, use k in {2, 4, 8}, T in {1, k} and r in {1, 3, 5}, plus the held-out (k, T, r) = (6, 3, 7). That gives 19 comparisons per row. Each control has seven distinct (k, T) settings because r has no effect. The displayed decimals are rounded only for reading. Success means **every answer correct in every epoch**.

| Channel or control | Held-out success | Differences in 19 comparisons |
| --- | ---: | ---: |
| Independent erasures, probability 1/4 | 0.9994508261 | 0 |
| Independent flips, probability 1/8 | 0.8934609447 | 0 |
| One outage per epoch with probability 1/4 | 0.4285011888 | 0 |
| Perfect local delivery | 1 | 0 |
| Isolated store, uninformed peer | 1/262144 | 0 |

The separate parity hub has one epoch and independent erasures of probability 1/4. All three comparisons passed.

| Ports | Enumerated success | Absolute difference |
| ---: | ---: | ---: |
| 2 | 23/32 | 0 |
| 3 | 155/256 | 0 |
| 5 | 7331/16384 | 0 |

## How the observations were generated

[The script](test_frozen.py) computes all observed laws before calling the prediction function.

- For independent copies, enumerate each fault vector, input bit, query bit and fallback coin. Read the first surviving cell or compare the two vote totals for majority. Accumulate probability on success and failure. Combine independent ports and epochs by propagating two states, still perfect and already failed. This sums over histories with equal future behaviour without listing the entire run.
- As a separate cross-check, enumerate all six fault flags together for (2, 1, 3) with all two-bit messages, masks and guesses. Use integer multiplicities and the median of the received samples. The joint enumeration gives 16129/16384 for erasures and 60025/65536 for flips.
- For the controls, enumerate whole messages and masks. Deliver the stored word locally or enumerate every guessed word for disconnected peers. For the shared gate, draw the outage flag once for the entire word, then use the relevant delivery rule. The outage replaces independent damage in this control.
- For the hub, explicitly encode each message into the hub bit and parity cells, erase each physical cell once and share that realised hub across ports. Enumerate independent guesses for missing outputs and all query masks. Normalise within each fault pattern before weighting it, since different patterns require different numbers of guesses.

These checks concern only the specified finite channels. They cannot establish an asymptotic bound, an ability to learn under different faults or performance on hardware. Whether an optimal jointly encoded family can beat the repeated-copy costs is a separate question.
