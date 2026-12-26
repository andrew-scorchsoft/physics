# Claims locked before opening the hidden half

Written 26 December 2026, after 75 tests on the open half and before any hidden-half value was looked at. The code is `scripts/claims.py`, run once as `python claims.py hidden`. No second tries.

**A pass means:** the hidden half gives the same direction with a one-sided p below 0.05. We then multiply each hidden p by 5, because five claims are tested.

| Claim | Statistic | Open half | Prediction |
| --- | --- | --- | --- |
| C1. Since 1990, new particle results disagree more and more with the average of earlier ones | Spearman rank correlation between year and size of pull, 1990 on. Leaves out partial-wave analyses, reviews, fits and theory. p by resampling whole particles | +0.103, n = 1,550, p = 0.0035 | above 0 |
| C2. Partial-wave analyses scatter far more than their error bars allow, compared with all other results | log of the ratio of robust spreads, results from 2010 on. Partial-wave means PDG technique code DPWA or IPWA. Same resampling | 1.03 (a factor of 2.8), n = 328, p = 0.0005 | above 0 |
| C3. Nuclear masses that were guessed from trends turn out better than their stated errors | robust spread of (later measured − earlier guessed) / combined error, tables 1995→2003→2012→2020. p by resampling 6×6 blocks of the nuclear chart | 0.707, n = 317, p = 0.001 | below 1 |
| C4. Nuclear masses that were actually measured turn out worse than their stated errors, even now | robust spread of (2020 − 2012) / √(old² + new²), for masses whose error at least halved. That denominator is the most generous one honest errors allow. Same block resampling | 1.40, n = 147, p = 0.0015 | above 1 |
| C5. BaBar and Belle report higher decay rates than LHCb for the same decays | mean of (BaBar or Belle − LHCb) / combined error, one number per decay, clipped at 3. p by random sign flips | +0.42, n = 49, p = 0.0013 | above 0 |

## Weak points, noted in advance

- The particle halves aren't fully independent. One paper can measure particles in both halves, and one partial-wave paper covers dozens of resonances. **Declared second check, reported whatever it says:** repeat C1, C2 and C5 on the hidden half after dropping every result whose paper also appears in the open half.
- Nuclear masses are linked through a network of reactions, so neighbouring blocks aren't fully independent either.
- C5 already has a dull explanation waiting: LHCb is usually more precise, and an error bar that grows with the measured value makes imprecise results look high.
- C2 is close to common knowledge among specialists. We lock it to measure its size.
- We expect C3 and C4 to have been noticed by the people who make the mass tables.

---

## What happened (added after the single run of `scripts/07_hidden.py`)

| Claim | Hidden half | p | p × 5 claims | Verdict | Second check, shared papers removed |
| --- | --- | --- | --- | --- | --- |
| C1 | +0.101, n = 1,434 | 0.0005 | 0.0025 | Passed | Weakened: +0.056, p = 0.095 |
| C2 | 0.822 (a factor of 2.3), n = 326 | 0.0005 | 0.0025 | Passed | Couldn't be done: too few partial-wave results left |
| C3 | 0.613, n = 276 | 0.0005 | 0.0025 | Passed | Not applicable |
| C4 | 1.06, n = 161 | 0.27 | 1 | **Failed** | Not applicable |
| C5 | +0.13, n = 44 | 0.26 | 1 | **Failed** | +0.02, p = 0.48 |

0.0005 is the smallest p that 2,000 resamples can give, so read it as "0.0005 or less".
