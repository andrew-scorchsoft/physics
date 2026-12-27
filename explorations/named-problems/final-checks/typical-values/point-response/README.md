# Do typical and RMS responses grow at the same rate?

27 December 2026 · AI ran this, and no specialist has checked it · NUMERICAL

[Theorem 15](../weak/README.md) says that for weak enough noise they do, at a rate close to c√ε. Until now no simulation had looked. We put a unit source at one point of a four-dimensional sprinkling and read the field at receivers straight ahead of it in time. There are 120 sprinklings at each noise level.

| ε | Layers | RMS slope, τ = 4 to 7 | Median slope, τ = 4 to 7 | c√ε |
| --- | --- | --- | --- | --- |
| 0.05 | 6 | 0.22 ± 0.02 | 0.17 ± 0.04 | 0.28 |
| 0.1 | 6 | 0.32 ± 0.03 | 0.37 ± 0.05 | 0.40 |
| 0.2 | 6 | 0.53 ± 0.02 | 0.56 ± 0.04 | 0.56 |
| 0.3 | 6 | 0.81 ± 0.03 | 0.80 ± 0.04 | 0.69 |
| 0.05 | 8 | 0.17 ± 0.02 | 0.18 ± 0.04 | 0.23 |
| 0.1 | 8 | 0.27 ± 0.02 | 0.33 ± 0.04 | 0.33 |
| 0.2 | 8 | 0.41 ± 0.02 | 0.43 ± 0.04 | 0.47 |
| 0.3 | 8 | 0.66 ± 0.03 | 0.65 ± 0.04 | 0.57 |

Slopes are per smearing length. [slopes.out](slopes.out) also has the later half of each run.

## What it shows

- **Typical and RMS responses grow together here.** The median is about two-thirds of the RMS throughout, which is what a bell curve gives (0.67). So rare sprinklings aren't driving the growth over these times.
- **√ε isn't a good guide between 0.05 and 0.3.** From 0.1 to 0.3 the RMS slope rises about 2.5 times, and √ε would give 1.73. Kaneko's rates rise 2.4 and 2.7 times. So a nearly linear rise isn't special to their signal.

## What it doesn't show

- **It doesn't test the limit in Theorem 15.** That needs much weaker noise and longer runs.
- **These aren't late-time rates.** They're slopes over a short stretch, and receivers in one sprinkling aren't independent. The errors come from resampling whole sprinklings.

## Checks

- [naive.cpp](naive.cpp) is a second program that shares no code with [simulate.py](simulate.py) and counts by brute force. The RMS at ε = 0.3, τ = 6 is 10.6 ± 0.3 against 11.2 ± 0.7 for six layers, and 3.76 ± 0.11 against 3.87 ± 0.24 for eight. At ε = 0.1, τ = 5 it's 0.113 ± 0.003 against 0.103 ± 0.007, and 0.063 ± 0.002 against 0.059 ± 0.004.
- The mean over sprinklings follows the exact averaged response.

To run it again: `python3 simulate.py 0.1 8 30 101 out.npz`, then `python3 slopes.py`. The data used here had seeds 401 to 403 (ε = 0.05, τ to 7, 40 runs each), 101 to 104 (0.1, 8, 30), 301 to 303 (0.2, 10, 40) and 201 to 204 (0.3, 11, 30).
