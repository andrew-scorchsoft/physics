# Computer check of the condition (H*)

`../PROOF.md` needs one sign condition, (H*), along every star with a linear equation of state. This folder checks it with interval arithmetic, which bounds every rounding and truncation error, for all sound-speed caps 0 < s ≤ 1.

**Status: not refereed yet.** The author of the check reran it with a second compiler and a different grid. The program was then rerun once more in a clean copy and gave the same cells. A separate agent is rebuilding the check from the statement alone.

| Run | Cells | Failed | Expected |
|---|---|---|---|
| Main | 419 | 0 | pass |
| Second compiler, other settings | 485 | 0 | pass |
| Condition tightened past its true minimum | 454 | 42 | fail |
| One term lowered by 8 | 965 | 899 | fail |
| One term required positive at every point | 466 | 441 | fail |

The cells cover the whole square of caps and central densities exactly, with no overlaps (`cover.py`).

To rerun everything: `bash run.sh` (about 90 seconds on two cores; needs g++, Python, numpy, scipy). Add `sym` for the algebra checks. `run/main0.txt` and `run/main1.txt` list every cell of the main run.

The program does not test (H*) directly. It tests three related conditions, and six hand steps turn those into (H*). The steps are in the NOTES at the end of `prove.cpp`, and they need checking as much as the program does.
