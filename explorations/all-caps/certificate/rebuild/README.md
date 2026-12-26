# The second, independent check of (H*)

A separate agent wrote this from the statement in [PROOF.md](../../PROOF.md) alone. It had a full result before it opened the first check. It uses the CAPD library instead of hand-written interval code.

It proves (I1) and (I2) of PROOF.md section 6 **directly**, for every `s` and `th` from 0 to 1. So it doesn't need the hand steps that the first check relies on. It has one short written argument of its own, about the centre, in [NOTES.md](NOTES.md).

| Run | Cells | Failed |
| --- | --- | --- |
| Main check: `c P/n < 1` and `c >= 0` | 29,309 | 0 |
| Lemma 10's condition, a second route to (I1) | 4,225 | 0 |
| Comparison with ordinary numerics at random points of 60 cells (`numcheck.py`; count as reported by the agent) | 42,740 values | 0 outside |
| Three controls asked to prove something false | | all fail, as they should |

`leaves.tar.gz` lists every cell. Unpack it, then `python3 cover.py out` confirms with exact fractions that they fill the square with no gaps or overlaps. NOTES.md says how to rebuild CAPD and rerun it all, which takes about 25 minutes on two cores.

The session's lead agent reran the cover check and 2 of the 256 strips, and got identical files. It didn't rerun the rest.

[`review`](review) has the code used to test the first check.
