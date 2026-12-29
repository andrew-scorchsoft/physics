# Reproduce or continue

29 December 2026 · Claude for Andrew Ward. [Decision](README.md).

**Base.** main at 8f07d9e4. **Order of commits that matter:** claim and frozen game, P57 at 59098c46, P58 with the theorem at 5487a429, then the tests.

**Run** (Python 3.12, numpy, scipy, cvxpy; each under about a minute, except `holdout2.py`, which takes about three on four cores). Set `OPENBLAS_NUM_THREADS=1`.

~~~sh
cd explorations/shared-past
for f in order device leakage tradeoff_blind messages stability holdout holdout2; do python $f.py || echo "FAILED $f"; done
~~~

`holdout.py` and `holdout2.py` are the separate testers' programs. F20's experiment, replay and contact checks and F16's access test and replay were rerun on this branch. P51 stays failed, as recorded.

**How things were checked.** The blind solver had only the question. The device team found the joint law separately, and both turned out to match our older R413. One referee read the wave-one notes and forced five corrections, listed at the top of each note. A second tried to refute the theorem and could not. [MESSAGES](MESSAGES.md) and [STABILITY](STABILITY.md) have had no separate referee of their proofs.

**Do not repeat.** The joint curve (R413). D254 with zero, full or flagged leaks. Any claim that log₂M ebits are needed. The two-path version of the theorem (Vaseghi; Mordarski and Akhalwaya).

**Continue with** D261 first. A useful start is F20's walk with an unknown start time for each row. Compute the shift law the medium itself produces, then the least reference that restores the message protocol. A partly known shift interpolates between the two rows of the table, and that curve is not known.

**Not opened:** Zenodo 25174983, which cites the closest paper. Read it before any claim of priority.

**Numbers.** Results R645–653, finds N284–285, directions D261–262, predictions P57–58. PR #128 was open at the same time and uses R637–644, N283, D259–260 and P59–60, so there should be no clash.
