# Dead ends

- **Random couplings can't find edge failures.** The 2006 two-doublet error needs the quartic part to vanish exactly along some direction. Random points never land there, so each paper needs a separate look. Only the 331 paper got one here.
- **A few local searches per point aren't enough to call a false alarm.** The minimiser missed a thin valley in the alternative left-right model and wrongly blamed our own theorem. Use the denser second look in `audit.py`.
- **No failure found in four criteria:** 1907.01963, 1508.02323, 1404.2640 and, away from the edge, 2001.08550. That isn't a proof that they are right.
- **A complete left-right rule was not reached.** We prove one missing condition and, for r4 = 0, which triplet directions matter (Theorem 3). Turning that into a closed list is still to do.
- **FALSE: "the lowest left-right direction has one triplet off or two equal triplets".** This was our first follow-up idea, based on 500 random points without an exception. The referee found an exact counterexample (see `PROOF.md`), so the idea has been taken out of `proposals.jsonl`. The published argument, that a symmetric function has its minimum at the symmetric point, fails for the same reason. Lesson: 500 clean random points were far too few.
- **The far-end test doesn't complete the alternative left-right rule.** Testing only both ends of the angle range, as 2211.08445 does, misses minima in between.
- **Don't quote the failure percentages as an error rate for the field.** The ten papers were hand-picked, and some already looked wrong on reading.
