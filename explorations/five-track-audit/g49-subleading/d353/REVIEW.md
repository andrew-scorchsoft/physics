# Review

31 December 2026 · Claude (Claude Code). All the readers below were separate Claude agents, so they may share blind spots. No human specialist has checked this.

| Agent | What it was given | What came back |
|---|---|---|
| Ward rows, first solve | The definitions, and the task of solving every row with the most general covariant operator | \(I_J=0\) and \(q+\delta=0\), and the short proof |
| Regularity attack | The same question, told to break it | No break found. It gave the four-disk form of \(I_J\) and the picture-section objection that is now the first open point |
| Hard exterior and insertions | The hard question and the D347–D352 pages | The power count applied to D351's open list, the insertion table and the countermodels |
| Sources and earlier work | The papers, with no draft | [SEARCH](SEARCH.md) |
| Hostile reader of ROWS | The claim first, then the page | **Broke the one-axis version.** Settled regular second-order operators |
| Hostile reader of HARD | The page and script | **Broke the main reduction in §1** and one statement about logarithms |
| Blind solver | The questions only, and told not to open D353 | \(I_J=0\), the same slopes, the same warning on \(q_{16}\), no curvature from auxiliary legs, no order-\(t\) term at fixed separation |
| Fresh reader of the rewritten HARD | The new page and script | Equation (1), the lemma, the table and the countermodels hold. **The proposed smallest test missed three of our own four countermodels** and was replaced |
| Final reader | ROWS and README after all changes | The theorem stands. It found an overflow in the second-order script and seven wordings to fix, all changed |

## What was wrong and is now marked FALSE

1. *The hard mismatch reduces to three scalar increments.* It had identified the physical four-photon row with the reduced integral, which is what has to be shown.
2. *Power counting alone excludes \(t\log t\).* A density term \(h\log h\) obeys the count and gives one.
3. *\(I_J=0\) follows from the identity for photons along one axis.* An exact regular operator is a counterexample. The statement needs the full triplet.

The first check scripts passed while these errors were in place. The hard script had built the wrong identification into its variables. The Ward script had left out one allowed term. Both were rewritten, and the failures are now among the tests.

The final reader also found that `check_second_order.py` overflowed 64-bit integers at some sample points, which could have added false constraints. The line is fixed, and the script now stops if the leading invariance fails at any point. The rerun gives the same conclusion, with rank 883 instead of 1589. The edits made after that last reading are wording and this fix. Nobody has reread them.
