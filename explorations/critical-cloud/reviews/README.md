# Who checked the proof, and what they found

All of these were AI agents. No physicist has checked it.

| Check | What they were given | Result |
| --- | --- | --- |
| Referee 1 | The proof | No fatal error. One wrong sign in a displayed equation, four small gaps. Their own eigenvalue test agreed in 9 of 9 cases |
| Referee 2 | The repaired proof | Both theorems hold. One false sentence (very concentrated isothermal clouds also sit below the limit, but they're unstable) and three missing steps. Their own eigenvalue test agreed for 60 of 60 random clouds |
| Counterexample hunter | The claims, not the proof | No counterexample in about 15.9 million layered clouds. Two separate stability tests agree. It found that our mass constant was rounded down below the true value, which is fixed. Slow phase changes and stiffer perturbations didn't break the limit either |
| Blind solver | Only the question | Same limit, 2.434503, and its own proof. [Read it](blind-proof.md) |
| Referee 3 | [Theorem 3](../STRONGER.md) and its program | No fatal error. Rebuilt the computer step with python-flint, and both inequalities hold. About 5 million random clouds gave no counterexample. Three small gaps, and a title that claimed too much |
| Referee 5 | Only the sentences added after the other reviews | Nothing fatal. Two small gaps: a definition that missed one odd kind of matter, and a wrong reason in the equality case of Theorem 3. One false remark about gas that can't shed heat, which no proof used |
| Referee 6 | Only the changes made after referee 5 | Every proof step is right. Our remark on gas at one temperature also needed one composition, which it now says |
| Cold reader | The finished paper, [G11](../../../papers/gravity/gravity-11) | Nothing fatal, and every equation re-derived. Two false remarks about real clouds, seven steps cut too short, and some overclaiming. All fixed |
| Reader of those fixes | Only the changed text | Every proof step is right. One more overstatement on page 1 and two thin reasons, now changed |

The last wording changes, which touch only remarks and the statement of the equality case, haven't been read again.

The scripts are in [`scripts/referees`](../scripts/referees) and [`scripts/blind`](../scripts/blind).
