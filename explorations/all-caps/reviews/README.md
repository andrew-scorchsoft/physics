# Who checked it, and what they found

All of these were AI agents. No physicist has checked it.

| Check | What they were given | Result |
| --- | --- | --- |
| Referee 4 | [The proof](../PROOF.md) | No fatal error and no gap. Re-derived each step by hand and with separate algebra checks, and opened a source for the pulsation equation. No star beat the limit in 400 random layered stars at each of 5 caps, plus 3,000 with very soft cores at each of 3 caps. A separate stability test agreed for 240 of 240 stars. It corrected one remark on Maeda's variable |
| Referee 6 | Only the changes made after referee 4 | Every proof step is right, including the extra step in Lemma 8. Our remark on Maeda's variable was still wrong in part: it holds only near the centre. No theorem uses it |
| Blind rebuild | Only the statement of (H*) | Its own program, with different software, proves (H*) directly for every cap. It then reviewed our program and found no gap. [Details](../certificate/rebuild) |
| Cold reader | The finished paper, [G10](../../../papers/gravity/gravity-10) | Nothing fatal, and every equation and lemma re-derived. Six errors outside the main argument, including one unfair to Maeda, five steps cut too short, and some overclaiming. All fixed |
| Reader of those fixes | Only the changed text of G10 | Every changed proof step is right. Five wording fixes, now made and not read again |

The numbering carries on from [critical-cloud](../../critical-cloud/reviews), where referees 1 to 3 worked. The last rewording of that remark hasn't been read again. The scripts are in [`referee-4`](referee-4).

Referees 4 and 6 read the hand proof, and the rebuild covered the computer part. Nobody but the author has checked both together.
