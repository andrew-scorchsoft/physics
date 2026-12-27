# Pressing the dominoes

**27 December 2026. Finished.** We worked on seven of the [dominoes](../open-problems/DOMINOES.md): single pieces of work that would each move several open problems. AI agents did the work, and a different AI agent refereed every result we kept, apart from the parts marked on each page. No specialist has checked any of it.

**Nothing here meets the bar of a real step forward in physics.** Four gave useful answers to questions physicists had asked in print. Three are closed.

| Domino | Question | What happened |
| --- | --- | --- |
| [K02](k02/PROOFS.md) | Can the unproved steps in a black hole count be proved for every gauge group? | **Yes, one of them with a condition.** Three proofs. The entropy formula doesn't change |
| [K06](k06/REPORT.md) | Can a flat spot in inflation make many black holes without endless inflation? | **Yes if the energy curve always slopes downhill, no if it has a real dip.** It rests on a simplified equation for quantum noise |
| [K08](k08/REPORT.md) | Can a computer give a checkable yes or no on entropy rules for universes with a gravity twin? | **Yes, but someone had already built the tool.** We used our own to decide many members of a doubtful family |
| [K03](k03/REPORT.md) | How much do longest chains through random points vary, and [how wide do they spread](k03/BUNDLE.md)? | **As surface-growth theory predicts, with two space dimensions.** With three, the length power isn't settled |
| [K10](k10/REPORT.md) | Do exact random-matrix statistics tame the end of a closed two-dimensional universe? | **No, not by this route.** They make it worse |
| [K01](k01/REPORT.md) | Can one formula give the blur that graviton noise causes in any quantum object? | **Already published.** Along the way we found a slip in one paper |
| [K14](k14/REPORT.md) | Do gravity's infinite symmetries fit together once both graviton spins are allowed? | **Already published.** They do at the lowest order and don't at one loop |

## What we learned about working this way

- **Three of the seven were in print already,** in whole or in large part. A full search first saved most of the effort.
- **Referees changed every report they checked.** All six had at least one false statement, and at least four were missing credit to earlier work. No domino's main answer fell. (K14 wasn't refereed.)
- **Published theorems can fall.** On K08 we credited a 2020 theorem that a November 2026 paper had refuted. We and the referee both missed it.
- **A referee who works out the answer first catches more.** That's how we found that the bundle's shape had been measured against the wrong variable.

## What to try next

- **K02:** show that the one solution dominates the count. That's the step that would matter most, and nothing here touches it.
- **K06:** work out the quantum noise along each rare path.
- **K10:** paths that thread through handles, once someone defines them properly.
- **K08:** three-group members with no group of one, using the same averaging trick.

We left K09 alone, because it's already claimed, and stayed away from the live branch on causal set noise (T04-24).

**K02 was done twice.** Another session claimed it later the same morning, on the branch `research/k02-bethe-cardy`, after our proofs were on this branch. It reports the same answers as ours for the uniqueness step and for the bound in the paper's two examples. We compared the stated results, not the proofs line by line. It adds an explicit limit for three families of groups. We haven't refereed that work, and whoever merges second should join the two.
