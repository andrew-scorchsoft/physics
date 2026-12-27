# Scores for our own questions, and an attack on the dominoes

27 December 2026. One AI agent that proposed none of this. No specialist has checked it. Nothing here meets the bar.

## Short answer

- **Best question:** D15, which charge rule keeps space smooth. It's already running. None of the 17 is a better use of time.
- **Do next:** the cheap half of D16. Are the static stars stable before they run out?
- **Fix before anyone starts:** D19 rests on a misreading, and D27's first step is already done.
- **Delete:** D18 and D28.
- **Dominoes:** one of the four survives, and it's small. No link settles a problem as the work stands.

## Part 1: scores

Importance counts twice, so the maximum is 35.

| ID | Importance | Tractable | Checkable | Data | Novel | Fit | Total | |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| D24 | 3 | 3 | 4 | 5 | 3 | 4 | **25** |  |
| D25 | 3 | 3 | 4 | 5 | 3 | 4 | **25** |  |
| D15 | 3 | 4 | 4 | 1 | 4 | 5 | **24** |  |
| D22 | 2 | 4 | 5 | 3 | 3 | 5 | **24** |  |
| D19 | 3 | 3 | 4 | 1 | 3 | 5 | **22** |  |
| D16 | 4 | 2 | 3 | 1 | 4 | 3 | **21** |  |
| D17 | 2 | 3 | 4 | 1 | 4 | 5 | **21** |  |
| D21 | 3 | 2 | 3 | 3 | 3 | 4 | **21** |  |
| D29 | 3 | 2 | 3 | 4 | 3 | 3 | **21** |  |
| D14 | 2 | 3 | 3 | 1 | 4 | 5 | **20** |  |
| D20 | 2 | 4 | 4 | 1 | 3 | 4 | **20** |  |
| D27 | 3 | 2 | 4 | 1 | 2 | 5 | **20** |  |
| D30 | 2 | 3 | 4 | 2 | 3 | 4 | **20** |  |
| D23 | 2 | 2 | 4 | 2 | 3 | 4 | **19** |  |
| D26 | 2 | 3 | 3 | 3 | 3 | 3 | **19** |  |
| D28 | 2 | 3 | 4 | 1 | 3 | 4 | **19** | Delete |
| D18 | 3 | 1 | 2 | 1 | 4 | 3 | **17** | Delete |

Reasons are in `scores.json`. No question scores 5 for importance. D16 is the only 4. D24 and D25 edge past D15 because public data exists, not because they matter more. D25 also has to wait for a reply.

### What would change the list

**D19 has a wrong premise, and so does Q0215.** Both say known five-dimensional models have a total of at least three.
- In [2309.15152](https://arxiv.org/abs/2309.15152), three is the smallest total in *four* dimensions. Its Table 3 lists a five-dimensional model of rank 2 with no hypermultiplets, which gains one vector on a circle.
- [2602.22354](https://arxiv.org/abs/2602.22354), section 4.3.3, lists a five-dimensional model with two vector multiplets and no hypermultiplets. So the known total is already two.
- **The corrected question:** can a five-dimensional model have a total of one or none, or a four-dimensional one have less than three?
- **A hint (ARGUED, not refereed):** in type II orbifolds of this kind, the unshifted part gives one vector multiplet, plus one for each direction left fixed on the broken side, plus any Ramond fields. A single rotation in five dimensions always leaves a direction fixed, so cyclic groups can't go below two. Only a non-cyclic group could reach one. The catch is that with nothing left fixed, there's less room for the shifts that remove extra fields.

**D27's first step is already proved.** Our own Corollary 2b (R36, `explorations/wave-1/t02-05/PROOF.md`) shows that the average of two strings passes at half supersymmetry at low energy, given the published parity rule. R90 excludes it at three quarters, with an extra symmetry. Only the heavy poles are left.

**D22 looks true in the simplest case.** I ran its kill test for one slow density jump, on a coarse grid. The most compact stable star found reached 99.98%, 99.99% and 99.99% of the no-jump limit, for caps on the squared sound speed of 0.2, 1/3 and 0.5. Nothing beat it. This is NUMERICAL, one method, one jump. The no-jump control came within 0.04% of the limit. The script is `src/slow.py`.

**D20 has a published objection to answer.** [0807.1749](https://arxiv.org/abs/0807.1749) says the even-number rule puts no limit on light particles, because a heavy doublet can have a Majorana mass. For a single left-handed doublet that looks doubtful: the only invariant made from two doublets is antisymmetric, for both groups, so the mass term should vanish. I checked the invariant by computer, but not whether the paper means something else. **Don't say in public that it's wrong.** It needs a second reader first.

**D14 has half its answer.** With very little matter, the path of solutions must turn back near the old limit, whatever the field's shape (ARGUED). So some weight threshold is almost certain. Only its size is unknown.

### Delete

- **D18.** There's no agreed quantum rule for a sum over webs, so the toy rule we pick decides the answer. Keep it as a sentence in the paper that proves R100.
- **D28.** It repairs our own example, and its likely end is its own kill condition. Leave it as a line in the paper.

D26 is the next weakest. An earlier scorer already warned that it may swap one convention for another.

### Does my scale match D01 to D12?

**Not a blind comparison.** The old scores are in the same file as the scoring table, so I saw them before I'd written mine. Treat any agreement as weak evidence.

- **Close for most.** The old scores run from 20 to 28 and mine from 17 to 25.
- **I'm about one point stricter on importance for stars.** I'd give D01 and D04 a 3, not a 4, which takes two off each total.
- **D22 at 2 and D12 at 3 fit together.** D22 closes a gap that D12 left.

## Part 2: the dominoes

| Domino | List it? | Chance | Links left | Links cut |
| --- | --- | ---: | --- | --- |
| 1. Charged stars with a strong edge field | **Yes, but narrower** | 3 | Q0976 narrows, Q0882 narrows | Q0885 |
| 2. Matter on discrete spacetime | No | 2 | None | Q0060 |
| 3. Scan of non-cyclic groups | No | 2 | Q0215 narrows, once corrected | Q0188 |
| 4. Six-particle rules | No, fold into K15 | 2 | Q0148 narrows, weakly | Q0420 |

**1. Charged stars.** The spinless and spin-half questions share a solver, but neither answer leads to the other. K09 already covers the spin-half one. What's left is one question that bears on two problems. Q0882 needs you to accept hidden singularities as the judge between versions of the rule.

**2. Discrete spacetime.** Q0060 compares two formulas on the same web. A rule for a changing mass isn't part of either ([2306.12484](https://arxiv.org/abs/2306.12484), around the quoted passage).

**3. String scan.** A shared lattice code isn't a link. [2607.15349](https://arxiv.org/abs/2607.15349) already builds non-supersymmetric models from non-cyclic groups. What Q0188 lacks is the energy at two loops.

**4. Six particles.** Q0420's islands come from four-particle rules with full supersymmetry ([2406.03543](https://arxiv.org/abs/2406.03543)). A six-particle test with half of it doesn't move them.

What each would change, and a first step, are in `dominoes.json`. I didn't attack the fifth.

**One more to check:** K09 says the spin-half work would *settle* Q0885. Static solutions can't, and the quoted question is about spinning bosons. "Narrows" is fairer.

## Part 3: what I'd do first

**D15, which is what's running now.** So the answer to "is there something better?" is none.

- **Why it's worth finishing:** two codes agree on the endings, and the prediction about throats has numbers that can fail.
- **What limits it:** a smooth solution ending isn't a singularity being exposed. The latest notes say nothing blows up at the throat endings. Without a stability test, a specialist can set the whole thing aside.
- **So do the first half of D16 next,** before more static runs. If the star goes unstable early, the end points don't matter.
- **If a second job is wanted,** take D24. Start with its cheapest kill: find out which redshifts each published sample used.

## How far to trust this

- Scores are judgement calls by one agent.
- The search was light: about 30 arXiv abstract queries, plus the papers named above, opened in part and mostly by word search. "Not found" means little.
- I relied on the project's own notes for 1709.07880, 1509.01647, 2503.05862, 2201.08380 and 2112.05054.
