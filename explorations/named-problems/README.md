# Solving problems that physicists say are open

**26 and 27 December 2026. Finished. Nothing here meets the bar.** Results are R100 to R105, claims C17 to C20, prediction P15 and new ideas T04-107 and T04-108.

Another session is building [a list of open problems named in papers](https://github.com/andrew-scorchsoft/physics/blob/claude/loving-einstein-edef49/OPEN-PROBLEMS.md). This folder is about solving some of them. The Q numbers are that list's.

## What we're trying to do

We want a real step forward, ideally towards unification. Our own 1,000 ideas mostly turned out to be published, trivial or false. A problem from a paper fixes one of those faults: we know somebody wants the answer. It doesn't fix the other two. It may have been solved since, or its answer may be easy and unimportant.

So we picked by four tests, before any scoring:

1. **An answer changes what someone does next.** Mostly that means how quantum theory and gravity fit together.
2. **One finite calculation or argument can decide it.** We skipped famous problems that need a new idea nobody has had, and anything that needs a supercomputer.
3. **"No" is as useful as "yes".**
4. **No live branch is working on it.**

## The eight candidates

| Problem | Asked in | What would decide it |
| --- | --- | --- |
| Q0070 · Does the Page geometry have exactly one unstable direction? | 2504.00900 | The full spectrum of one operator |
| Q0232 · Do black holes make distant signals as weak as they can be? | 2601.22077 | A proof, or matter that makes them weaker |
| Q0097 · Does entanglement across time obey strong subadditivity? | 2507.17847 | Free particles, where the answer can be calculated |
| Q0389 · Can every particle state be made at one point on the edge of flat space? | 2311.09869 | A proof, or a state that can't be |
| Q0031 · Can waves on a discrete spacetime evolve without blowing up? | 1903.11544 | Search one known family of wave equations |
| Q0059 · How coarse must discrete spacetime be to suppress webs that aren't spacetime? | 2405.14059 | An exact sum over two-layer webs |
| Q0214 · Why do some five-dimensional string theories always have an even number of forces? | 2309.15152 | A hidden consistency condition, or an odd example |
| Q0282 · Is total energy still positive when light and electrons have negative energy in places? | 2612.03733 | Known energy limits for those fields |

## What the search found

| Problem | Verdict | Why |
| --- | --- | --- |
| [Q0070](q0070/SCREEN.md) | Dropped, KNOWN | Answered on Zenodo and GitHub in October and November 2026: there's exactly one. Our own numerical check agrees |
| [Q0232](q0232/SCREEN.md) | Dropped | The source paper already proves the careful version. The general version looks false, though nobody has refereed our counterexamples |
| [Q0097](q0097/SCREEN.md) | Dropped, FALSE | A flat strip in four dimensions breaks the rule, using published formulas. Only one agent has checked the argument |
| [Q0389](q0389/SCREEN.md) | Dropped as worded | The answer looks like no: single points on the edge can't make two particles flying apart. Most of this was published in autumn 2026. A small question is left over |
| [Q0282](q0282/SCREEN.md) | Dropped | It follows in a paragraph from the source paper's own conjecture, and it would tell us little |
| [Q0214](q0214/SCREEN.md) | **Answered, NUMERICAL** | The even pattern isn't a law: [one model has 7](q0214/orbifold/REPORT.md), and it [survived an independent rebuild](referee-orbifold/REPORT.md). A second, with 11, was a bug. Where a hidden Q8 symmetry holds, [a rule](q0214/anomaly/REPORT.md) makes forces plus matter even. The model [obeys it](q0214/anomaly/RECONCILE.md), and [a recount agrees](referee-loci/REPORT.md) |
| [Q0031](q0031/SCREEN.md) | **Answered, mostly PROVED** | On average yes, but others [published that first](PRIOR-WORK.md). What we add is [a proof](q0031/no-go/REPORT.md) that the noise grows without limit for a wide class of step-by-step rules. [A referee](referee-nogo/REPORT.md) couldn't break it, and [a blind agent](blind-noise/REPORT.md) proved it again. Kaneko saw the growth first and asked why. [What escapes](q0031/escape/REPORT.md), [refereed](referee-escape/REPORT.md): a free field with its mass built in, and forces too weak to scatter much. Realistic forces aren't covered. [Our first test against Kaneko's runs](kaneko-test/REPORT.md) guessed some of their settings wrongly, so we [redid it](final-checks/kaneko-definitions/README.md). **Written up as [Gravity 13](../../papers/gravity/gravity-13/README.md)**, after [another round of checks](final-checks/README.md) |
| [Q0059](q0059/SCREEN.md) | **Done, partly answered** | The published threshold isn't sharp. The main point, that rare webs can carry the sum, [was published in October 2026](https://doi.org/10.5281/zenodo.23128024). We add [two proofs](q0059/solve/REPORT.md) that the published suppression argument fails for some kinds of web, and they [survived an AI referee](referee-layers/REPORT.md). The typical kind is still open |

## How we work

1. **Search and try to kill.** One agent opens the source and the closest papers, then says whether the problem is open and worth it. It doesn't try to solve it.
2. **Solve.** A different agent works on each survivor.
3. **Referee.** A third agent gets the claim, not the reasoning, and tries to break it.

## What we learned about method

- **Search Zenodo and GitHub before solving, not after.** Our first search missed three people who had already published the stable wave equation. Several other candidates had also been answered there in the last ten weeks.
- **"Listed as open in a paper" isn't enough.** Five of our eight fell at the first check, most of them already answered or false.
- **Rebuild from scratch.** One of our two string models came from a bug that only an independent rebuild caught.
- **Referee the summary as well as the proof.** The proofs about adding matter held up. Our sentence about laboratory forces didn't.
