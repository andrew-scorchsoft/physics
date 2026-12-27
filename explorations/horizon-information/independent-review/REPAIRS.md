# Repairs to Gravity 24–28

27 December 2026. Andrew asked for the repairs that [the review](README.md) called for. This page says what changed and how each change was checked. No specialist has checked any of it. Nothing here meets the project's bar for a real step forward.

## What changed

| Paper | The problem | The repair |
| --- | --- | --- |
| **Gravity 27** | It didn't credit De Cesare and Oliveri. It led with 80.76, which holds only at the instant the pulse stops. It carried a second paper inside it. | [Version 2](../manuscripts/pulses/black-hole-pulse-absorption.pdf) is 10 pages, down from 17. It leads with a floor that holds at every length and strength. It gives $4\pi^2$ and $16\pi^2$ for finished pulses, with a proof that includes self-gravity. The inside of the hole is now [a separate note](../manuscripts/delay/early-pulse-and-delay.pdf). |
| **Gravity 26** | The theorem on feeding rates needed a condition that only the proofs used. | [Version 2](../manuscripts/records/matching-horizon-histories.pdf) puts it in the theorem: ingoing light must already be converging when the record starts. It shows what goes wrong without it, and says plainly that the size limit is a known area bound. |
| **Gravity 24, 25 and 28** | Three long papers shared one short idea, and much of it was known. | [Gravity 24 version 2](../manuscripts/clocks/radial-clocks-and-waves.pdf) is one short note. It credits the sources in two-dimensional gravity, warped products and optimal differentiation. Gravity 25 and 28 are marked as superseded and kept for their details. |

In the register, R212 now states the floor and R215 the readings at the cutoff. R232 is new and covers finished pulses. The limits of R174, R199, R209, R210 and R213 are spelled out, and six entries in `NEW.md` were updated.

## How the changes were checked

- **Gravity 27.** [A fresh AI referee](referees/G27-v2.md) saw only the paper. It rederived the displayed steps, checked the constants with its own code and found no error in the theorems. It caught one false sentence in the introduction and several gaps in wording. All are fixed. The fixes themselves are short and haven't had another referee.
- **Gravity 24 and 26.** [Another fresh AI referee](referees/G24-v2-G26-v2.md) rederived every numbered result and found no error in them. It caught two wrong statements in Gravity 24 about what would settle the question. The missing number tells you whether a sphere is trapped or the time-reverse of trapped, not which. And one pair of neighbouring clocks isn't enough. Both are fixed. The referee then checked the changed passages, found them right apart from small wording points, and those are fixed too.
- **Prior work.** [A separate search](literature/MERGED-NOTE-AND-FINISHED-PULSES.md) found more sources to credit. The angle in the absorption floor is the known norm of a Volterra operator. The sideways pressure in Gravity 24 is exactly that of a model by Grumiller. Some queries failed and some older papers weren't opened. The page lists them.

## What is still not done

- No specialist has read any of this.
- The existence argument in the appendix of Gravity 27 was followed by the referee but not written out again.
- The note on early pulses and delays was cut from version 1 without new mathematics, and wasn't refereed again.
- Prescribed energy (D81 to D86) belongs to the branch `research/horizon-fixed-load`. We left it alone. It goes further than Gravity 27 on that question.
- [D92](../../../DIRECTIONS.md#d92) is open: is every single finished pulse absorbed at least as much as it would be without its own gravity?
