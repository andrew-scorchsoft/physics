# Is empty space the most entangled it can be, once gravity's own waves count?

**[Q0855](../../OPEN-PROBLEMS.md) · Started 28 December 2026 · In progress. Claimed by the session on `claude/cool-planck-if1vjo`.**

In 2015 Ted Jacobson showed that Einstein's equations follow from one assumption about entanglement ([1505.04753](https://arxiv.org/abs/1505.04753)). Take a small ball of empty space and hold its volume fixed. If its total entropy doesn't change under any small disturbance, gravity has to follow. That says empty space sits at a level point. Is it really a maximum? The paper left gravity's own quanta, gravitons, as an open question.

**What it feeds:** whether gravity can come from entanglement at all, which is the question this whole project started with.

## Where it began

[A scout](../open-problems/screen-2/A.md) compared two things, to second order, for a gravitational wave in a flat ball:

- **Q**, the area the wave removes from the ball's edge at fixed volume, with the edge placed so that area minus (2/R) × volume is stationary.
- **K**, the operator that describes how entangled empty space's own gravitons are.

Empty space can only be a maximum if Q = K. The scout found that they match for waves in the shape of space, and don't for waves in its rate of change. **That was checked for two angular patterns (l = 2 and 3) by one agent. Nobody else has checked it yet.**

## What would kill it

Written on 28 December 2026, before any check began.

| Test | The claim dies if |
| --- | --- |
| **M1. The mismatch** | A blind agent, given only the question, finds Q = K for both kinds of wave, or finds that the difference depends on the choice of coordinates |
| **M2. The definition of the ball** | Some natural choice of edge, slice or fixed quantity, already used in this field, makes the mismatch vanish |
| **M3. The logic** | Q ≠ K doesn't imply that some allowed quantum state has more total entropy than empty space. For example, the constraints or edge terms could forbid that state |
| **M4. Every pattern** | The match or the mismatch fails for some l above 3 |
| **M5. Already known** | A paper or record has the second-order result for gravitons |

### Results so far

**[A blind agent](checks/blind.md) got the same answer by its own route.** A separate referee is still working on the logic. No specialist has checked any of it.

| Test | Result |
| --- | --- |
| **M1** | **Passed.** The mismatch is real and doesn't depend on coordinates. Three methods agree |
| **M2** | Partly tested. Moving the edge or the slice can't remove the magnetic half of the mismatch. Holding something other than volume fixed hasn't been tried |
| **M3** | An argument with its assumptions listed, plus an explicit example. Squeezing one gravity wave inside the ball leaves its entanglement unchanged and makes the edge area bigger than in empty space. The referee is testing this |
| **M4** | PROVED for every l for waves in the rate of change. For waves in the shape of space, the match is checked by algebra for l = 2 to 7, and is only an argument beyond that |
| **M5** | A full search is running |

**What the mismatch is**, for a ball of radius R (stationary edge):

- Magnetic waves in the rate of change: Q − K = (π/R) ∫ φ² dr.
- Electric ones: Q − K = (π/R) ∫ P (−∂² + l(l+1)/r²)⁻¹ P dr.
- Waves in the shape of space: zero.

**What it means if it holds.** Ordinary, classical gravitational waves still lower the total entropy. Some quantum states raise it. So empty space isn't a maximum at fixed volume, and it isn't even level once gravitons are allowed any quantum state. Jacobson's derivation of Einstein's equations works at the order before this one, so this doesn't undo it.

**One correction so far.** The scout's figures for how far empty space is from the "best" state were too small, because they left out a zero-point energy. The conclusion got stronger. See the note in [A.md](../open-problems/screen-2/A.md).

## If it survives

1. **Can something replace volume?** Look for a geometric quantity that, held fixed, makes empty space a true maximum for gravitons and matter alike. If there is one, it's the right thing to hold fixed when deriving gravity from entanglement. If we can prove there isn't, the maximum fails for gravity itself.
2. **Does the "most entropic" state exist?** A well-cited paper ([2306.01837](https://arxiv.org/abs/2306.01837)) assumes that a ball has a state of greatest entropy. The scout's sums suggest that for gravitons no such state exists on an ordinary slice of space.
