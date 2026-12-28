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

**[A blind agent](checks/blind.md) got the same answer by its own route, and [a hostile referee](checks/referee-1.md) couldn't break it.** The referee also wrote proofs that go further. **Nobody has checked those proofs yet**, so treat them as unchecked. No specialist has seen any of this.

| Test | Result |
| --- | --- |
| **M1** | **Passed.** The mismatch is real and doesn't depend on coordinates |
| **M2** | **Passed for every choice tested but one.** The referee has a proof that no local quantity on the slice can replace volume. One choice is undecided: a diamond fixed by its two tips and the time between them |
| **M3** | **Passed**, within linearised gravity and the usual formula for the total entropy. Squeezing one gravity wave inside the ball leaves its entanglement unchanged and raises the total. At this order the total has no upper limit |
| **M4** | **Passed.** The referee has a proof for every l and both parities, in four dimensions. The blind agent's formulas agree |
| **M5** | **Partly known.** [A full search](PRIOR-WORK.md) found that the general point is in print. The formula for gravitons, the match with K and the states that raise the entropy weren't found |

**What the mismatch is**, for a ball of radius R (stationary edge):

- Magnetic waves in the rate of change: Q − K = (π/R) ∫ φ² dr.
- Electric ones: Q − K = (π/R) ∫ P (−∂² + l(l+1)/r²)⁻¹ P dr.
- Waves in the shape of space: zero.

**What it means if it holds.** Ordinary, classical gravitational waves still lower the total entropy. Some quantum states raise it. So empty space isn't a maximum at fixed volume, and it isn't even level once gravitons are allowed any quantum state.

**What it doesn't mean**

- **It doesn't undo Jacobson's derivation of Einstein's equations.** That works at the order before this one, and the 2015 paper sets gravitons aside for balls much smaller than the wavelength, where counting them would be "double counting".
- **It isn't because gravitons lack conformal symmetry.** In four dimensions they have it. The area treats electric and magnetic waves differently, and the entanglement doesn't.
- **It's tiny.** Up to l = 200 the gain is about 4.4 units of entropy.

**The "most entropic" state.** The referee has a proof that the thermal state built from Q isn't in empty space's Hilbert space, for odd gravitons on an ordinary slice. If so, an assumption in [2306.01837](https://arxiv.org/abs/2306.01837) fails for the area operator we use. We haven't shown that this is the same operator as theirs. On a light cone the question is still open.

**One correction so far.** The scout's figures for how far empty space is from the "best" state were too small, because they left out a zero-point energy. The conclusion got stronger. See the note in [A.md](../open-problems/screen-2/A.md).

## What's already known

From [the full search](PRIOR-WORK.md), 28 December 2026. It didn't check the maths.

- **"Empty space isn't the state of greatest entropy" is already in print** as a general point ([2306.01837](https://arxiv.org/abs/2306.01837)). That paper puts another state in its place and leaves gravitons to "future work".
- **The matching formula for an ordinary scalar field is KNOWN** ([2012.00565](https://arxiv.org/abs/2012.00565), Corollary 5.5).
- **The mismatch for tiny balls follows in one step** from [1710.07379](https://arxiv.org/abs/1710.07379), eq. 75.
- **What we add, as far as we found:** the exact graviton formula for every pattern and any size of ball, the graviton states that raise the entropy, and the missing "best" state on an ordinary slice.
- **Who relies on the opposite:** [2212.10607](https://arxiv.org/abs/2212.10607) says the entropy "of matter and gravity in small balls at fixed volume is maximized" in the vacuum.

## Next

Written on 28 December 2026, before either check began.

1. **A fresh referee for the new proofs** (Theorems A to D). The result shrinks to the plain mismatch if Theorem B or D fails.
2. **The two gaps.** Does the diamond fixed by its two tips give Q = K for matter and waves alike? If it does, the headline changes to "hold this fixed, not volume", which would be a better result. And is our Q the operator used in 2306.01837?
