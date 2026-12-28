# Is empty space the most entangled it can be, once gravity's own waves count?

**[Q0855](../../OPEN-PROBLEMS.md) · Started 28 December 2026 · Done. Written up as [Gravity 37](../../papers/gravity/gravity-37/README.md).**

In 2015 Ted Jacobson showed that Einstein's equations follow from one assumption about entanglement ([1505.04753](https://arxiv.org/abs/1505.04753)). Take a small ball of empty space and hold its volume fixed. If its total entropy doesn't change under any small disturbance, gravity has to follow. That says empty space sits at a level point. Is it really a maximum? The paper left gravity's own quanta, gravitons, as an open question.

**What it feeds:** whether gravity can come from entanglement at all, which is the question this whole project started with.

## Where it began

[A scout](../open-problems/screen-2/A.md) compared two things, to second order, for a gravitational wave in a flat ball:

- **Q**, the area the wave removes from the ball's edge at fixed volume, with the edge placed so that area minus (2/R) × volume is stationary.
- **K**, the operator that describes how entangled empty space's own gravitons are.

Empty space can only be a maximum if Q = K. The scout found that they match for waves in the shape of space, and don't for waves in its rate of change. That was checked for two angular patterns (l = 2 and 3) by one agent. The tests below checked it properly.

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
| **M2** | **Passed for every choice tested but one.** The referee has a proof that no local quantity on the slice can replace volume. But one choice off the slice, the diamond's volume in spacetime, seems to remove it. See below |
| **M3** | **Passed**, within linearised gravity and the usual formula for the total entropy. Squeezing one gravity wave inside the ball leaves its entanglement unchanged and raises the total. At this order the total has no upper limit |
| **M4** | **Passed.** The referee has a proof for every l and both parities, in four dimensions. The blind agent's formulas agree |
| **M5** | **Partly known.** [A full search](PRIOR-WORK.md) found that the general point is in print. **Changed later the same day:** Iizumi ([Zenodo, 1 December 2026](https://zenodo.org/records/24706813), and a manuscript of 17 December) has K for gravitons in a flat ball, and shows that it doesn't match at fixed volume. So that part is KNOWN in substance. The states that raise the entropy weren't found |

**What the mismatch is**, for a ball of radius R (stationary edge):

- Magnetic waves in the rate of change: Q − K = (π/R) ∫ φ² dr.
- Electric ones: Q − K = (π/R) ∫ P (−∂² + l(l+1)/r²)⁻¹ P dr.
- Waves in the shape of space: zero.

**What it means if it holds.** Ordinary, classical gravitational waves still lower the total entropy. Some quantum states raise it. So empty space isn't a maximum at fixed volume, and it isn't even level once gravitons are allowed any quantum state.

**What it doesn't mean**

- **It doesn't undo Jacobson's derivation of Einstein's equations.** That works at the order before this one, and the 2015 paper sets gravitons aside for balls much smaller than the wavelength, where counting them would be "double counting".
- **It isn't because gravitons lack conformal symmetry.** In four dimensions they have it. The area treats electric and magnetic waves differently, and the entanglement doesn't.
- **It's tiny.** Up to l = 200 the gain is about 4.4 units of entropy.

**A second referee has now checked the earlier proofs** ([referee-2](checks/referee-2.md)). With the volume of the *slice* held fixed, the mismatch is proved by hand for every pattern, and so is the missing "most entropic" state, after repairs. Two things in the first referee's report needed fixing: its claim that a clock changes nothing is FALSE as written, and its "no upper limit" argument had holes. The second referee wrote replacement proofs, and [another referee](checks/referee-5.md) has now checked them. They hold, with tighter wording. The "no upper limit" result is proved only at leading order: fix the number of waves first, then let G go to zero. The missing state also needs endlessly many wave patterns. With a cutoff at the Planck length, it exists.

**The "most entropic" state.** The referee has a proof that the thermal state built from Q isn't in empty space's Hilbert space, for odd gravitons on an ordinary slice. This is for the version with V₃ held fixed. On a light cone the question is still open.

**One correction so far.** The scout's figures for how far empty space is from the "best" state were too small, because they left out a zero-point energy. The conclusion got stronger. See the note in [A.md](../open-problems/screen-2/A.md).

## What's already known

From [the full search](PRIOR-WORK.md), 28 December 2026. It didn't check the maths.

- **"Empty space isn't the state of greatest entropy" is already in print** as a general point ([2306.01837](https://arxiv.org/abs/2306.01837)). That paper puts another state in its place and leaves gravitons to "future work".
- **The matching formula for an ordinary scalar field is KNOWN** ([2012.00565](https://arxiv.org/abs/2012.00565), Corollary 5.5).
- **The mismatch for tiny balls follows in one step** from [1710.07379](https://arxiv.org/abs/1710.07379), eq. 75.
- **What we add, as far as we found:** the exact graviton formula for every pattern and any size of ball, the graviton states that raise the entropy, and the missing "best" state on an ordinary slice.
- **Who relies on the opposite:** [2212.10607](https://arxiv.org/abs/2212.10607) says the entropy "of matter and gravity in small balls at fixed volume is maximized" in the vacuum.

## The answer may be: hold the volume of spacetime fixed, not space

**28 December 2026. Found by one agent ([full report](checks/gaps.md)) and matched by a blind one. The logic is still being refereed.**

A small ball of space, together with everything that can only be affected by it, makes a diamond in spacetime. Jacobson's rule fixes V₃, the volume of space in the ball. The agent tried fixing V₄, the diamond's volume in space *and* time, with the edge where A − (3/R²)V₄ is stationary. Then:

- **Gravity's waves:** Q = K, for every pattern, both parities and both kinds of wave. The mismatch is gone.
- **Matter whose stress tensor has no trace**, such as free photons: Q = K too.
- **Matter with a trace:** it fails by a known amount.

If that's right, empty space is the most entangled state of the ball after all, for gravitons and free photons, as long as the right thing is held fixed. The states that beat it do so only at fixed V₃.

The second referee has a written proof of the same thing for odd waves, for every pattern. It had seen an early note of this result, so it isn't a blind check. It didn't check the even waves.

**It also changes what we say about [2306.01837](https://arxiv.org/abs/2306.01837).** That paper leaves open how the region is fixed. With V₃, its assumption about a "most entropic" state seems to fail. If V₄ is allowed, it holds, and that state is empty space. So "an assumption of that paper fails" was too strong, and we've dropped it.

### What would kill it

Written on 28 December 2026, before any check of this claim began.

| Test | The claim dies if |
| --- | --- |
| **V1. The sum** | A blind agent, given only the definitions, finds that the area change at fixed V₄ isn't K for some wave |
| **V2. The clash** | The published 4-volume in [1904.01034](https://arxiv.org/abs/1904.01034) is right and ours is wrong. The two disagree, and taken as printed it would sink the rule |
| **V3. The logic** | Q = K at fixed V₄ doesn't make empty space a maximum, or V₄ was picked to fit and has no reason behind it |
| **V4. Already known** | Someone has already held V₄ fixed and got this for gravitons |

### Results so far

| Test | Result |
| --- | --- |
| **V1** | **Passed.** [A blind agent](checks/blind-v4.md) finds that the area change at fixed V₄ is exactly K, for both parities and both kinds of wave. It used exact fractions for l = 2 to 12. The proofs for every l are in [gaps](checks/gaps.md) (unrefereed) and, for odd waves only, [referee-2](checks/referee-2.md). A [second blind test](checks/blind-curved.md) in curved space agrees to about 5 parts in 10¹³ for l = 2 and 3, including anti-de Sitter space |
| **V2** | **Passed, and KNOWN.** Pellegrin found both slips before us, with the same numbers ([Zenodo, 22 August 2026](https://zenodo.org/records/22051160)), and says Wang confirmed them privately. The arXiv version of 1904.01034 has two wrong coefficients in its 4-volume formula. Two exact solutions of Einstein's equations agree with our values, and one of them has only electric curvature, so each part is tested. Its area formula is right. We couldn't open the journal version |
| **V3** | **Passed.** [The referee](checks/referee-3.md) agrees that Q = K makes empty space the maximum at leading order, and found a reason for V₄. [A fresh referee](checks/referee-4.md) rederived that proof, found no wrong equation and closed its gaps. Exact plane waves agree to 2 parts in 10⁹, and an exact wave in de Sitter space to 2 parts in 10⁷ |
| **V4** | **Partly known.** [A full search](PRIOR-WORK-V4.md) found that fixing V₄ is already in print at first order, where it gives Einstein's equations for tiny balls: van den Berg ([Zenodo, 1 December 2026](https://zenodo.org/records/24712926)) and Vi, who has the same area formula ([Zenodo, 12 December 2026](https://zenodo.org/records/25110976)). We found no earlier example of the second-order result, or of gravitons, a maximum or the reason. A [second pass](PRIOR-WORK-V4.md#second-pass-finishing-the-search) covered the last few months and added a third first-order note, Erices ([Zenodo, 24 December 2026](https://zenodo.org/records/25606173)). The main result still wasn't found. [A third search](PRIOR-WORK-MAXIMUM.md) covered the maximum. Its form and most of the tools were already published. The maximum for gravitons in a ball at fixed V₄ wasn't found |

**The reason, in short.** In de Sitter space, which has a cosmological constant, a horizon of radius R obeys this rule already, with no volume term. A flat ball isn't a horizon. But along the light rays leaving its edge, a cosmological constant only ever appears multiplied by the area the rays sweep out, and changing V₄ is also area swept out. So fixing V₄ does the same job as the cosmological constant would. It works in four dimensions because gravitons are conformal there and the edge's total curvature is a fixed number.

**Limits the referee found**

- **It's special to four dimensions.** The rule is FALSE in more than four, shown for one kind of wave.
- **"Only empty space" means only the state inside the ball.** States that match it there and differ outside tie with it.
- **It's a maximum over states, not over shapes.** Wobbling the edge in space at fixed V₄ raises the area.
- **The edge has to follow the wave.** Placing it by averages gives a different answer for electric waves.
- **V₃ is still better for ordinary matter.** For a minimally coupled scalar field, neither works.
- **Say "free photons", not "light".** Interactions give light a trace.
- **2306.01837 leaves room for V₄, but doesn't mention it.** Its text names the volume of space.
- **The strongest objection stands.** [2212.10607](https://arxiv.org/abs/2212.10607) says a limit on size should apply at one time. Nobody has counted states with V₄ held fixed.

Einstein's equation still follows with V₄ fixed, by Jacobson's own standard, with an undetermined cosmological constant. Jacobson's version leaves that constant undetermined too.

**A gap the blind agent found.** With V₄ fixed, moving the edge in time costs nothing at second order. Waves don't push it that way, but matter can, even light. Then no stationary edge exists. So for matter and gravitons *together*, the rule needs one more condition to fix the edge in time. The fourth referee argues that this doesn't spoil the result at leading order: any rule that pins the edge in time closely enough gives the same entropy. They suggest a natural one, in [section 6](checks/referee-4.md).

**Still missing:** a careful definition of the edge as a quantum object. The paper's referee has since redone the parts of the proof that the fourth referee rewrote, and found no error.

## Next

Written on 28 December 2026, before either check began.

1. **A fresh referee for the earlier proofs** (Theorems A to D). Done: they stand after repairs. The result shrinks to the plain mismatch if Theorem B or D fails.
2. **The two gaps.** Done, and the answer is in the section above.
3. **Tests V1 to V4.** Done.

## Outcome

- **The answer:** in four dimensions, at leading order, empty space is the most entangled state of the ball if you fix the volume of its causal diamond, and isn't if you fix the volume of space.
- **Where it's logged:** [Gravity 37](../../papers/gravity/gravity-37/README.md), results R369 to R372, finds N202 and N203, direction D161.
- **What isn't ours:** Iizumi found the core of the mismatch and the graviton formula for a flat ball first.
- **Verdict:** it answers a question that physicists asked in print, and specialists in gravity from entanglement could use it. It hasn't met the project's bar. We know of nothing you could observe, because the effect is far too small.
