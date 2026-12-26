# Referee report: T05-101

Refereed 2026-12-26 by an AI agent that did not do the work. The author's files were not edited. No human specialist has checked this report.

## Verdict

**Holds, with fixes. T05-101 is false as written, and it fails more completely than the author says.** Theorems A, B, C and D all survived a line-by-line reading and my own code. One row of the README's results table is wrong by many powers of ten, one row uses a process that breaks the author's own definition of "looking alone", and a few statements need tidying.

| Part | Right? | New? |
| --- | --- | --- |
| Registry claim is false for three or more levels | Yes | Mechanism KNOWN (Zeno subspaces). Use on clocks not found elsewhere |
| Theorem A, two-level limit | Yes | The slowing itself is KNOWN. This exact limit not found |
| Theorem B, budget over all modes | Yes, both constants | Not found |
| Theorem C, one sacrificed level | Yes | Same mechanism plus an old matrix fact. Not found for clocks |
| Theorem D, hidden switch | Yes for the equal switch | KNOWN effect (motional averaging) |
| Timed looks cost "about ew" at least | **No** | See fix 1 |

"Not found" only means that my searches missed it.

## My own attack, before reading PROOF.md

Write w for the natural frequency, W for the slowed one and G for the scrambling rate. The limit says G is at least sqrt(w^2 - W^2), which is about w sqrt(2e). A "ratio" below is G divided by that limit, so anything under 1 breaks the claim.

**1. Two levels** (`r1_attack.py`). 40,000 random processes of each kind. The smallest ratio was 1.0000 for Hermitian jumps and 1.003 for general traceless ones. Two conditions really matter:

- If a jump operator keeps its trace, energy can hide there and the ratio drops to 0.008. The traceless convention is needed.
- If the process is positive but not completely positive, the ratio drops to 0.011. So the limit is a consequence of complete positivity.

**2. Three levels but only one frequency** (`r1_attack.py`). Levels 0, 0, 1. Watch one state that is mostly the spare ground state. With e = 0.087 the surviving tick scrambles at 0.000016, where the claim demands 0.41. I found this before opening the proof, and it's the author's Theorem C mechanism. PROOF.md assumes all levels are different, so it doesn't cover this simpler case.

**3. A pair of atoms watched together** (`r8_collective_many.py`). Watch the total spin of N two-level atoms along x. The tick at N times the single-atom frequency has ratio 1/sqrt(2N-1) for weak watching: 0.577 for a pair, 0.447 for three. This needs no finely chosen state at all.

*Why (PROVED at leading order).* With jump sqrt(k) J_x and energy wJ_z, the operators that turn like spin N at top component have rate kN/4. They couple only to the component two steps down, by k sqrt(4N(2N-1))/8. Second-order perturbation gives e = k^2 (2N-1)/(32 w^2), and dividing gives the ratio.

**4. The harder question: can nothing be sacrificed?** The registry's kill condition says *every* transition must slow by the same fraction. In Theorem C the transitions to the watched state do slow by that fraction, but they are destroyed. A defender could object. So I searched for a clock where every tick stays alive and every tick beats the limit.

| Clock | Slowdown | Worst ratio over all ticks | Status |
| --- | --- | --- | --- |
| Levels 0, 0, 1, explicit | 0.0000915 on both ticks | 0.72 | NUMERICAL, 40 digits |
| Levels 0, 0, 1, best found | 0.01 | 0.69 | NUMERICAL |
| Levels 0, 0, 1, best found | 0.35 | 0.61 | NUMERICAL |
| Three different levels, one jump | 0.35 | 0.85 | NUMERICAL |
| Three different levels, one jump | 0.01 | 1.03 (no violation found) | NUMERICAL |
| Three even levels, one jump | 0.35 | 0.83 | NUMERICAL |
| Three even levels, one jump | 0.01 | 1.08 (no violation found) | NUMERICAL |
| Three different levels, *different* fractions allowed | small | 0.81 | NUMERICAL |

The explicit one: energies 0, 0, 1 and one Hermitian jump sqrt(0.007) times

    0.8     0.25                  1
    0.25   -1.256290668679861     0
    1       0                     0

Both ticks slow by 9.15148314e-5. They scramble at 0.00894 and 0.00976, and the limit is 0.01353. The two slowdowns swap order between rational values of the middle entry, so an exact tie lies between them. I checked this at 40 digits (`r6_nothing_sacrificed.py`) and again through the author's own generator (`r7_cross.py`).

**So the registry's kill condition is met in full, with no transition destroyed.** This also partly fills the gap that the README lists as "we don't know". The gain here is only a constant factor, so scrambling still grows like sqrt(e). Theorem C is what removes the limit altogether.

These searches start from random points. "No violation found" is not a proof that none exists. For the last row the winning process is saved nowhere; rerun `r2_every_tick.py` to get it.

**5. Many levels** (`r8_collective_many.py`). I built the sacrificed state my own way for 3, 8 and 14 random levels. All 78 surviving transitions of the 14-level clock slowed by the same fraction, with frequency errors near 4e-11.

**6. Jumps that aren't Hermitian** (`r5_details.py`). A traceless diagonal jump with entries 1, z, z^2, where z is a cube root of 1, slows two of three transitions at a cost proportional to e, not sqrt(e). The third speeds up. This fits result E2, and it's worth a line in PROOF.md, because it breaks the claim for single ticks without Zeno watching.

## Reading the proof

- **Theorem A.** Each step checked. It covers every orientation, not only the registry's special case.
- **Theorem B.** The trace formula and the vanishing cross term agree with my code to 1e-15. I re-derived the Hermitian constant, including the case analysis for the largest sum of fourth powers. The 99.94% figure is right (I get 0.99944), but `verify.py` doesn't check it.
- **Theorem C.** The choice of level m puts exactly one new level in each gap, as claimed. The strong-watching step is sound, because the leading part is a normal matrix.
- **Theorem D, E2, E3, E5 and section 6.** All correct. Section 6 matches equation 6 of 1611.09919.
- **verify.py** passed every check in 7 seconds.

## What needs fixing

**1. The "timed looks" row is wrong.** README.md says the least scrambling for looks timed to the clock's beat is "about ew", PROVED. PROOF.md result E4 only shows that this is the cost at the weakest look that locks the clock. Stronger looks cost far less. For full-strength looks at sigma_x every (pi + u)/w, the step has eigenvalues -cos u and 0. The rate is then -ln(cos u) per look, about **(pi/2) e^2 w**. If the axis being looked at also turns steadily, the rate is about e^2 w^2/k for look strength k, which goes to zero.

| Slowdown | README: timed looks scramble within | Full-strength timed looks |
| --- | ---: | ---: |
| 1 mm of height | about an hour | 2e22 seconds |
| Skytree | 7.5 milliseconds | about 3,000 years |
| Earth's surface | 0.5 microseconds | about 8 minutes |

So the clock numbers do **not** rule out the timed escape. Correct the table row, that column, the second bullet of DEAD-ENDS.md and the wording of E4. Theorem A isn't affected, because it assumes steady watching.

**2. A brief "stop" isn't looking alone.** The README defines looking alone as Hermitian jumps. A clock with one "go" setting and one "stop" setting, stopped for a small fraction p of the time, needs unequal switching rates, and those jumps aren't Hermitian. A repair exists: N go settings, one stop setting and equal Hermitian hopping between all of them. I checked that it gives a slowdown of 1/(N+1) with the predicted scrambling. But p = 7e-10 would then need over a billion settings. Theorem D as stated, with an equal switch between full speed and slightly slow, is fine.

**3. "Wrong by a factor of about 100 billion" mixes two clocks.** It uses the Skytree slowdown with the 118 second coherence of a different clock elsewhere. Matched comparisons are:

- Skytree's own 20 ms fringes against 1.2 nanoseconds: about 2e7.
- The 118 second clock against Earth's full slowdown: about 1e13.

The conclusion stands either way.

**4. Smaller points.**

- E1 says each |i><j| is a mode. That fails for degenerate levels when the jumps don't commute with each other. The conclusion survives, because D commutes with the energy part and has real eigenvalues.
- "Averaged over every transition" in the README isn't quite right. The average in Theorem B's corollary also includes the d-1 population modes.
- Say in the README that the kill condition can be met with nothing destroyed.

## Earlier work

**Add these.** I opened each one and read the relevant passage.

- Goan and Milburn, [cond-mat/0103005](https://arxiv.org/abs/cond-mat/0103005) (2001): "the period of coherent oscillations between the two qubit states increases with increasing" measurement strength. So a watched two-level system running slow is KNOWN.
- Walls and others, [2209.10626](https://arxiv.org/abs/2209.10626): "the mean frequency of Rabi oscillations, decreases with increasing measurement coupling constant". They also treat spin 1 and spin 3/2. They give no limit that ties slowing to scrambling.
- Wolf and Perez-Garcia, [1005.4545](https://arxiv.org/abs/1005.4545), Theorem 1: every possible spectrum of a two-level channel. The inequality at the end of Theorem A is a relative of it. It says nothing about the natural frequency, so it doesn't contain Theorem A.
- Layden and others, [1410.3826](https://arxiv.org/abs/1410.3826) (abstract only): "perfect freezing" with imperfect measurements at a finite rate. This is relevant to fix 1.

I also searched for bounds linking Lindblad frequencies to rates, sum rules for the squared generator, Zeno subspaces with interlacing, measurement-slowed Rabi oscillations, stroboscopic locking, and gravity's time dilation from Zeno watching. I found neither Theorem A nor Theorem B stated. Theorem A takes a few lines once the known rate rule is in hand, so treat it as probably known to specialists. I didn't search NMR textbooks, where damped Bloch equations are standard. That's the likeliest place for Theorem A.

**The author's quotations.** I checked the quoted words from 1611.09919, quant-ph/0201115, 1509.08705 and 1811.11562, and what the README says about 2011.10346, 2108.08316, 1404.4673 and 1109.0954. All are fair. The equation numbers for 1109.0954 are right.

**Clock numbers.** 429.228 THz, 21.18 Hz, about 450 m, 20 ms, 118(9) s and 1.09e-19 per mm all match the papers. The arithmetic in the two-level column is right.

## In fairness

The author killed their own claim, found the right mechanism, gave the averaged law that survives, and said plainly that nothing here explains gravity. Checks with planted violations were included. The definition of "nothing fed back" is explicit, and that's what makes the question decidable.

## What would change my mind

- A definition of "clock" that demands every pair of levels stays coherent, at small e, with all levels different. My searches found no violation there with one jump on three levels, so a version of the claim might survive. The author's second proposal in proposals.jsonl asks this for evenly spaced levels.
- An error in the shared formula for the generator. My code and the author's were written separately and agree.

## Scores

I support the author's challenge. The claim is settled as false, so the "already settled" gate applies. I have no new proposal to add.

## Scripts

All are in `scripts/referee/` and need numpy and scipy (`r6` needs mpmath). `r2` and `r4` take a folder for temporary files as their argument, and `r3` needs the folder that `r2` used. `r2`, `r3` and `r4` take between 2 and 10 minutes each. The rest take seconds, `r1` about 20.
