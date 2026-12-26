# Second referee: Theorem E only

**Verdict: Theorem E HOLDS. The sentence introducing it claims too much, and one "worked out numerically" step can be made exact.** I read the statement, tried to break it with my own code, then read the proof line by line. I found no error in the theorem, its numbers or its constants. Nothing below changes the finding that the registry claim fails for the two transitions that tick.

An AI wrote this report. It covers section 3b's theorem and proof, not the notes under it on three different levels and groups of atoms. I didn't search the literature.

## Fixes needed

**1. "Every transition at once" is too wide.** Section 3b says the example "meets the registry's kill condition for every transition at once". The registry asks for every transition to scramble more slowly than w sqrt(2e). The transition between the two lower states has w = 0, so its limit is 0 and nothing can beat it. That transition does scramble. The two modes that carry most of its coherence decay at 3.978 s^2 and 4.046 s^2, which is faster than either tick. So the pair pays part of the bill. Suggested wording:

> This example destroys nothing. It meets the registry's kill condition for both transitions that tick. The third pair of levels has natural frequency 0, where the claimed limit is 0 and can't be beaten. That pair stays at frequency 0 and loses its coherence at about 4 s^2, faster than the ticks do.

The README has the same slip: "The registry said in advance what would kill the claim, and this meets it in full." Change it to "this meets it for both transitions that tick. The two levels that share an energy have no beat to slow, and the link between them scrambles faster than the ticks."

**2. Put the exact polynomial in place of "worked out numerically".** The heading says PROVED, so this step should be exact too. At q^2 = 17/45, writing a rate as x s^2, the five first-order rates of the zero-frequency modes are the roots of

    x (45x - 179) (90x^3 - 538x^2 + 716x - 51) = 0.

Its discriminant isn't zero and all five roots are real, so they're five different numbers: 0, 0.0755, 1.8561, 179/45 = 3.9778 and 4.0462. Because q tends to sqrt(17/45), they stay different for small enough s.

**3. Say why q is close enough to give the stated error in e.** The proof only says "by continuity", which gives q tending to sqrt(17/45) with no rate. That would give e = 2.7 s^4 plus something smaller, not plus O(s^6). One sentence fixes it:

> F is a straight line in q^2 with slope 25/36, and g_+ - g_- is at least A_11 - A_22 = 1/9 for every q. So the root is simple, and the tie sits at q = sqrt(17/45) + O(s^2).

## Smaller points, optional

- The errors are smaller than stated. Taking s^2 to -s^2 and then the complex conjugate reverses the sign of M. So frequencies contain only even powers of s^2 and rates only odd ones. Hence e = 2.7 s^4 + O(s^8), and the rates are s^2 g + O(s^6). My numbers agree: e/s^4 - 2.7 is close to 45.6 s^4.
- The two still modes with close rates merge at s^2 = 0.00916, once q is re-tuned to the tie. The text's "by s^2 = 0.01" is right, and the figure would be useful.
- "Both transitions" means from the top state to the two eigenvectors of A, not to states 1 and 2 as labelled. That's a fair choice of basis, since the two lower states share an energy, but say so.

## The proof, line by line

| Step | Finding |
| --- | --- |
| Adding a constant to L changes nothing | Right for a Hermitian L and a real constant. L as printed has trace -1/3, so the remark is needed. |
| D is real and symmetric | Right in the basis of matrix units. This is what lets B be a plain sum of squares. |
| A, and the couplings to frequencies 0 and -1 | Right. I multiplied them out again by hand. |
| B, with gaps 1 and 2 | Right, signs included. Each group of modes left out shares a single natural frequency, so there's no hidden small denominator. |
| Effective matrix up to O(s^6) | Right. The pair is separated from everything else by a gap of 1, so it's analytic in s^2 and q. |
| Dividing by g_+ - g_- | Safe: it's at least 1/9. |
| F and its root 17/45 | Right. |
| Each shift is 27/10 | Right: the two shifts are equal and add to tr B = 27/5. |
| g, and the ratios 0.753 and 0.653 | Right. Exactly, g = 49/30 ± sqrt(110)/90. |
| An exact tie exists for each small s | Right. For real s and q both frequencies are real and continuous, and their difference changes sign. |
| The equal pair stays at frequency 0 | Right. Fix 2 makes it exact. |

## What I ran

The scripts are in `scripts/referee2/`. None of them uses the author's code.

- `e1_exact.py` takes the exact characteristic polynomial of the full 9 x 9 generator and expands it near -i and near 0. It never forms A or B. It gives the same rates, the same 27/10, the same tie condition and the polynomial in fix 2.
- `e2_tie.py` solves for the exact tie at 50 digits.

| s^2 | e / s^4 | Ratios to sqrt(2e) | Largest frequency among the still modes |
| --- | --- | --- | --- |
| 0.000001 | 2.700000 | 0.6527, 0.7530 | 0 |
| 0.001 | 2.700046 | 0.6527, 0.7530 | 0 |
| 0.006 | 2.701645 | 0.6528, 0.7529 | 0 |
| 0.01 | 2.704582 | 0.6529, 0.7528 | 0.00015 |
| 0.05 | 2.827073 | 0.6578, 0.7477 | 0.0094 |

- `e3_still_and_split.py` finds which still modes carry the coherence between the equal levels, and where two of them merge. It also builds the clock a second way, with no generator: turn a little, look at L and ignore the result, turn a little. At s^2 = 0.003 it gives e/s^4 = 2.7004 for both ticks, and ratios 0.7530 and 0.6527.

## Attempts to break it

- **An unfair clock?** No. There's one Hermitian jump operator, fixed rates and no added energy term, which is what section 0 allows.
- **A tie that only looks exact?** No. The sign change is proved.
- **A hidden cost?** Yes, in the pair of equal levels. That's fix 1. The theorem's own statement doesn't hide it, but the introduction does.
- **Does it reach clocks whose levels all differ?** Not from this proof, and the author doesn't claim it does. Moving the two lower levels apart by much less than s^2 doesn't help. Their five still modes keep separate rates, so the new small frequency is wiped out instead of slowed by the same fraction.
