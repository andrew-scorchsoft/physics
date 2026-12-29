# Is there one exact reason for the closeness?

28 December 2026. One agent. No referee and no specialist has checked it. Labels: PROVED (a written proof), NUMERICAL, ARGUED (a derivation with gaps), CONJECTURE, FALSE, KNOWN.

## Verdict

**No, not for the particles that were tested.** There's no hidden identity, and the 0.982 to 1.002 is not a formula. The size of the gap depends on the field's shape and on the number of dimensions, so **C1 and C2 both fire**. C3 fires too, for every formula with nothing fitted.

**One thing survives, and it's exact only in a limit.** As the particle gets heavier, the ratio heads for 1 for any edge field that makes a trap (ARGUED):

> q_c/q_W = 1 + c/Δ + ..., with **c = 0.0513** for the 1/r⁸ field in AdS4.

- So being *near* the weak gravity charge has a reason. Being within 2% at Δ = 2 to 7 doesn't: it's the leftover of larger terms that partly cancel.
- D124's first step is done, and **its kill condition is met**. The first shift from unevenness is tiny (−0.0001/Δ). It doesn't put the crossing just above 6. At this order there's no crossing at all.
- One prediction is saved for a different agent to run: **1.0032 ± 0.0003 at Δ = 16** ([PREDICTION.md](PREDICTION.md)). It tests the limit, not a full theory of the gap.

This doesn't meet the project's bar.

## C1: does the gap change freely with the shape? Yes

Numbers already in the repo ([light/REPORT.md](../light/REPORT.md)), at Δ = 2:

| Edge field | Peak ÷ weak gravity charge | Gap |
| --- | --- | --- |
| Best found | 0.9870 | 1.3% |
| 1/r² | 0.9855 | 1.5% |
| 1/r⁸ | 0.9822 | 1.8% |
| 1/r¹·⁵ | 0.9802 | 2.0% |
| Ring | 0.9785 | 2.2% |
| Flat top | 0.9750 | 2.5% |
| Two bumps (still fades faster than 1/r) | 0.9571 | 4.3% |
| 1/r (outside the 2017 claim) | 0.8972 | 10.3% |

- The gap changes by more than three times among fields the 2017 claim covers. At Δ = 6 the shape even changes its sign: 0.99990 for 1/r⁸ and 1.00178 for the best field.
- **What isn't free:** nothing found goes above 0.987 at Δ = 2, and the spread shrinks quickly for heavier particles.

**How fast it shrinks fits the heavy limit.** Take the best field's peak minus the 1/r⁸ peak:

| Δ | 4 | 5 | 6 |
| --- | --- | --- | --- |
| Difference | 0.00424 | 0.00282 | 0.00188 |
| Difference × Δ² | 0.068 | 0.071 | 0.068 |

That is a clean 1/Δ², as the calculation below says (NUMERICAL, noticed afterwards). It's weak evidence: three points, and the best field is a different one each time.

## C2: does it change freely with the number of dimensions? Yes

d is the number of space dimensions, so AdS4 has d = 3.

**The exact pieces do carry over:**
- The trap's curvatures add to d where a tiny extremal lump can rest. PROVED, already in [other-theories](../why-close/other-theories/REPORT.md).
- The weak gravity charge becomes Δ√((d−2)/(d−1)), in units where it's Δ/√2 in AdS4. KNOWN (2402.04552 eq. 14, as cited in the repo; not reopened).
- A single heavy particle then needs q/q_W = 1 + (Σ√h − d)/(2Δ), to first order. Since the h's add to d, Σ√h is at most d, with equality only for an even trap. If no h is negative it's at least √d. So this shift lies between −(d − √d)/2 and 0. PROVED, given that formula (one line, by Cauchy-Schwarz).

**But the star's own shift isn't an identity.** I solved the heavy-star equations (R294) for other dimensions, in an even trap. NUMERICAL, one code, which first gave back the known AdS4 and AdS5 values.

| d | 3 (AdS4) | 3.225 | 3.5 | 4 (AdS5) | 5 | 6 | 8 | 10 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| c | +0.05136 | 0 | −0.0450 | −0.10632 | −0.2020 | −0.2845 | −0.4264 | −0.5400 |

- c passes smoothly through zero at d = 3.2254. Nothing special happens there, and that isn't a whole number.
- **So AdS4 looks good partly by luck.** Its c is small because three happens to be close to 3.23.
- Real particles show it too. At Δ = 8 the even-trap star's ratio is 1.011, 0.991, 0.978, 0.966 and 0.956 for d = 3, 4, 5, 6 and 7. The match gets steadily worse.
- These are stars in empty space. Nobody has run a driven edge outside AdS4.

## The best candidate: a heavy star in an uneven, accelerating trap

**Why the first correction is the same for almost every field (ARGUED).**
1. Near the balance point, use lengths of size 1/√Δ. At leading order the star is extremal charged dust. It has the same energy whatever its density, so only effects of size 1/Δ choose the critical charge.
2. **The trap's unevenness enters at order 1/Δ.** The equations are those of R294, solved without assuming a round star, with the potential far away set to −(h₁x² + h₂y² + h₃z²) in place of −r².
3. **The acceleration doesn't enter at order 1/Δ.** Its first effect has odd symmetry, so it averages to zero over a round star. Its square, and the lopsided part of the trap, come in at 1/Δ².

I expanded in the unevenness around the round critical star. The average is over directions, and h̃ is h minus its mean.

> c = c_round − κ⟨(h̃ n n)²⟩, with ⟨(h̃ n n)²⟩ = 2 tr h̃²/15 in AdS4

| | c for an even trap | κ, critical star | κ, single particle |
| --- | --- | --- | --- |
| AdS4 | +0.051357 | **0.01790** | 0.46875 |
| AdS5 | −0.106323 | 0.60768 | 0.75 |

- NUMERICAL. Two methods (shooting in extended precision, and collocation) agree on κ to about five figures. The single-particle column is the check: with a faint star the code gives back the exact −tr h̃²/8 rule.
- **In AdS4 the critical star hardly feels unevenness,** 26 times less than a single particle does. In AdS5 it does feel it. I have no simple reason for the small AdS4 number, and it may be another accident.
- For the 1/r⁸ field the curvatures at the balance point are 0.82, 1.09 and 1.09. That gives a shift of −0.0001, so c = 0.0513.

**Against the measured peaks, nothing fitted:**

| Δ | 2 | 4 | 5 | 6 | 7 |
| --- | --- | --- | --- | --- | --- |
| Measured | 0.9822 | 0.98566 | 0.99513 | 0.99990 | 1.00218 |
| 1 + 0.0513/Δ | 1.0257 | 1.0128 | 1.0103 | 1.0086 | 1.0073 |
| Miss, in points | 4.3 | 2.7 | 1.5 | 0.9 | 0.5 |

**FALSE as an explanation of these numbers.** It misses by more than plain "no gap" does, and has no crossing. The product rule did better, but it's still a guess. It gives 1.0004 or less at Δ = 8, while the repo's own runs already put that peak between 1.003 and 1.005.

**What sets the gap at Δ = 2 to 7.** The next terms, in 1/Δ², are ten times larger than c and have both signs (ARGUED, rough sizes for the 1/r⁸ field):
- The scalar threshold at the balance point: about −0.7/Δ².
- The star's own next term, in an even trap: +0.2/Δ².
- An effect the product rule leaves out. The real star sits where the potential is above 1, by about 0.6/Δ. Away from 1 the curvatures no longer add to 3: acceleration raises the sum. That gives about +1/Δ².

They nearly cancel, and the crossing just above 6 is where what's left passes zero. A true formula needs all the 1/Δ² terms: a second-order calculation that also uses the third and fourth derivatives of the trap. I didn't do it. Those numbers belong to each field, so it would be a recipe for each field and not one reason.

## What is ruled out

- **FALSE:** an identity that fixes q_c = q_W at finite Δ. It was already excluded in AdS4, and c isn't zero in any whole-number dimension from 3 to 10.
- **FALSE:** unevenness of the trap as the cause of the gap for the 1/r⁸ field. It's too small by a factor of hundreds.
- **FALSE:** a one-term heavy formula for the measured peaks.
- **In doubt:** [the earlier prediction](../why-close/REPORT.md) that a 1/r edge never crosses 1. It rests on the single-particle shift, which the critical star mostly doesn't feel. Its trap has one flat direction, though, so my small-unevenness formula may not reach it.

## What still stands

- The heavy limit, q_c/q_W → 1, with the first correction set by a universal star problem and hardly by the edge field. ARGUED plus NUMERICAL, and not yet seen in the measured peaks, which stop at Δ = 7.
- If it's right, the overshoot can't keep growing. The peak should top out near Δ = 11 at about 1.0039 and then fall. That's the prediction.

## Weak points

- The heavy expansion is formal. The step to an uneven trap, and the claim that acceleration waits until 1/Δ², are arguments with nobody checking them.
- Dimensions beyond AdS5 rest on one code, though it's the referee's from R294.
- The prediction uses the measured peaks at Δ = 4 to 7 for everything past the first term.
- I did no new literature search. The repo's search of 27 December covers the star and the trap sum, not c in other dimensions or κ. So nothing here should be called new.

## What it leaves open

- Does the peak turn round near Δ = 11? This is the only follow-up I'd fund, because it could show that the heavy limit is wrong.
- Why does the AdS4 critical star barely feel an uneven trap? Worth a look only if somebody needs the 1/Δ² terms.

**Advice:** park D124. Whatever the test says, there isn't one exact reason to find at the masses where the match was claimed.

## Files

In [code](code): `uneven.cpp` and `uneven.sh` (shooting; uneven trap to second order), `uneven_check.py` (the same by collocation), `dims.py` and `fin.py` (c against dimension; stars at Δ = 8), `extrapolate.py` (the prediction). The Python files need `heavy.py`, `saddle.py` and `star.py` from [the referee's code](../why-close/star-coincidence/referee/code).
