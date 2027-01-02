# Two dilatons, both with vertex (A.27)

Claude Opus 5.6, 1 January 2027. Script: `check_two_a27.py` (about 30 s). No specialist has checked this. Not blind: see the end.

## Verdict

**c = 0 stands, and so does the constant 8.** NUMERICAL. With both dilatons in (A.27), the disc two-point function is the thesis's (2.38) with its polarisation term removed and nothing left over: the remainder is below 1e-6.

**The −1,149,122 is an integration error, not physics.** With both picture changers on the same side, the integral runs off to infinity where the two closed strings meet. The old code summed it on a fixed grid. Its correlator was right.

The README's "worked out by algebra only" is out of date: `check_blind_theta.py` had already run this pair and got the same answer.

## Written before computing (wording tidied since)

(A.27) contains no l, so the bare correlator can't either. The real question is whether anything is left over. So c is not zero, or can't be used as the page uses it, if:

1. the remainder R = A − 8 − f(p·k) differs from 0 by more than 1e-6 at any kinematic point;
2. swapping one (A.27) for (A.28) changes the amplitude by anything but 2 l_k·p, or two (A.28) don't give (2.38);
3. two changer placements disagree once their walls are in, or the cut matters beyond the printed log;
4. the κ¹ exchange isn't what side independence needs.

Outcome: none happened. Test 2 is written for the δτ pair. The dilaton pair alone, tested here, needs 4 l_k·p.

## Cause of the −1,149,122

Put each changer on a circle round its own closed string. Let u = (1−y)/(1+y), so the closed strings meet at u = 0, and s = p·k. To 1e-8 the integrand is u^s R(u) du with

| changers | R(u) + 8s u/(1−u²) |
|---|---|
| same side | (7/4)(4−s)u⁻⁵ + (7/2)(s−2)u⁻³ − (39/4)s u⁻¹ |
| opposite sides | (7/4)s u⁻¹ − (7/2)(s+2)u + (7/4)(s+4)u³ |

At s = 3 the same-side integrand goes like u⁻², which can't be integrated. Given these forms, the bad term is a pure boundary term (PROVED): (7/4)(4−s)u^(s−5) du = −(7/4) d(u^(s−4)). It leaves no pole at s = 4.

Targeted tests (NUMERICAL):

- **It reproduces the number.** The form above, summed on the old grid, gives −1,149,174.25. The old code gives −1,148,644, −1,149,122, −1,149,174.19 and −1,149,174.62 with 10, 12, 16 and 20 angles.
- **It grows as the grid nears the end.** Twice the nodes give −1.6e7, in the old code and the form alike.
- **It vanishes where the integral converges.** The unchanged code at p·k = 4.5 gives 7e-5 (12 angles) or 9e-7 (16).

| Suspect | Finding |
|---|---|
| Changer collision or spurious pole | FALSE. Circle radii 0.1, 0.2 and 0.3 agree to 2e-12 |
| Correlator or normalisation bug | FALSE. New code sharing nothing with the old gives the same integrand |
| Missing boundary term | TRUE, at the closed-string end. Same-side changers must move to opposite sides first |
| Singular gauge parameter | Not the cause: this happens at ordinary momentum |

Two (A.28) vertices have a milder version, (2−s)u⁻³, which fails for p·k < 2. The old tests used p·k = 3, which hid it. The thesis puts both changers on the holomorphic side (p. 107), so its integral also needs continuation in p·k.

## The independent calculation

New engine: direct Wick contractions. The changers sit at fixed points far from every puncture, from the cut y = λ⁻² to y = 0.45. Walls at both ends move them: to opposite sides at 0.45, and at the cut to the circles the propagator region uses. κ¹ exchange is half the product of two couplings.

| | Result |
|---|---|
| Tested at | p·k = 0.7, 2.2 and 3; two fixed placements; same or opposite sides at the cut |
| Bulk plus walls, against the circle forms | agree to 1e-7, though the bulk alone runs from −626 to 1,131 and is complex |
| Order of the two moves (the corner) | no effect |
| Constant before κ¹, in units where (2.38) has 8 | 16 same side, 0 opposite |
| κ¹ coupling | −√8 or +√8 by side, the same for (A.27) and (A.28) |
| κ¹ exchange | −8 same side, +8 opposite |
| **Total constant** | **8 and 8** |

The half isn't chosen to give 8: side independence allows no other value, and it matches the thesis's 2i and −2 in (2.77) and (2.78).

## Can it fail?

- Flip one ghost sign in (A.27), or set one coefficient to 0.9: the closure test breaks by 3 or 0.04, against 2e-7.
- Leave out κ¹: the same-side answer is out by 8.
- **Known cases.** One (A.27) leaves 4 l_k·p. None leaves 4(l_p·k + l_k·p), which is (2.38). Both hold at three kinematic points.

## What it does not show

- **Strongest objection.** The thesis never says where to move the changers near y = 1. I moved them to opposite sides, where the integral converges. Continuing in p·k gives the same answer, but a different rule there wouldn't be caught.
- The full δτ pair also needs the dilaton-axion and axion-axion parts. I took those from the two earlier scripts.
- The closed forms are fitted to numbers, not derived.
- This settles one entry, not 1/8.

## Read

Thesis pp. 86–89, 106–109, 149–150 and 164–165, with pp. 89 and 164 checked as images. Here: README, BLIND-THETA, WHY-FAIL, PREREG-VERTEX and their scripts, and part of D406's INDEPENDENT-ROUTE.
