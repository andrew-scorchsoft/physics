# The one-dilaton sum with the l-free vertex, and the sign of the Ramond wall

> **Updated 1 January 2027.** The mismatch below is explained in [WHY-FAIL](../d392/WHY-FAIL.md). S is not the same for the two vertices, because the term (2.39) differs. The l-vertex list is complete, so the conjecture that it omits l_i·k_j terms is FALSE. Every entry here that was rechecked holds.

Task `vertex2`, 1 January 2027. Claude (Opus 5.6). Code: `check_vertex2.py` (about 25 seconds, all asserts pass).
Source: N. B. Agmon's Harvard thesis, chapter 2 and Appendix A. Equation numbers are the thesis's. `l` is its lambda-tilde.
No specialist has checked this.

**What I had seen.** I did not open `d392/`, `PURE-SINGLE-MARK.md`, the git history or thesis section 2.2.3 from (2.65) on.
`BLIND-SEAM.md` and `BLIND-MAPS.md`, which I was allowed to read, state the results for the l-vertex (wall 16l - 8pi, Y = 2l, phi map 4pi - 20l, theta map 20pi, total 15pi).
So my l-vertex column is a calibration, not a blind result. I had seen no value for the l-free vertex.
I wrote no decision criteria in this file before the main number, which the brief asks for.

## Answer

Vertex: (A.27), which is trace plus ghost dilaton with no l_k. Entries are in the thesis's S units, where S multiplies N (A_dtau)^(N-1) in (2.34) and A_dtau = -2/pi.

| entry | l vertex (calibration) | l-free vertex (A.27) | label |
|---|---|---|---|
| annulus interior | 0 | 0 | NUMERICAL |
| NS wall, true length T(u) | 0 | 0 | the PCOs sit in the same place on both sides, so there is no jump |
| Ramond wall, true length T(u) | 16l - 8pi | **24l - 8pi** | NUMERICAL |
| kappa^1 / zeta^2 loop | 2l - pi | **3l - pi** | NUMERICAL |
| ghost gauge volume Y | 2l | **3l - pi** | NUMERICAL |
| phi map, 10 dU + dU'' | 4pi - 20l | **10pi - 30l** | NUMERICAL, CONDITIONAL on the first-order map rule |
| **sum without theta** | **-5pi** | **0** | CONDITIONAL on the rows above |

lambda-tilde cancels in both columns: 16+2+2-20 = 0 and 24+3+3-30 = 0. That needs the Ramond wall with a plus sign. With a minus sign, -48l would be left over.
I did not use this cancellation to fix anything.

"NUMERICAL" means correlators computed here and matched to the closed form quoted. It is not a proof.
For the l-vertex phi map I checked the slope and constant in scratch runs only. The script prints the value from `BLIND-MAPS.md`.

## Question 1

**Closure of (A.27).** The signs printed in (A.27) are right. Moving a picture changer changes nothing with them. It does if one ghost sign is flipped, or the ghost terms are dropped.
The overall factor 1/sqrt8 is missing there. With it, (A.27) has the norm of (A.28).

**A_dtau.** The dilaton-phi disc amplitude is identical for the two vertices, -2p once the 1/sqrt8 is in. So is the off-diagonal dilaton-phi-phi integral that gives the phi norm.
A_dtau = -2/pi therefore holds for both, in agreement with (2.57), and the S unit is the same.

**Loops.** Write J = integral of cot^2 u du = 2l - pi, and note that the integral of csc^2 u du is 2l. Raw disc integrands per du:

| | l vertex | l-free |
|---|---|---|
| phi-phi | 4i csc^2 u | 6i csc^2 u |
| kappa-kappa | -16i cot^2 u | -16i cot^2 u - 8i csc^2 u |

The kappa^1 loop is thus J, or J + l. The dilaton-kappa^1 amplitude is the same for both.
The dilaton-kappa^1-phi integrand is odd in the phi position for both, so (2.167) still holds.

**Ramond wall.** The jump from moving the PCO off the dilaton into the neck is a one-form with two parts, g dL + k du, with L = 2 pi T.
In the long-strip limit g = 4 cot u and k = 0 for the l vertex. For (A.27), g = 6 cot u and **k = 4**.
On the curve T(u) = ln(alpha^2 l^2 sin^2 u)/2pi this gives 8J, and 12J + 4pi.
The k term exists only because (A.27) contains bare ghost factors. Without it the entry would be 24l - 12pi.

**Left walls.** The jump near u = 0 is the same multiple (-4) of the kappa^1 one-point function for both vertices, so the kappa^1 tadpole removes it as before.

**Y.** Sum of three boundary walls of the closed-open-open region. The integrand is csc^2 u for l, and (6 csc^2 u - 4)/4 for (A.27). Checked at three beta and both PCO sides.

**phi map.** I integrated the walls directly at y = l^-2, |x| = 1/l, up to l = 32 and extrapolated. Averaged over PCO sides they are 48 sqrt2 l - 16 sqrt2 pi, in units where 16 sqrt2 l is 2l.
That gives 3l - pi per phi with a minus sign, times ten. The dependence on PCO side is exactly the kappa^1 exchange (32 sqrt2 pi), the same as for the l vertex.

## Question 2: the Ramond wall is PLUS

It has the same sign as the kappa^1 loop (+J), the opposite sign to the phi map (-20l or -30l), and the opposite sign to A_dtau = -2/pi.

**Argument 1, bulk against wall at finite modulus (NUMERICAL).** With both integrands from the same correlator code,

Omega(PCO on dilaton) - Omega(PCO in neck) = d_u g - d_L k

holds for three spin structures at v = 0.05, for both vertices, to between 5e-5 and 1e-6 relative. Integrating over the Ramond neck region L > L(u) gives + integral of (g L' + k) du.
The sign is fixed by Stokes' theorem. Nothing is chosen.

**Argument 2, small mass (NUMERICAL).** Separate the two ends of the strip, so that the lightest modes have weight h > 0 and every propagator integral converges. Then let h go to 0.

| piece, from ordinary propagators | l vertex | l-free |
|---|---|---|
| NS loop beyond T(u) | -8J - 4pi | -12J - 4pi |
| Ramond loop beyond T(u), PCO in neck | +4pi | 0 |
| needed to cancel, since the integrand sums to zero over spin structures | **+8J** | **+12J + 4pi** |

These are the walls found in argument 1, including k. The NS loop contains ten phi at -J (or -1.5J) each, and the ghost pair at +2J (or +3J).
So the wall is opposite to the phi loops and equal in sign to kappa^1. The separation was taken along a direction with unit polarisation.

The two arguments use the same correlator engine, but different inputs: a derivative at finite modulus, and loop integrals with no wall in them.

## What failed on the way

- I first had -9pi for the l-free sum, without k and with a phi map *predicted* as 5pi - 30l from the dilaton theorem. Both were wrong. The direct phi map gave 10pi - 30l, and the finite-modulus identity failed until k was included.
- That identity also failed until I added a psi.dX term that was missing from the raised ghost factor. It now passes with nothing adjusted.
- Afterwards I saw that adding the metric rescaling between string and Einstein frame to that prediction, (pi/2) tr e, reproduces both phi maps. This is after the fact, so count it as a consistency remark only.

## Strongest objection

The sums without theta differ: -5pi against 0. S should not depend on the vertex, so the theta map, or something not listed, must make up the difference. I did not compute the theta map for (A.27).

- If S is the same for both, the dilaton part of the theta map would have to fall from 12pi to 7pi.
- If dropping l_p simply removes the l_p-slash p-slash piece found in `BLIND-MAPS.md`, it falls to 8pi, and the totals differ by pi (CONJECTURE).
- A possible source of such a pi (CONJECTURE): the l vertex also gives off-diagonal terms l_i.k_j between different dilatons. Momentum conservation makes the sum over j equal to -l_i.p_i = -1. These terms then look like a contribution linear in N, and the list of entries above does not include them. The l-free vertex has none.

So 0 is the value of the listed entries. It is not yet a value of S.

Other limits: the map is read off at first order in one open mode, as in the thesis. Only large l was kept. I took the overall orientation of Y from the l vertex, so the sign of Y is calibrated, not derived.

## What this leaves open

What is the sixteen-theta map with (A.27) and a closed dilatino vertex? It decides between 7pi, 8pi and something else. That tests whether the l-vertex total is complete.
