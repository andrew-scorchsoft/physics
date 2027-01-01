# The axion row of the D(-1) one-point sum

> **Settled, 1 January 2027.** [REVIEW-MAP-RULE](REVIEW-MAP-RULE.md), section 4, found an arrangement of the potential-form axion whose theta entry is 20π, not 8π. [AXION-TWO-WAYS](AXION-TWO-WAYS.md) finds that the Ramond wall then changes by −12π, as predicted in advance, so the axion's row is 8π both ways. "8π for every changer placement" below is false for the theta entry alone and holds for the row.
>
> **The one-sided failure is explained, 1 January 2027.** [ONE-SIDED](ONE-SIDED.md) finds that the test used a displacement the vertex doesn't allow. Its two open legs must be treated alike, which needs f(π−u)=−f(u). With that, the sum vanishes on one side alone, at finite displacement too. So "a missing wall is possible" below no longer applies to this test.

Task `axion8`, 1 January 2027. Claude (Opus 5.6). Check: `check_axion_row.py` (about 45 s). No specialist has checked this.
Equation numbers are from Agmon's thesis. s = p·k. S is as in (2.66), for the axion half of dtau.

## Verdict: 8 pi survives, and so do the zeros

| axion entry | value | label |
|---|---|---|
| theta map | 8 pi | NUMERICAL |
| phi map, kappa^1, Y, annulus, NS and Ramond walls, all spin structures | 0 | PROVED for the field-strength form (section 2) |
| whole row, from the charge Ward | 8 pi | CONDITIONAL on the soft theorem (section 4) |

**One test failed as first written.** With a potential-form axion and the changer moved on one side only, the sum does not stay fixed (section 3). It does when the two sides are averaged.

## How blind

Not blind. The brief gives 8 pi and I had read the earlier reports. The engine is new, but the wall layout and sewing maps are copied from d391/d392.

## Criteria (fixed before my own numbers)

1. Theta row. SURVIVES if 8 pi within 0.1 pi for every consistent choice of axion form, changer placement and closed dilatino. BROKEN if any moves it by 0.3 pi or more.
2. Zeros. Each below 0.01 pi, or exactly zero by argument.
3. Representatives with a gauge vector: entries may move, but their sum must not, at each u, within 1% of the largest change.
4. Charge Ward, with no use of a_1, S = 15 pi or 16 pi. BROKEN if not 8 pi in size and sign.
5. A dilatino that is not BRST closed does not count. Closure residual below 1e-10.

Outcome: 1, 2, 4 and 5 met. **3 is met only for the side average.** That qualification was added after seeing the numbers.

## 0. Dilatino used

(A.34), bare gamma_mu lambda, is **not closed**. I ran both closed forms, and the bare one afterwards for comparison.

| dilatino | closure residual | c (section 1) |
|---|---|---|
| ghost-completed, no l_k | 2e-15 | 1/2, for any changer placement |
| transverse, gamma_mu lambda - k_mu l_k-slash lambda | 4e-13 | 1/2, plus an l_k term, (1/4) p-slash l_k-slash |
| bare (A.34) | 1.5 to 1.9 | 1/2 with the changer on the dilatino, -5.4 or -5.9 with it at 0.7+1.3i |

With the usual placement the bare vertex happens to give the right three-point constant. Its one-point overlap is 10/8 too large, so the normalisation is wrong. An axion 8 pi found that way is not a confirmation. My answer uses the l_k-free form, so it does not depend on where the l_k contact is assigned.

## 1. Theta row

The theta integral is done by residues; only y is integrated numerically. The result is the two-point function minus a constant c, in units where the two-point constant is 2. So 2 becomes 2 - c, and 8 pi needs c = 1/2.

| axion form | raising changer | c at L = 200 |
|---|---|---|
| (-1/2,-1/2) field strength | on the dilatino (either side), on the axion (either side), or fixed | 0.49988 |
| (-3/2,-1/2) potential, C = (1/2) l-slash p-slash | fixed, walls included | 0.49991 |
| (-1/2,-3/2) potential | the same | 0.49987 |

- The error falls as 1/L². These are finer scratch runs. The script uses smaller L and coarser grids: 0.4988 for the first row, 0.498 and 0.494 for the potentials.
- Field-strength form: both dilatino halves agree, and the placements agree to rounding. No wall exists, by ghost count.
- Potential forms: one dilatino half only, ghost-completed dilatino only. Tight and far placements, and two choices of l, agree.
- The same code gives the one-point size sqrt2/pi, which is (1.46), and the axion-dtau two-point constant 4.
- **Row: 16 x (c/2) x 4/(A sqrt2) = 8 pi.** The script gives 7.98 pi at L = 40.

The constant comes from the closed-channel pole at y = 1. The thesis's own integrand (2.176) has residue 3/2 there, against 2 for the two-point function. That ratio, 3/4, is the charge of the dilatino over that of dtau.

## 2. The zeros

**Charge count.** Take light-like p. In the field-strength form every term has charge at least +1 under the rotation that scales p up. A changer can only add more. The open strings are neutral, or summed over neutral pairs. So each annulus-type entry vanishes at each u, for any changer placement, including a circle in D, strip-flat or displaced. It holds in each spin structure separately.
The script confirms the lowest charge, and that no term survives in the kappa^1 loop. The potential form, as a control, leaves 8 terms.

**Phi map.** With one changer on phi the bulk is exactly (p+k) A_2 at each y, so the map is pure wall. The axion's part, along the other momentum, is zero. The same walls give the known dilaton map 1 - 3L/pi.

## 3. A test the zeros could fail

For the potential form l·p = 1, so the count no longer protects the zeros. I moved the raising changer by an arbitrary f(u) in the closed-open-open region and redid every entry.

| change per f(u), sides averaged | |
|---|---|
| Ramond wall, spin structures 2 and 1 | 8cot³ + 4cot |
| kappa^1 | cot³ - 3cot |
| Y | cot³ + cot |
| ten phi | -10cot³ - 10cot |
| sixteen theta | 8cot |
| **sum** | **0** |

Checked at u = 0.7 and 1.9: the real part is below 0.002 and the imaginary part below 0.007, against a largest change of 29. NUMERICAL.

- **One side alone fails.** An imaginary remainder is left, from theta and Y: about 19i at u = 0.7 and 2.5i at u = 1.9. It flips sign with the side. The dilaton has a similar piece in theta. I have not explained it. A missing wall is possible.
- **Calibration.** Each of the five entries has one constant, fixed on known dilaton changes from the earlier d392 work. Nothing was then adjusted for the axion, apart from the next point.
- **Odd spin structure.** It is needed: without it the sum misses by 0.32 and 1.34. I first chose its relative sign because it closed the sum. Afterwards I found the same sign independently, from the cancellation 3 - 4 - 2 - 1 = 0 over spin structures at finite t.
- This tests changes, not the constant 8 pi.

## 4. The charge Ward, with no diagram

A constant shift of tau_1 is an exact phase. A canonical axion with p not 0 also rotates each external leg by its U(1) charge. That is the finite s/s at the closed pole, and it survives p to 0.

- The classical U(1) connection has only a d(tau_1) part, so D_w = iy d/dtau + w/2 = (1/2)[(iy d/dtau_1 + w) + y d/dy].
- One axion gives sqrt2 kappa 2 pi i y [1 - w/(2 pi y)]. Powers of y in the measure do not enter.
- dtau has charge +1. Eight thetas turn it into dtau-bar, with -1, so each theta carries -1/4.
- N legs and sixteen thetas give w = N - 4. The row is the -4: a relative correction +4/(2 pi y).
- With kappa = 2 pi g_c, C = 4 pi³ y (1.48) and (1.46), **S_axion = 8 pi**, size and sign.

The leg term gives -1/(2 pi y), and the two-point 8 in (2.38) gives the same. This uses classical IIB supergravity. It does not use a_1 or the totals.

**Is the split "w/2 each" in PURE-SINGLE-MARK right?** Yes. The axion's w/2 is the connection and the dilaton's is the power y^w. I derived only the axion half in string diagrams. The dilaton entries belong to another agent.

## 5. Size and sign against the dilaton

- (A.28) and (A.29) give the same one-point size, 2p each.
- The relative phase i is the one for which the dtau, dtau-bar constant, (4 - 4)/2, vanishes, as the Ward demands.
- As I read it, (1.47) should be 2i/pi x g_c C, not the printed 2 sqrt2 i/pi, given the 1/sqrt2 in its definition.

## Strongest objection

I knew the target. The one-sided failure in section 3 may mean a wall is missing. The Ward assumes the soft theorem for the whole amplitude. This report checks one row: it does not establish the global BV measure, the corners or the full sum.

## What failed on the way

- A wrong sign on the theta-sector walls made c run from 0.6 to 31 as the changer moved. A pointwise bulk-against-wall test fixed it.
- My Ramond trace first kept terms with net charge, giving a false side-odd part. Removing them left the average unchanged.

## Leaves open

Which entry cancels the one-sided imaginary remainder? Does the sum in section 3 vanish for all placements at once?
