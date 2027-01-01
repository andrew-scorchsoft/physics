# Referee report on MAP-RULE

> **Prediction, written 1 January 2027 before anyone calculated it.** If section 4 reads things correctly, moving the potential-form axion from the D+ to the D− arrangement must change its annulus rows (Ramond wall, κ¹, Y and ten φ) by **−12π** in total. Any other total means a missing wall, an arrangement that isn't legal, or a wrong ledger.
>
> **Outcome, same day: −12π.** [AXION-TWO-WAYS](AXION-TWO-WAYS.md) finds −6π from each of two Ramond spin structures and nothing from the other rows. Its agent was not shown this prediction, but had read that one arrangement gives 20π.

Claude (Opus 5.6), 1 January 2027, task `refmap`. Script: `review_check_map_rule.py` (about 65 s, all asserts pass). Thesis = Agmon. No specialist has checked this.
Not blind: I had read MAP-RULE, so I knew -4 and both treatments of the segment. I did not write it.

## Verdict

**I could not break the main claim.** The scalar is -4, and the same r acts on both thetas. The argument made after seeing 1.62 is right, and the number no longer needs it.

| item | verdict | reason |
|---|---|---|
| Two-theta scalar -4, rule (2.26) | **SOUND** (numerical) | sections 1 to 3 |
| Dropping 16/(pi c)^2 | **SOUND** | forced by the changer count; a path with no cut gives the same total |
| (L+,L+) split of +-16 | **SOUND, and now computed** | kappa^1 exchange is +16.000 and -16.000 |
| "Plain principal value gives 13.47, wrong sign" | **BROKEN**, harmless | I get 16.000 with the right sign, and there is no neck problem |
| a_1 needs only discs with 0 and 1 theta | **SOUND GIVEN** (list in section 5) | algebra checked |
| (2.31) has the wrong sign, cancelled in (2.63) | **SOUND** | read in the PDF |
| "-8 + 2n" as an invariant statement | **SOUND GIVEN** one changer arrangement | section 4: another arrangement changes r, though not the map rule |
| phi rule (2.15), one common chain | not tested, as it says | |

## 1. What the rules demand in the corner

I worked this out from the count, not from which choice gives -4.

- Moosavian, Sen and Verma (1907.10632) eq. (2.4), for a disc, gives -2 + 2(NSNS) + (RR) + (open NS) + (open R)/2 changers.
- Corner X | theta theta | G: the X disc needs 1, the middle disc (two open NS, two thetas) needs 1, the G disc needs 1. Total 3, as for the whole disc.
- Both thetas with G: 1 and 2. One each: 1, 1, and one on the Ramond propagator.
- So where both necks are long there must be one changer on the disc with the thetas. The straight path L- -> D- leaves 2, 0, 1. That is not a product of string vertices.
- Same paper, p. 15: vertical segments are needed so that the section "factorizes correctly" near each boundary. Sen and Yoshinobu (1508.02481), section 8.1, p. 65: near a degeneration a changer must stay close to the group of punctures that needs it.
- Sen and Witten (1504.00609) **do not** settle this. Their p. 2 says the behaviour near degenerations "will not be considered here". MAP-RULE cites no source for "which SFT requires"; it should cite the two above. 2012.11624 is bosonic and says nothing on changers.

With picture number 0 or -2 in the neck, the projection no longer removes a weight -1 state such as c. That explains the dependence on the cut c.

**Comparison:** MAP-RULE's "comoving" path is the one the count requires.

## 2. One smooth path over the whole wall

MAP-RULE cuts the wall into pieces. I used one changer position with no cuts:
-i q/(1+q), q = sqrt(h(x1) h(x2)), h(x)^2 = (x^2 + y0^2)/(1 + x^2).
It sits with G when both thetas do, at the geometric mean in the neck, and at finite distance on the X side. It differs from MAP-RULE's path everywhere except by obeying the same count.

This path also moves the changer on the G disc, so the kappa^1 exchange is no longer zero. I computed that exchange separately.

| X, polarisation | changer kept on X | quoted bulk | wall | kappa^1 | total | predicted |
|---|---|---|---|---|---|---|
| l, 1 | D+ | -3.48 | +14.288 | -14.291 | -3.483 | -3.48 |
| l, 1 | D- | -3.48 | -14.290 | +14.291 | -3.479 | -3.48 |
| l, 3 | D- | -5.48 | -14.290 | +14.291 | -5.479 | -5.48 |
| (A.27), 1 | D+ | -4.00 | +14.287 | -14.291 | -4.004 | -4 |

Two separately computed numbers near 14.29 cancel to 0.003, for D+ and D- each on its own.
The straight path adds +1.616 for both D+ and D-. The kappa^1 exchange is odd under D+ <-> D-, so it cannot remove that. Its value also depends on c, and it vanishes as c grows.

This still uses the counting rule. Section 3 does not.

## 3. A test that does not use the argument

Axion in **potential form**, (-3/2, -1/2) picture with C = l-slash p-slash. It is BRST closed (2e-16) and needs three changers, like the dilaton. I took the one-theta number first and predicted two thetas from it. No vertical segment or kappa^1 exchange enters the two-theta totals.

| changer on X | one theta (half a dilatino) | polarisation | map rule predicts | two thetas |
|---|---|---|---|---|
| D+ | -3 | 1 | -4 | -4.0002 |
| D- | -3 + (3/2) l-slash p-slash | 1 | 2 | 2.0000 |
| D- | same | 2 | 8 | 7.9999 |
| D- | same | 3 | -4 | -4.0001 |

- The D- rows have a different r, so this is a new test of the rule, not a repeat. "Once per state" and "dilatino only" both fail.
- The segments here (one theta each side, and both outside) were checked in scratch for D-. They fall as sqrt(y0): 1.56 to 0.16 and -1.56 to -0.12 from y0 = 1e-4 to 1e-6.
- The straight path also vanishes here (-0.30 to -0.03, scratch), so this test cannot choose between the two treatments. What it shows is that the rule holds where that choice does not matter.

MAP-RULE's own axion row, which has no segment at all, already gave -4.

## 4. What section 3 turned up: r is not invariant

D+ and D- are both allowed by the count, yet the one-theta remainder moves by (3/2) l-slash p-slash, which has a trace. The axion's theta entry would go from 8 pi to 20 pi.
I found no wall that removes it: the Ramond-neck segment vanishes as sqrt(y0).

My reading, **not shown**: the change of vertex redefines theta, and the Ramond wall of the annulus compensates. AXION-ROW section 3 finds changes of that kind cancelling in the sum.
AXION-ROW's "8 pi for every changer placement" does not cover this averaged D- choice, or includes a wall I have not identified.
This doesn't touch the map rule. It does mean a theta entry of 12 pi or 8 pi has meaning only beside the other rows, computed with the same changers.

## 5. The (L+, L+) split and section 4

**kappa^1.** MAP-RULE inferred +-16 from symmetry. Computed: +16.000 (D+) and -16.000 (D-) for (L+,L+), and 0 for (L+,L-). So -19.48 + 16 = 12.52 - 16 = -3.48, each side alone.
Sending the second changer to the theta pair when both are close to kappa^1 adds -0.49 and -0.05 inside radius 0.1 and 0.01, so it goes to zero. The "same neck problem" guess is wrong. I could not reproduce 13.47.

**Printed in the PDF** (pages 82 to 84, 89, and 97 to 101):

- (2.23) delta theta = h delta theta-hat. (2.24) uses det(h)^-1. (2.27) h_1 dW0 = d(W-hat1) - dW1. (2.29) the right side is +N A Delta V lambda. (2.30) h_1 = +Delta V.
- So det(h)^-1 = 1 - 16 Delta V. (2.31) prints **1 + 16 g_s Delta V**. Wrong sign, confirmed.
- (2.62) prefactor -i pi and (2.64) N A = -i give 1/A = +pi. (2.39) with (2.67) gives A = -2/pi, and (2.55) with (2.57) independently gives 1/A = -pi/2. So (2.63) carries the opposite sign of A, and the two signs cancel. Confirmed.
- Small point: (2.26) prints W, not W-hat, in its second term. (2.27) has the hat.

**The a_1 algebra.** sum_j over sixteen dilatini gives (16 A_2 + tr r)/A. Right. Each dilatino needs its own theta, so (tau', lambda) discs take exactly one and (tau', tau') none. Pairs of dilatini do not depend on N. The 16(N-1) remark is also right: sum over pairs of (n_i + n_j) gives the same.
It is sound GIVEN:
1. the one-theta disc, in the same changer arrangement as the other rows (section 4);
2. the sixteen-dilatino amplitude standing in for the one with G legs, by supersymmetry;
3. the dropped l_k term being a shift of x, as BLIND-THETA argues.

"PROVED" is fair for the determinant step only.

## 6. Shared errors, circular steps, wording

- **Engine.** I reuse MAP-RULE's correlator code. I tested its spin-field rule against a separate Ramond-sector calculation with gamma matrices: 3, 5 and 7 fermions agree to 1e-15 with one common constant. Changer signs are then fixed by closure, and by the cancellations above. The bosonic momentum factors and the y fit are not independently tested.
- **Circularity.** The prediction -8 + 2n comes from the one-theta number, not from supersymmetry totals. I see no circular step. The (4 - N)/32 remark is rightly labelled as not evidence.
- **Overclaim.** "The same r acts on both thetas" holds for one fixed arrangement. Say so.
- **Underclaim.** "Strongest objection" can now be dropped as a live doubt.
- The script runs the segments for D+ only, though the text says "every dilaton case". I ran D-: the same sizes, to zero.

**Strongest objection to this report.** Sections 2 and 5 share MAP-RULE's engine, and section 2 quotes its bulk values. Section 4 leaves an unexplained dependence on the changer choice.

**Best next calculation.** The potential-form axion's annulus rows with the averaged D- choice. They must change by -12 pi if section 4's reading is right. The disc with two phis, for (2.15), is still needed too.
