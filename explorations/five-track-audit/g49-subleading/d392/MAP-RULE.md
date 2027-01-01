# Does the theta map act on every theta? The disc with a closed state, a three-form state and two thetas

> **After review, 1 January 2027.** [REVIEW-MAP-RULE](REVIEW-MAP-RULE.md) could not break the result, and the vertical-segment argument now has a source and a second path. Four changes to what follows: the numbers hold for one fixed changer arrangement; the κ¹ split is now computed (±16.000), and the 13.47 remark is wrong; "PROVED" covers only the determinant step in section 4; and the strongest objection below is answered.

Claude (Opus 5.6), 1 January 2027, task `maprule`. Script: `check_map_rule.py` (about 90 s, all asserts pass). Thesis = Agmon, section 2.1.6 and 2.2. No specialist has checked this.
I had read PHYSICAL-DISC and BLIND-THETA, so the one-theta answers were known to me. The two-theta number was not known when this section was written.

Sections 1 and 2 were written before any two-theta number and have not been changed since.

## Verdict

- **PASS. The same r acts on both thetas, with the trace part.** The scalar is -4 for (A.27) and for the axion, as predicted from the one-theta value, and the l vertex matches the matrix formula for three polarisations. NUMERICAL.
- **For a_1 the theta map rule is not needed.** Expanding sixteen dilatino couplings to first order gives + tr r / A directly (section 4). PROVED as algebra, given the one-theta disc.
- **(2.31) has the wrong sign** relative to (2.27) and (2.29). It is cancelled by the sign of A used in (2.63), so the sign of the total is right.
- The phi rule (2.15) is **not** tested here.

## 1. Prediction (before any number)

Notation: real phases, tau' = D + A (dilaton plus axion), A = 2/pi, r_X the one-theta remainder after the gauge shift of x is removed:
r = 2 + lp-slash p-slash (l vertex), 2 ((A.27)), 2 (axion). a = l_p.k.

**Lowest order.** W0 = A tau(x, theta) with tau(theta) = tau + N theta lambda + N2 theta G-slash theta + ..., G-slash = k_m b_nr Gamma^{mnr}.

**Partner.** (2.26) defines W-hat as the linear supersymmetry image of the theta = 0 action. At order theta^2 with an external tau'-type X(p) and G(k), only one term exists:
A_2(X(p), tau'(k)) times the lowest coupling of G, because tau' sits in tau(theta) at order zero and nowhere else. So

    partner = N2 theta^T [A_2(X,tau')] G-slash theta,   A_2 = -8 - 4a - ... (l),  -8 ((A.27), axion),

the same A_2 as for one theta. For D and A alone, the tau'-bar part of X could also enter through <G-bar[theta theta X] G>. G-bar there is p contracted into theta Gamma theta p,
so this only makes terms with k^p^(p.b) and (p.k) p^b. Neither is the structure G-slash, and I read only the latter.

**Map.** theta-hat = (1 + r/A)^T theta on both thetas gives

    <X, G, theta, theta> / N2 = theta^T [ A_2 G-slash + r G-slash + G-slash r^T ] theta  (+ a shift of x: p^b terms).

In words: the scalar in units where the log term is -8 p.k log(1/eps) should be -8 + 2n for a state with n thetas: -8 (n = 0), -6 (n = 1, known), **-4 (n = 2, predicted)**.
For the l vertex add lp-slash p-slash on each theta: trace part +1 each, so -4a - 2 for a polarisation that does not see the rotation, and other values, fixed by the matrix formula, for ones that do.

**Is G's own normalisation a loophole?** One can always say "X rescales the coupling of lambda by 2 and of G by 4" instead of "X rescales theta by 2": W alone cannot tell these apart, for any choice of fields.
It does not matter, because what enters the amplitude is the total coupling of X to the state with n thetas, and that is what is computed here. The physical content is the number for n = 2, which no one-theta number fixes:

| reading | n = 2 scalar, (A.27) or axion |
|---|---|
| r rescales theta | -4 |
| r belongs to the closed dilatino only | -8 |
| r acts once per state, not once per theta | -6 |
| anything else | supersymmetry, the vertices or the code is wrong |

G's normalisation cancels: both the amplitude and its log term are proportional to <G theta theta>, since the log comes from phi exchange and phi couples as i k_mu to everything.

## 2. Criteria (before any number)

1. Engine first reproduces the two-dilaton function (-4 each for <DD>, <DA>, with -2 l.k terms) and the one-theta function (-3 per half, with the lp-slash p-slash term) in at least two picture choices.
2. G vertex and X vertices pass the BRST contour test below 1e-10. The G vertex is transverse, k^m b_mn = 0.
3. Fits in y close to 1e-6 at a held-out y; 1/y0 pieces cancel; two values of p.k extrapolated to zero.
4. At least three picture choices for a dilaton, with bulk, walls and kappa^1 separately different, and the same total to 0.03.
5. PASS: scalar -4 to 0.05 for (A.27) and axion, and the matrix formula to 0.05 for the l vertex, for at least two polarisations with different rotation parts.
6. FAIL: a picture-independent total that differs by more than 0.1. UNDECIDED: totals depend on the picture choice.

## 3. Results

New engine: psi, S and the phi ghost bosonised on a lattice with cocycles, bc and eta-xi by Wick's theorem, theta integrals over the whole boundary as principal values. It shares no code with BLIND-RWALL, PHYSICAL-DISC or BLIND-THETA's engine A.

**Checks on known numbers.** Closure residuals 3e-16; a flipped ghost sign and a non-transverse G both fail. No theta: -8 + 4 and 0 - 4, both -4. One theta: -5 + 2 and -1 - 2, both -3, with lp-slash p-slash coefficient 1/2.

Two thetas, l_p.k = 0.37. Polarisations of b: 1 has p.b = l_p.b = 0; 2 has p.b nonzero; 3 has l_p.b nonzero.

| X | pol. | changers | total | predicted |
|---|---|---|---|---|
| axion | 1, 2, 3 | L+ L- | -4.0000 each | -4 |
| axion | 1 | L+ L+ | -4.0000 | -4 |
| (A.27) | 1 and 2 | D+ L+ L-, D- L+ L- | -4.0002 | -4 |
| l | 1 | D+ L+ L-, D- L+ L- | -3.4802 | -2 - 4a = -3.48 |
| l | 2 | D+ L+ L- | -1.4801 | -4a = -1.48 |
| l | 3 | D- L+ L- | -5.4802 | -4 - 4a = -5.48 |
| l | 1 | D+ D- L+ | -11.480 + 7.982 (walls) = -3.498 | -3.48 |
| l | 1 | D+- L+ L+ | -19.48 and 12.52, mean -3.480 | -3.48 |

Polarisations 2 and 3 see the rotation in lp-slash p-slash with opposite signs; 1 sees only its trace. So the trace part (+1 per theta) and the rotation are tested separately.

Both competing readings in section 1 (-8 and -6) are excluded. The scalar is -8 + 2n at n = 0, 1, 2.

**kappa^1.** Its coupling to D is odd under D+ <-> D-. The bulks for (D+, L+, L-) and (D-, L+, L-) are equal, and so are their walls, so the exchange is zero there. With (L+, L+) the bulks are -3.48 -+ 16 and the mean needs no exchange.

**Two thetas near each other.** Poles at x1 = x2 are phi exchange and cancel between the two orderings (theta Gamma^m theta = 0). kappa^1 cannot be made from two thetas by ghost number.

**Vertical segments** (not needed when both thetas sit with G). One theta on each side: vanishes as sqrt(y0), all dilaton cases. Both with X: see the departure below. For the axion none can contribute: the segment has no factor of k, and G-slash needs one.

## Departures from the criteria

- **One interpretation was made after seeing a number.** With both thetas on the X side I first sent the changer straight from G to X, and the dilaton total came out 1.62 too high. That piece is 16/(pi c)^2, where c sqrt(y0) is the cut on |x|. It comes from both thetas sitting in the neck, where this choice leaves the disc holding them with no changer and lets a weight -1 state through.
  A changer on each disc, which SFT requires, sends it to the theta pair first. The segment then goes to zero, for two different heights and in every dilaton case. The axion, with no such segment, gives -4 on its own.
- The kappa^1 exchange with both changers on one side of G (+-16) is inferred from D+ <-> D-, not computed. The plain principal value there gives 13.47 with the wrong sign. I think it has the same neck problem but did not check. Nothing above uses it.

## 4. The sixteen-theta integral, without the map

Put N - 16 legs tau' and 16 legs lambda_j. At lowest order int d^16 theta prod_j (N theta^T A lambda_j) = (NA)^16 det[lambda]. At next order one disc joins X and lambda_j, so lambda_j becomes (A_2 + r)lambda_j / A. Then

    sum_j det[.., (A_2 + r) lambda_j / A, ..] = det[lambda] (16 A_2 + tr r)/A.

This is + tr r / A for each tau' leg X. The same follows from W(theta) = W-hat(theta-hat), theta-hat = (1 + r/A)^T theta, d^16 theta = det(1 + r/A) d^16 theta-hat.
Only (tau', lambda) and (tau', tau') pairs grow with N, so **a_1 needs only the n = 0 and n = 1 discs**. The n = 2 disc checks that eight G legs give the same answer as sixteen dilatini: 8 x 4 = 16 x 2.

**Thesis signs.** h in (2.23) is the inverse map, h = (1 + r/A)^-1, so (2.24), (2.26) and (2.27) are right. (2.27) with (2.29) gives h_1 = + Delta V, so det(h)^-1 = 1 - 16 Delta V; (2.31) prints a plus.
(2.63) uses 1/A = + pi, while (2.39) against (2.67) needs A = -2/pi. With A = -2/pi, Delta V is negative and -16 Delta V is positive. Two sign slips cancel. The two factor-2 slips BLIND-THETA found are separate.

**A point about a_2, not a_1.** h depends on theta once delta tau is completed by supersymmetry, so the Jacobian is 16 - n_i for leg i, and the sum over legs is 16(N - 1), not 16 N. The linear term in N is unchanged.

**A consistency remark, not evidence for the map.** For (A.27), one more tau' leg on N legs changes the pair sum by sum_j (-8 + 2 n_j) = 8(4 - N). Times 1/256 this is exactly the soft recursion (1.96), (4 - N)/32.
So the other rows must cancel for that vertex. They do in PHYSICAL-DISC's ledger: -8 - 1 - 1 + 10 = 0 in units of pi.

## 5. What this does not settle

- **The phi rule (2.15).** Its linear term is fixed by momentum conservation only if terms of second order in phi exponentiate: any other phi phi term would give derivatives of delta(P) (CONDITIONAL, not computed). The disc <X, tau', phi, phi> is the direct test and the best next calculation. Its walls carry the lambda-tilde dependence.
- "X rescales theta" and "X shifts each state by its number of thetas" are the same statement here. No disc separates them, and no amplitude cares.
- Nothing here bears on whether all rows of the ledger belong to one chain.

**Strongest objection.** Every dilaton total rests on dropping the 16/(pi c)^2 segment, and that argument came after the number. The picture choices do not test it, because they share it. For it: the value depends on an arbitrary cut, and the axion has no such segment and gives -4. A fresh reader should check it. I also knew the predicted answer.

