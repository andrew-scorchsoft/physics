# Does a_1 need the phi rule (2.15)? A direct derivation, and the disc with two phi

Claude (Opus 5.6), 1 January 2027, task `phirule`. Script: `check_phi_rule.py`. Thesis = Agmon, sections 2.1.5, 2.2. L is its lambda-tilde. No specialist has checked this.
Not blind: I had read BLIND-MAPS, BLIND-XMAP, MAP-RULE and PHYSICAL-DISC, so I knew the one-phi answers. The two-phi number was not known.

## Verdict

- **a_1 does not need the phi rule (2.15).** The ten-phi entry follows from the discs with zero and one phi plus conservation of total momentum (section 1). It gives 10 dU + dU'' per leg, with the thesis's sign and factor. PROVED as algebra, CONDITIONAL on the N-point sum being proportional to delta(P).
- So 4 pi - 20 L (l vertex) and 10 pi - 30 L ((A.27)) rest only on one-phi numbers, which are recomputed here. NUMERICAL.
- **The two-phi disc agrees with the rule, constant and L.** T_2 - 2T_1 + T_0 goes to zero within 0.01 for both vertices. NUMERICAL, CONDITIONAL on the channel argument in section 5. The argument came after a first total that missed.
- The disc is a weaker test than hoped. Part of it is free, and the fixed part is momentum conservation again. It could have shown inconsistent vertices. It could not have given another a_1.

Sections 1 to 3 were written before any number of mine and are not changed below. Later remarks are in "Departures".

## 1. The ten-phi Jacobian without the map

Normalise phi so that one closed leg with m phi is A (ik.phi)^m / m!. Take N legs, one disc joining legs i and j, and pull out the translation factor:

    W1_ij(phi) = e^{i(k_i+k_j).phi} [ A_2 + A( b i(k_i+k_j).phi + b'' (i k_j e_i phi + i k_i e_j phi) ) + O(phi^2) ].

The integral over phi gives delta(P), and in the distribution sense

    int d^10 phi  iP.phi e^{iP.phi} = P.d/dP delta(P) = -10 delta(P),    int iP.e.phi e^{iP.phi} = -(tr e) delta(P).

- Sum over pairs: sum_{i<j} (k_i+k_j) = (N-1)P. So b gives -10 b (N-1).
- sum_{j not i} k_j e_i phi = P.e_i.phi, because k_i e_i = 0. So b'' gives -b'' tr e for each leg, N times.

With the thesis's sign, b = -dU and b'' = -dU'', this is N (10 dU + dU'' tr e) - 10 dU. **The N-linear part is the thesis's formula, sign and factor included, and no map was used.**
The N-independent part, -10 dU, goes into a_2, not a_1. The factor 2 in (2.56) must go: one pair gives (ip+ik) once.

**What is used besides the discs with zero and one phi?** Only that the total is proportional to delta(P). Terms of order phi^2 in the bracket cannot change the N-linear constant:

- (k_i.phi)^2 and (k_j.phi)^2 with coefficient c_s: the pair sum is (N-1) c_s sum_i (k_i.phi)^2. This is not a function of P. No annulus can cancel it, since an annulus with one closed leg has no factor N. So c_s = 0.
- (k_i.phi)(k_j.phi), coefficient c_m: gives (P.phi)^2, N-independent, minus sum_i (k_i.phi)^2, which the annulus with two phi must cancel.
- phi^2 (k_i.k_j), (phi e_i k_j)(k_i.phi) and the like: one factor sums to P, which removes one phi and leaves sum_i k_i.phi = P.phi. N-independent.
- (phi e_i k_j)(k_j.phi), and phi^2 with no momentum: cannot become P, so their coefficients must vanish.

One warning. Terms with p.k that vanish for one pair still count: (k_i.k_j)(l_i.phi) sums to (P.k_i)(l_i.phi), which gives -1. That is one of the two units in tr e ~ 10 - 2.
So for the l vertex the coefficient of (p.k)(l_p.phi) in the one-phi disc must be the one that k e(p) phi implies. I test it.

## 2. What the one-phi number fixes in the two-phi disc

The map in general is x' = phi + F(phi), with F for leg p equal to e^{ip.phi}(b phi + b'' e phi + F_2 phi phi + ...). F_2 is the phi phi delta-tau term. It depends on p and l_p only, and enters as ik.F_2. So it can only make terms with **one** k:
(k.phi)(p.phi), phi^2 k.p, (k.e_p.phi)(p.phi), and terms with k.l_p. It can never make (k.phi)^2 on its own. The change of the leading coupling is A_2, and it multiplies the full translation factor.

Take phi along zeta with zeta^2 = 0, zeta.p = 0, zeta.k not 0, p.k -> 0 and l_k.p = 0. Let T_n be the disc with n phi, divided by (N_phi i k.zeta)^n. Then F_2 drops out and

    T_n = A_2 + n r,      r = T_1 - T_0,      so   **T_2 - 2 T_1 + T_0 = 0**.

- **Fixed by one phi:** the (k.zeta)^2 and (p.zeta)^2 terms, constant, L and L^2 (which must be absent).
- **Free:** the cross term (k.zeta)(p.zeta), the zeta^2 terms with p.k, and terms with l_k.p (k.zeta)^2. They contain F_2. So part of the disc is a test and part is not.
- Both routes say the same thing: c_s = 0 is momentum conservation of the N-point function, and it is also "the same map acts on every phi".
- A failure would not give another a_1. It would mean that the sum of diagrams is not translation invariant.

**Numbers.** For two real dilatons, in units with |A_2| = 4 per pair (sign as in MAP-RULE, A_2 = -4), the known map gives r = -(1 - 4L/pi) for the l vertex and -(2 - 6L/pi) for (A.27):

| leg p | T_0 | T_1 | T_2 predicted |
|---|---|---|---|
| l vertex | -4 | -5 + 4L/pi | **-6 + 8L/pi** |
| (A.27) | -4 | -6 + 6L/pi | **-8 + 12L/pi** |
| axion | -4 | -4 | **-4** |

Competing readings: the map acts once per state, T_2 = T_1; or a compounding map, T_2 = T_1^2/T_0, which would have L^2.

## 3. Criteria

1. Vertices closed below 1e-10. Zero and one phi reproduce the table first, L terms included.
2. Changers: bulk one on each closed string and one on each phi; C(O) and C(OO) as in the thesis (all on the closed string, averaged on |D| = const); C(OOO) symmetric in its three open legs.
3. All vertical segments at y = y0, the corner where a phi changes disc, and kappa^1 exchange. The signs of segments and corners are fixed by a numerical closure test, not by the total.
4. PASS: T_2 - 2T_1 + T_0 = 0 to 0.03 for both dilaton vertices, with the L coefficient of T_2 within 1 per cent of twice that of T_1 - T_0 and no L^2 term, for at least two places where the phi changes disc and two orders of moving the changers.
5. FAIL: a total that does not depend on these choices and misses by more than 0.1. UNDECIDED: it depends on them.
6. The free part is reported as free. It is not counted as a pass.

## 4. Results

The matter engine is new (Wick pairings with exact index contraction). The ghost contractions, changer averages and y fit are reused from `check_map_rule.py`. It matches that script's lattice engine on six two-point integrands.
The sign of a segment is fixed by a local test: moving a changer from phi to the closed string changes the integrand by d of the segment.

**One phi.** T_1 - T_0 = -1 + 4L/pi (l vertex) and -2 + 6L/pi ((A.27)), for a phi on leg p. With 2r per tau' partner, A' = 2/pi and the axion at zero, S = -(pi/2) tr(2r)/2 gives **4 pi - 20 L** and **10 pi - 30 L**.
The coefficients of (p.k)(l_p.phi) and (l_p.k)(p.phi) are both +1 in the limit (0.990 at L = 64), as -k e(p) phi needs. They are 0 for (A.27). So the trace is 8 in one case and 10 in the other.

**Two phi.** l_p.k = 0.37, so T_0 = -4 - 0.74 for the l vertex. Leg k has the l vertex. "Sides" says whether the two bulk changers are on the same side.

| leg p | sides | T_0 | T_1 | T_2 found | T_2 predicted | T_2 - 2T_1 + T_0 at L = 16, 64, limit |
|---|---|---|---|---|---|---|
| l | opposite | -4.740 | -5.740 + 1.270 L | -6.745 + 2.547 L | -6.74 + 2.5465 L | -0.464, -0.120, **-0.005** |
| l | same | -4.740 | -5.740 + 1.275 L | -6.739 + 2.543 L | -6.74 + 2.5465 L | +0.464, +0.117, **+0.001** |
| (A.27) | opposite | -4.000 | -6.000 + 1.906 L | -8.007 + 3.819 L | -8 + 3.8197 L | -0.465, -0.121, **-0.007** |

- No L^2 term. "Once per state" (T_2 = T_1) misses by 1 or 2 and by half the slope. The compounding map would give L^2.
- The pieces differ by side and only the sum agrees. Bulk, same side: -8. One-phi wall on leg k: +4, two phi +8. kappa^1: +4, 0, -4 for n = 0, 1, 2. On opposite sides each of these flips, or is 0 for the bulk.
- Where a phi changes disc there is a corner with two changers moving at once. It is proportional to zeta.zeta, so it is zero here. The same holds where the two phi collide. So this choice of zeta does not test those regions.

## 5. Departures, and what failed on the way

- **The first total missed by 0.79** (L = 64), the same for both side choices and both vertices. By criterion 5 that was a FAIL. It used every state that crosses y = y_0. I then kept only the weight-zero states and missed by -1.62 = -16/pi^2.
- **Cause.** With both changers on the closed string, C(OO) grows like L. A correction of order 1/L in the other disc then leaves a finite piece: (4L/pi) x (2/(pi L)) = 8/pi^2 for each ordering.
  Two things follow. Heavy open states in the propagator region do not drop out, and they cancel the heavy part of the segment. And there is another segment, where one phi sits in the neck next to the closed-string leg that carries it. Criterion 3 had left it out.
- I computed that neck segment directly. It is 0.7713 and 0.8004 (l, L = 16 and 64) and 1.138 and 1.196 ((A.27)), equal to the missing fraction 1 - (2/pi) arctan L of the one-phi wall. That formula was written down before the run.
- **Its sign first came out negative.** The (A.27) size was also wrong, which exposed a sign bug in the routine that strips a ghost for the y modulus. The fix corrected both, and the local closure test passes with it.
- Criterion 4 is met only in part. I varied L and the sides, but not the order in which the two changers move: with zeta^2 = 0 the orders are related by relabelling. The axion and leg k with (A.27) were not run. The axion row is predicted from [AXION-ROW](AXION-ROW.md), not tested.
- Run time is about 100 s.

## 6. What is free, and not computed

The phi phi delta-tau term F_2 shows up only in (k.phi)(p.phi) and the other terms listed in section 2. It depends on how C(OOO) is chosen, which the thesis does not say.
The thesis's footnote 4 would fix it as F_2 = (b/2) phi (i p.phi). I did not test that, and a_1 does not use it. It does feed the N-independent a_2, along with -10 dU.

**Theta.** The sixteen-theta entry has the same status, from MAP-RULE section 4. So neither map rule is needed for a_1.

## 7. Strongest objection

- The claim that heavy states cancel between the segment and the propagator region is an argument (Stokes, term by term), not a computed sum. It was made after the first total missed. In its favour: it works for two vertices with different L terms, and the neck segment is a separate correlator with its own sign.
- Once only weight-zero states are kept, the two-phi disc nearly factorises into the one-phi wall times a translation of the other disc. So its agreement adds little that is independent.
- Section 1 assumes that the total conserves momentum. If some chain of diagrams broke that, the ten-phi entry would have no meaning. The two-phi disc checks this at one order only.

**Best next step:** a two-phi disc with zeta^2 not zero, at zero momentum. Its total must vanish (no potential for phi in a constant dilaton), and it uses what this test misses: the phi-phi collision, the corner and kappa^1 kappa^1.
