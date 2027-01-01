# Blind recomputation of the D(-1) one-dilaton ledger, theta map excluded

> **Ramond wall for (A.27) superseded, 1 January 2027.** A direct correlator calculation, [BLIND-RWALL](BLIND-RWALL.md), gives 24L−8π, not the 24L−12π argued here from Jacobi plus Stokes. This page had warned that a constant along the wall could escape its tests. The other entries stand.

## Decision criteria

Honesty note: these were written after the entries for vertex (i) had been worked out in scratch, and before
any result for vertex (ii), the annulus of (ii) or the (ii) minus (i) comparison was known.

1. An entry counts only if its sign and normalisation are fixed by an invariance test, not by the thesis's printed value.
2. "Nothing missing" requires the lambda-tilde terms to cancel in the total to within numerical error below 1 per cent of one unit of
   lambda-tilde. If they do not, the total is reported as incomplete.
3. The (ii) minus (i) comparison passes only if the direct difference equals the BRST value, constant included.
4. The thesis's supersymmetry target is not used anywhere to choose a sign or a constant.

Further honesty notes. The invariance tests in criterion 1 were: independence of where the picture-changing operator (PCO) sits, X or X-tilde,
on the closed string; independence of the three-open-string PCO position; independence of the disc local radius. They were chosen while
the vertex (i) entries were being worked out, so this is not a pre-registration for (i).

## Result

Thesis S units; L is lambda-tilde; u runs over (1/L, pi - 1/L). `m` marks an entry whose density was evaluated directly,
`s` one derived through Stokes or Jacobi without a direct evaluation. All entries are NUMERICAL or derived by hand, none PROVED.

| entry | (i) polarisation with l | (ii) vertex (A.27) with factor 1/sqrt 8 |
|---|---|---|
| (a) x map | -20 L + 4 pi  `m` | -30 L + 10 pi  `m` |
| (b) ghost/gauge volume Y | 2 L + 0 (density csc^2 u)  `m` | 3 L - pi (density 3/2 csc^2 u - 1)  `m` at u = pi/2 and beta = 1/2, rest `s` |
| (c) NS: auxiliary kappa^1 loop | 2 L - pi (density cot^2 u)  `m` | 3 L - pi (density cot^2 u + 1/2 csc^2 u)  `m` |
| (c) NS plus R, annulus vertex region and C-(O) exchange | 0  `s` | 0  `s` |
| (c) Ramond wall | 16 L - 8 pi (density 8 cot^2 u)  `s` | 24 L - 12 pi (density 12 cot^2 u)  `s` |
| **total without theta** | **0 L - 5 pi** | **0 L - 4 pi** |

The lambda-tilde parts cancel in both totals without the theta map, so that map should carry none.
Criterion 2 passes. It passes only because of the Ramond wall: without it the remainders are -16 L and -24 L.

**Against the thesis.** I do not get its supersymmetry total. That target is 15 pi for (i), so the theta map would have
to be 20 pi. With the thesis's printed 16 pi the total would be 11 pi for (i) and 12 pi for (ii). CONDITIONAL: I did not compute
the theta map.

## Derivation in brief

**Method.** Correlators are free-field ones on the doubled sphere. Off-shell amplitudes are integrals of
< exp(dt B) prod (X(y) + dy d xi(y)) prod V >, which is closed under d + Q. Where the PCO arrangement jumps, a wall term with
xi(B) - xi(A) is added. Kinetic signs and open/closed normalisations came from PCO independence, not from the thesis;
its relative signs agree with mine.

**x map.** Two walls contribute as the other closed string k approaches the boundary. Keep only the coefficient of k on leg k, per unit trace
of k's polarisation, with x the boundary position. For (i) it is -i/x^2 k + (i/2)(sqrt8 e_p k)/(1+x^2). For (ii) it is
-(3i/2)/x^2 k + i k/(1+x^2). The first wall, -2i k/(1+X^2), changes sign with the PCO side and is cancelled by kappa exchange.
Traces 8 = 10 - 2 for (i) and 10 for (ii) give the table. Moving the PCO on the soft vertex from X to X-tilde leaves the k coefficient unchanged.

**Ghost entry.** Three cyclic walls give (1, -1, 1) times csc^2 u for (i). I find no constant. The thesis's constant in (2.152)
traces to logarithms of negative local radii in (2.128) and (2.131). With positive radii the kappa-exchange logarithms cancel exactly.
A non-zero constant would also change sign between X and X-tilde.

**Ramond wall.** The boundary of the C(OO) region is v0(u) = 1/(alpha^2 L^2 sin^2 u). The thesis says the PCO arrangements agree there.
That holds only in the NS sector. In the R sector one PCO jumps from the closed string to the open propagator. At small v only
the dlnv part survives, as -4 cot u dlnv. With dlnv0 = -2 cot u du this is +8 cot^2 u du. Its weight, eight net states,
comes from the Jacobi identity. Its sign comes from d(-4 cot u dlnv) cancelling the weight-zero R density -4 csc^2 u du dlnv.
The result is the same for X and X-tilde.

**Radius test for (i).** Under rho(beta) -> rho exp h(beta), the responses times cot u are kappa -1, Y -1, R wall -8, x map +10. They sum to 0.

**Vertex (ii).** BRST closure requires both ghost terms with unit coefficient, as in (A.27): PASS. Its one-point function is then
-2 sqrt8 k.nu, against -2 k.nu for (i). It therefore needs a factor 1/sqrt 8, which (A.27) omits. Its ghost terms must be raised with a PCO
average taken in the disc coordinate (z - i)/(z + i). A circle in z gives position-dependent nonsense.

## Difference (ii) - (i)

V(ii) - V(i) = Q Lambda, with Lambda linear in l.

* *From the disc two-point function.* (i) contains 2(l_p.k + l_k.p), in the units where the real-dilaton constant is 8; (ii) has no l terms. Summing
  the l_p part over the N legs with momentum conservation gives -2, independent of N. Invariance of the N-point total then needs
  S(ii) - S(i) = 2/|A| = **+pi**, with |A| = 2/pi.
* *From edge forms.* X X-tilde Lambda on the strip edge gives densities -1/2 cot^2 u per boson, +1/2 csc^2 u for kappa and +1/2 csc^2 u - 1 for Y.
  The NS sum is -4 cot^2 u, which is eight net states. By Jacobi the Ramond wall changes by +4 cot^2 u.
* *Direct.* x map -10 L + 6 pi, Y + L - pi, kappa + L, wall +8 L - 4 pi: sum **+pi, no L**. The boson edge form gives 5 pi; the extra
  pi is exactly the p (l.k) term that matches the two-point change. Criterion 3 passes.
* *Theta-map difference.* By the same Stokes argument it is the Ramond edge form in the open-propagator arrangement. Its dlnv part vanishes. Its
  du part is a non-zero constant for X alone and, by reflection u -> -u, opposite for X-tilde. So the difference is 0
  with the symmetric average, but not for a one-sided PCO. CONDITIONAL: the reflection sign was argued, not computed.

## Thesis formulas that failed

(2.56) has a spurious factor 2 in the 2 Delta U term; (2.165) and (2.171) disagree with (2.163), which my wall supports; (2.152), (2.155)
and (2.49) disagree among themselves on the ghost constant; the two region labels near (2.91) are swapped; the Ramond wall is missing; (A.27) lacks 1/sqrt 8.

## What is weak

1. **Strongest objection.** The Ramond wall was not evaluated as a correlator with spin fields and explicit xi differences. Its size comes from
   Jacobi plus Stokes, and L cancellation supports it. Any extra constant times du along the wall would escape every L test. The one-sided theta
   remark shows that such constants exist in this sector. For (i) I found none, by hand.
2. The Ramond part of the (ii) - (i) test uses the same Jacobi argument, so it does not check the wall of (i) independently.
3. The sign of the two-point comparison relies on my sign bookkeeping for the soft vertex.
4. Direct (ii) Y values (0.428 and 0.258 against 0.430 and 0.250 predicted) carry about 3 per cent discretisation error.
5. No specialist or second reader has checked this.

**Leaves open.** What is the theta map with a stated, symmetric PCO choice on the closed string, and does its constant equal 20 pi?

## Check script

`check_blind_xmap.py`: one process, about 30 s. It evaluates closure, normalisation, the kappa densities, both x-map walls,
one cyclic Y wall for (i), the Y difference and the edge form. Lines marked [analytic] only check arithmetic; the Ramond wall is among them.
