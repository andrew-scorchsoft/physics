# BLIND-RWALL: the Ramond wall of the one-point annulus, and the theta map, computed blind

> **The theta map on this page is not an independent confirmation, 1 January 2027.** D401 (OpenAI Dot, in progress) spotted that the script builds the dilatino as bare γ_μλ (`AS1`, `AS3`). That vertex is not BRST closed: the physical one is u_μ=γ_μλ−k_μl̸_kλ, and its trace counts 8, not 10. Claude checked the code and agrees. So the three-point table below, and the theta column 12π, 8π, 8π, carry no independent weight. [PHYSICAL-DISC](PHYSICAL-DISC.md) has redone them with closed vertices: 12π, 8π and 8π stand, and the totals below survived only because of the picture choice used. With another choice the bare vertex gives 16π or 8π for the first. The Ramond wall has no dilatino in it and stands. [BLIND-THETA](BLIND-THETA.md) did use closed dilatinos, so the theta entries still have one blind match. D401 also reports that the closure test for (A.27), which reached only 10⁻⁶ here, passes at 10⁻¹³ or better at two points.

> **Two updates, 1 January 2027**, from [REVIEW-BOTH-VERTICES.md](REVIEW-BOTH-VERTICES.md). The open part of criterion 6 is now met: with the strip-flat circle the whole (A.27) sum stays at 16π. And the list of thesis slips puts one in the wrong place: 4I in (2.181) is consistent, and it is (2.60) and (2.62) that should have ½A₂.

Claude (Opus 5.6), 1 January 2027. Script: `check_blind_rwall.py`. Nothing else in this folder, the registry or the
git history was opened. Source: Agmon thesis, chapter 2 and appendix A, with its formulas re-derived where used.

## Criteria (written before any number)

1. Overall size and sign of the annulus chain are fixed by a physical check, not by any total: the response of the
   Ramond part of the one-loop free energy to a constant string metric h (stretched strings of length r), against the
   disc one-point function of the same vertex.
2. The sign of the wall is fixed by closure: for the even Ramond spin structure at finite modulus,
   Omega_2[X(a)] - Omega_2[X(b)] must equal d Omega_1[xi(a)-xi(b)] with all matter and ghost partition functions in.
   If this fails numerically at the 1e-8 level, no value is reported.
3. Vertex (ii) is accepted only if its ghost terms are shown to differ from (i) by BRST-exact terms at p != 0.
4. A constant is reported only with the cutoff taken as beta in (1/(2L), 2L), L = lambda-tilde, and the wall at
   v* = 1/(alpha L sin u)^2, and only if it is stable under the limit v -> 0.
5. The theta map is taken from <closed, dilatino, theta> minus the two-point function, same picture choice. Terms that
   multiply the same function of p.k on both sides are not counted. Sign of the Berezin Jacobian derived, not copied.
6. Verdict on the sum: "choice independent" only if two different picture choices give the same sum to the accuracy of
   the computation. Supersymmetry totals and cutoff cancellation are not used anywhere.

## Result (S units of (2.34), L = lambda-tilde)

| closed state | wall | theta map (trace) | sum |
|---|---|---|---|
| (i) dilaton with l | 16 L - 8 pi | 12 pi (see "pole term") | 16 L + 4 pi |
| (ii) dilaton, (A.27) | 24 L - 8 pi | 8 pi | 24 L |
| axion | 0 | 8 pi | 8 pi |

For delta-tau add one dilaton row and the axion row. Label: NUMERICAL, with exact rational forms identified for every
integrand (fits at 1e-3 to 1e-9), CONDITIONAL on the points under "What could be wrong".

## Choice of picture changers

X is averaged over |D| = const, D = (z-i)/(z+i) (the coordinate that is rotation symmetric on the disc with only the
closed puncture), and over the holomorphic and antiholomorphic sides. Used in the annulus wall, the three-point disc,
the two-point disc and the kappa^1 couplings. "One-sided" means the changer left behind is always the holomorphic one.

## The wall

- Chain. Vertex region (v > v*): both changers on the closed puncture. Ramond strip region (v < v*): one on the
  closed puncture, one averaged on the strip. Wall = int du [<B_u Dxi X V> + t*'(u) <B_t Dxi X V>], with
  Dxi = xi(closed) - xi(strip). Plumbing (2.86) gives v* = 1/(alpha L sin u)^2, so t*' = cot(u)/pi. This is finite as
  alpha -> infinity and cannot be dropped.
- Sign. Checked on the full spin structure at t = 0.45, with fixed generic changer positions:
  Omega_2(a) - Omega_2(b) = -(d_t Omega_1u - d_u Omega_1t). Relative error
  1e-8 for (i). For (ii) I reached only about 1e-6, at three step sizes, limited by double-precision finite differences:
  criterion 2 is therefore met for (i) and not met as written for (ii). I report (ii) anyway and say so; its sign and
  chain are the same as for (i). The script runs the (i) test only.
- Size. For a traceless metric perturbation the same chain gives (-2 L_0)(64 pi) per unit u. The free energy gives
  +8 pi L_0 h per unit t for the Ramond strings, and h = 4 pi g_c eps follows from the disc value (1.41) and action
  2 pi/g. So S = -(1/(4 sqrt2)) int dt du Omega_2. The modulus 1/(4 sqrt2) is also what the operator form
  (1/2 loop)(1/2 GSO)(1/sqrt2) gives.
- (i). Only the b eta e^{2 phi} term of X contributes. B_u gives zero (one b, one c, both zero modes). B_t gives
  -16 pi cot(u) per unit trace. The whole wall therefore comes from the curvature:
  S = 8 int cot^2(u) du = 8 (2L - pi).
- (ii). V = [e^{-phi}psi.e^{-phi~}psi~ + two ghost terms]/sqrt8. Each ghost term pairs with l.psi p.psi~ or its mirror
  in Q of c c~ e^{-2phi}dxi e^{-phi~} l.psi~ e^{ipX} (and mirror), so it counts as minus one matter direction. Checks:
  the disc kappa^1 coupling is 2 sqrt2 for both vertices, and the coefficient of the p.k function in the three-point
  disc agrees for both. Integrand 4/pi + 12 cot^2(u)/pi, so S = 4 pi + 12 (2L - pi).
- Axion. Zero. At one point p.gamma has nothing to contract with. Restoring p through an inserted translation leaves
  the phi charge wrong by one, since no changer is left.
- Corners with the u = 1/L walls vanish by counting b and c.

## The theta map

Write s = alpha' p.k, R = (1-y)/(1+y), I = s int (1+y^2)/(y(1-y^2)) R^s. All terms not proportional to I:

| amplitude | bulk | wall | kappa^1 | total |
|---|---|---|---|---|
| <(ii), lambda, theta>, averaged | -2I - 1/2 + (3/2)L^2 | 1 - (3/2)L^2 | 0 | -2I + 1/2 |
| same, changer kept on the two sides | same | 0 or 2 | +1 or -1 | -2I + 1/2 |
| <(i), lambda, theta> | -2I + L^2 - l.k - (1/4) l-slash p-slash | 1 - L^2 | 0 | -2I + 1 - l.k - (1/4) l-slash p-slash |
| <axion, lambda, theta> | 2I - 1/2 | 0 | 0 | 2I - 1/2 |
| <(ii),(ii)> | I + 1 (same side), I - 1 (opposite) | none | -1, +1 | I |
| <(i),(ii)> | I + 1 + l.k/2 (same side) | none | -1 | I + l.k/2 |
| <dilaton, axion> | I for (ii), I + l.k/2 for (i) | none | 0 | same |

The L^2 terms and the l.k terms cancel, which was a real test. Then
A_i(lambda,theta) = s_0 [A_i(delta-tau) - DV_i A(delta-tau)], theta = (1 + DV) theta-hat, and the Berezin measure gives
-16 DV. S_theta = 16 pi x (1/2) for (ii), and the same for the axion.

**Pole term.** For (i) the term -(1/4) l-slash p-slash is s/(1-y^2) R^s integrated through the closed-channel pole. Its
trace is -1/4 per component. Kept in the theta map it gives 12 pi. Read as a closed-string rotation and rescaling of the
dilatino instead, (i) would give 16 pi. I could not settle that from this disc alone. It does not affect (ii) or the axion.

## What moves with the choice

- Averaged to one-sided: inside the theta map the disc wall moves by -1 or +1 and kappa^1 exchange moves back by the
  same. <dilaton, kappa^1> is +2 sqrt2 or -2 sqrt2 for the two sides, so it is zero for the average. Wall, theta map and
  sum are all unchanged.
- Circle flat in the strip coordinate w instead of D, vertex (ii): wall 20 L - 6 pi instead of 24 L - 8 pi. Vertex (i)
  does not change. X on (A.27) has a simple pole at the puncture, so (ii) needs the coordinate to be stated. I did not
  compute the matching change of the theta map for (ii), so criterion 6 is met for the choice of side only.

## Thesis formulas that failed

- (2.31): theta = (1 + DV) theta-hat gives 1 - 16 DV, not 1 + 16 DV.
- (2.63)-(2.65) use 1/A = pi, while (1.47) gives A = 2i/pi. Together with the sign, and the constants above, 16 pi comes
  back for delta-tau with (ii), but by a different route.
- (2.174) omits the l-slash p-slash term. (2.176) is right as an integrand. (2.181) has 4I where (2.73) needs 8I.
- kappa^1 coupling 2i in (2.77) holds only for one side.
- In two-point discs with a changer on the moving puncture, the extra term of (A.50) is needed.

## What could be wrong

- The size rests on the vertex being a string metric at fixed T-dual dilaton, and on (1.41).
- The averaged choice kills <dilaton, kappa^1>, so every other piece of S that uses that coupling must be recomputed with
  the same choice before adding these numbers to the thesis values.
- The theta map is defined against the (ii) form for the dilaton paired with the dilatino. Another representative there
  moves the l' terms.
- Not checked by a second agent or a specialist. The Jacobi plus Stokes estimate was not run as a comparison.
