# Blind calculation of the theta entry for two dilaton vertices

Blind: done from the Agmon thesis (chapters 1 and 2, appendix A) only, without opening other files of this project on the question. Script: `check_blind_theta.py` (about 25 s).
Labels: NUMERICAL means exact free-field correlators evaluated in floating point, fitted to a closed rational form and integrated analytically. No specialist has checked this.

## Decision criteria, fixed before the theta numbers

(The two-dilaton function with vertex (i) had already been run, as a test of the code.)

1. Every vertex used must be BRST closed, tested by independence of a correlator from the picture-changer position (relative error below 1e-8).
2. A coefficient is accepted only if the fitted integrand closes to 1e-8, the extrapolated zero-momentum coefficient is stable to 1e-3 at five random
   kinematic points, and at least two picture assignments give the same total (vertex region + vertical segments + kappa^1).
3. The map is read only from structures that do not involve the dilatino's gauge vector. If the constant changes with that vector, or between an l-dependent
   and an l-independent dilatino vertex, the extraction has failed and I say so.
4. The sign and size of the kappa^1 exchange must be fixed by the calculation (independence of picture side), not copied.

Departures: the three-point coefficients used three kinematic points (two-point: five; axion in the Clifford code: five). Some fits closed to 1e-7 or 5e-7, not 1e-8; results then sit within 1e-4 of the quoted numbers after the O(p.k) term.
The dilatino's closure was tested with the BRST contour, not by moving a picture changer.

## Answer (NUMERICAL)

`16 dV` in the thesis's S units. "Field" rows are normalised so that the dtau entry is the average of the dilaton and axion rows.

| | vertex (i), e = (eta - k l - l k)/sqrt8 | vertex (ii), (A.27)/sqrt8 |
|---|---|---|
| real dilaton | **24 pi** | **16 pi** |
| axion | **16 pi** | **16 pi** |
| dtau | **20 pi** | **16 pi** |
| <dtau dtau>, thesis sign: constant | 8 | 8 |
| coefficient of (l_p.k + l_k.p) | 2 | 0 |
| real <D D> alone, including kappa^1 (my sign): constant, coefficient | -4, -2 | -4, 0 |

The thesis prints 16 pi. For vertex (i), which is the one it says it uses, I do not reproduce that. Agreement with vertex (ii) is a coincidence of two slips (below).

## Units and how the map is read

Use alpha'=1 and strip g_c and C_D2. Choose real phases, dtau' = -i dtau, so the dilaton and axion one-point functions are equal and A' = A_dtau' = 2/pi (thesis (1.47): 2i/pi).
Then A_2' = -A_2(thesis) and S = iS'. The ratio of prefactors in (2.39) and (2.67), 1/256 against 1/(128 pi), confirms |A| = 2/pi and that S' is the thesis's unit.

With W = W0 + W1, W0 = A' dtau' + N theta lambda A', the three-point function is

    <X(p), lambda(k), theta> = N theta^T [ A_2(X(p), dtau'(k)) + r_X ] lambda ,

since a background X changes the coupling A' of lambda by A_2 (that is the susy image of the two-point function) and the rest, r_X, rescales theta:
theta_hat = (1 + r X/A')^T theta. Sixteen thetas must be soaked up, so the integral gains det(1 + rX/A') = 1 + tr(r)X/A'. Hence

    S'_theta = tr(r)/A' = (pi/2) tr(r).

No Grassmann Jacobian sign has to be remembered in this form. N = -4 pi i comes from the log(cut-off) term. The separate two-point function <lambda theta> = 8 agrees in size with |N|A' = 8.
The partner with two thetas (X, an NSNS three-form state, theta, theta) must carry (1 + r/A')^T twice. That is a prediction of the map; I did not compute that four-point function.

Two slips in the thesis, in this step alone:
- (2.63)-(2.64) with the leading term of (2.62) amounts to 1/A = pi, but (1.47) gives pi/2. The phi calculation, (2.55)-(2.57), does use pi/2. With the thesis's own remainder r = 1 the answer would be 8 pi, not 16 pi.
- (2.27)-(2.30) define h = 1 + dV, and then det(h)^-1 = 1 - 16 dV, not (2.31). Used with the correct sign of A the final sign is positive.

## Vertices

- Dilaton (i): closed. Dilaton (ii): closed only for ghost coefficients (+1, +1), as printed in (A.27), but it must be divided by sqrt8. It then gives the same <phi dilaton> and one-point function as (i).
- Dilatino (A.34) as printed is **not** closed: kslash gamma^mu lambda = 2k^mu lambda. I used two closed versions:
  (a) gamma^mu lambda - k^mu l_kslash lambda;
  (b) without l_k: c cbar [ e^-phi psi_mu e^(-phi~/2) S~ gamma^mu lambda + sqrt2 e^-2phi dxi eta~ e^(phi~/2) S~ lambda ], and its mirror. The sqrt2 is fixed by closure.
- The axion is normalised by <phi axion> = <phi dilaton>.

## Two-point functions (vertex region + kappa^1)

Picture changers are averaged over the rotation-symmetric circle of each closed puncture (coordinate (z-z0)/(z-z0bar)).

| | same-side pictures | opposite sides |
|---|---|---|
| vertex region, constant | -8 | 0 |
| kappa^1 exchange | +4 | -4 |
| total | **-4** | **-4** |

The coupling <D kappa^1> is -sqrt8 or +sqrt8 for the two sides. Demanding side independence fixes the exchange to (1/2)<D kappa><kappa D>. This holds for both vertices.
Also <D(p) A'(k)> = -4 - 2 l_p.k (i) or -4 (ii), and <A'A'> = -4. All have the same log term, -4 p.k log(1/eps).
Together, A_2' = -8 - 2(l_p.k + l_k.p) for (i) and -8 for (ii). This agrees with (2.38). In (2.39) the printed summand 8 + 2l_i.p_j + l_j.p_i should have 2 in both places, as its right-hand side needs.

## Three-point functions

Integrate theta over the whole real line and y over (eps,1). Entries are divided by N and are for the NSR half of the dilatino. The RNS half is the mirror image, with sides swapped. Here `a = l_p.k`.

| dilaton (i): picture changers on | vertex region | kappa^1 | total |
|---|---|---|---|
| D left, dilatino NS side | -5 | +2 | **-3** |
| D right, dilatino NS side | -1 | -2 | **-3** |
| D left, dilatino R side | +3 | -6 | **-3** |
| D right, dilatino R side | -9 | +6 | **-3** |

These assignments match the picture changers of the propagator regions, so no vertical segment is needed. The kappa^1-dilatino-theta integral has a pole where theta meets kappa^1.
I take the principal value, because the thesis's local coordinates cut both orderings symmetrically. No R-sector field other than theta itself has weight zero, and theta is not propagated.

Full matrix structure, both halves. No other structure appears: l_pslash l_kslash has coefficient 0.

    D (i):  -6 - 4 l_p.k + l_pslash pslash - pslash l_kslash
    D (ii): -6                             - pslash l_kslash
    axion:  -6                             - pslash l_kslash

With dilatino vertex (b) the last term is absent and everything else is unchanged (run for D (i) and the axion).
Subtract A_2 summed over dtau'(k): -8 - 4 l_p.k - 2 l_k.p (i), or -8 - 2 l_k.p (D (ii), axion). Writing rho = sqrt2 r,

    rho_D(i) = 2 + l_pslash pslash + [l_kslash pslash],   rho_D(ii) = 2 + [l_kslash pslash],   rho_A = 2 + [l_kslash pslash].

**The bracket is dropped.** It has the form p_mu dtau(p) times theta gamma^mu (l_kslash lambda): a shift of x^mu built from theta and the dilatino's gauge parameter acting on W0.
It belongs to the susy completion of the nonlocal x-map (the dU'' term of (2.20)), is not a linear map of theta, and vanishes identically with vertex (b). Its trace, 16 l_k.p, could not feed a constant either.
By contrast l_pslash pslash = 1 + (1/2)[l_pslash, pslash] belongs to the dilaton background itself and has trace 16. The commutator is a local rotation and is traceless.

Traces: 48, 32 and 32. So S' = (pi/2)(48, 32, 32) = (24, 16, 16) pi, and dtau is the average with the axion.

## Checks

- Dilaton: four picture assignments with vertex (i), two with (ii), two dilatino vertices, NSR and RNS halves, and three kinematic points.
- Axion: a Clifford-algebra calculation using the four-spin-field formula (A.53) and the Lorentz Ward identity. Then an independent bosonised lattice code, with the picture changer on the NS side and on the R side. All give -3 - (1/2) pslash l_kslash per half.
- Nothing depends on the cut-off except the p.k log already in A_2.

## Strongest objections, and what is open

1. The map is read from one theta only. The two-theta partner was not computed.
2. The split between x-map, theta-map and two-point function is not gauge invariant. Only the sum with Y, the x-map and the annulus is.
   Going from (ii) to (i) moves the two-point sum by the equivalent of +pi (momentum conservation) and the theta entry by +4 pi, so the other entries together must move by -5 pi.
   I have not tested this. **It is the best next calculation**: the x-map trace for both vertices.
3. The theta-kappa^1 principal value assumes reflection-symmetric open-string coordinates. An asymmetric choice would shift this entry and has to be compensated elsewhere.
