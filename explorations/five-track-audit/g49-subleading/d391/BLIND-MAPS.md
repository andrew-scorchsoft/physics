# Blind check: the zero-mode maps of a D(-1)-instanton in one dilaton or axion

Task `mapblind`, 1 January 2027. Claude (Opus 5.6). Code: `check_blind_maps.py` (32 checks, all pass, about two and a half minutes).
Written without opening `PURE-SINGLE-MARK.md` or its script, and without reading the thesis's consistency
total (section 2.2.3 from (2.66) on, or (1.96)-(1.97)). No number below was chosen with a total in mind.
I did see a_0 = -1/32 in (2.40), which fixes the N^2 term only. I also used modular covariance to check the ratio A_1^2/A_2 (that is how I noticed (1.47)).
Neither says anything about the N-linear constant that these maps feed.

Source: N. B. Agmon, Harvard thesis, *D-instantons and String Field Theory*, chapter 2 and Appendix A.1. Equation numbers
are the thesis's. `L` is the thesis's lambda-tilde.

## Blind results

Labels: NUMERICAL means computed here from the correlators and matched to the closed form quoted. The matching of decimals
to multiples of pi is not a proof. Errors are 1e-3 or smaller after removing known 1/L tails, unless stated.

### The two numbers

In the thesis's units (A_dtau = -2/pi from (2.57) with N_phi = sqrt2 pi; annulus entry -pi+2L as in (2.45)):

| entry in (2.34) | printed | found here | dilaton part | axion part |
|---|---|---|---|---|
| ten phi: `10 dU + dU''` | -pi - 10 L | **4 pi - 20 L** | 4 pi - 20 L | 0 |
| sixteen theta: `16 dV` | 16 pi | **20 pi** | 12 pi | 8 pi |

"Part" means: dtau = (axion + i dilaton)/sqrt2, and the column is what that component contributes to the coefficient of dtau.
Labels: NUMERICAL, CONDITIONAL on the thesis's own rule that the map is read off at first order in one open mode
((2.13)-(2.16), (2.26)-(2.27)).

### Set-up used

The vertices and regions are the thesis's: one picture changer (PCO) on the dilaton in the closed-open vertex, both on the
dilaton in the closed-open-open vertex, one on an axion there, walls at y = L^-2 and |x| = 1/L. I kept one side
(z = +i or -i) for each PCO and carried it consistently through bulk, wall terms and kappa^1 exchange.
All signs come from strictly anticommuting fields. The size and sign of wall terms and of kappa^1 exchange
were fixed by demanding that moving a PCO changes nothing, not by any total.

### Ten phi

Write N = -sqrt2 pi for the phi normalisation in my signs, `e(p)` for the dilaton polarisation (A.28), raw vertex operators
(no 1/sqrt2). For the full amplitudes, kappa^1 exchange included:

- dilaton(p) dilaton(k): A3 - N i(p+k) A2 = -4 sqrt2 i L (p+k) + 4 pi i [e(p)k + e(k)p].
- axion(p) dilaton(k): A3 - N i(p+k) A2 = 4 sqrt2 L p - 4 pi e(k)p. There is no term along k, so the axion has no map.
- One-point data: dilaton-phi = -2p, axion-phi = -2i p.

Dividing, both cases give the same map: f1(dilaton) = -2 sqrt2 i L + 2 pi i e(k), f1(axion) = 0.
So yes, dilaton-dilaton and dilaton-axion agree. With tr e = 2 sqrt2 the trace for dtau is 4 pi - 20 L in thesis units.
Equivalently dU = -2L and dU'' = 4 pi, with no 9 pi or 5 pi left in dU.

How the pi's cancel. Dilaton-dilaton: the wall term carries -4 sqrt2 pi i (p+k) when both PCOs are on the same side and
+4 sqrt2 pi i (p+k) when they are opposite. The bulk multiplies the two-point *vertex*, which differs from the full two-point
amplitude by -4 or +4 (raw). These cancel. Dilaton-axion: the wall term carries -+4 sqrt2 pi p and the kappa^1
exchange +-4 sqrt2 pi p, with the same side-dependent sign. These cancel too.

Checks. (a) Two dilatons by Pfaffians, axion-dilaton by a separate lattice code with explicit cocycles: same map.
(b) Every side choice agrees (three tested for two dilatons, four for axion-dilaton).
(c) Moving the phi PCO onto the dilaton changes the two-dimensional bulk integral by exactly the
one-dimensional wall integral (ratio 1 to 4e-5), which fixes the wall sign and size.

### Sixteen theta

The thesis's dilatino polarisation u_mu = gamma_mu lambda (A.32, A.34) breaks its own condition (A.31): u_mu kslash = 2 k_mu lambda, not 0.
I used the physical one, u_mu = gamma_mu lambda - k_mu l_k-slash lambda, with k-slash lambda = 0. With the unphysical one
the amplitude depends on which side of the dilatino the PCO sits (checked in a scratch run, not in the script: -2276 against -2845 at L = 40).

The combination that pairs with dtau is NSR - i RNS, which is (A.34) up to a phase. With h defined by
A3 - N_theta A2 = -N_theta A1 h, matrix acting on lambda(k), L -> infinity:

- axion part: h = pi/2 + (pi/4) l_k-slash p-slash,
- dilaton part: h = pi/2 + (pi/4) l_p-slash p-slash + (pi/4) l_k-slash p-slash,

in my signs, where A1 = +2/pi. No L dependence and no p.k dependence was seen, at four kinematic points (the script keeps two).
The term with l_k depends on the *other* state's momentum and is proportional to p. It multiplies the derivative
of dtau(p), equally for axion and dilaton, so it is a fermionic shift of phi of the form theta l_k-slash gamma^mu lambda.
It is off-diagonal in (phi, theta) and does not enter the trace at this order.
The local part has traces 8 pi (axion) and 8 pi + 4 pi (dilaton), using tr(l_p-slash p-slash) = 16.

Sign. If theta-hat = (1-h) theta, the Grassmann measure gives 1 - tr h. That is what (2.24) says; (2.31) prints the opposite sign
for the same h. In my signs the entry is -20 pi with A1 = +2/pi, so +20 pi in thesis units.

Checks. (a) Moving the gravitino-dilatino PCO from its NS side to its spin-field side: the kappa^1 exchange alone changes from
+pi/2 to -3pi/2 (NSR) and the wall term by 2 pi, so the total is unchanged. RNS is the mirror image. In the
sum NSR - i RNS the exchange cancels, so (2.61) "i pi u" is not there when sides are treated consistently.
(b) Dilaton PCO on either side: same total. (c) The theta-dilaton wall costs nothing. (d) N_theta from the bulk and
N_theta A1 from the two-point disc give A1 = 2/pi, the same value and sign as the phi sector gives.
(e) The lattice code reproduces the thesis's four-spin-field correlator (A.53).

### Relative sign of the map and the annulus

Z entries and the annulus entry flip sign together with dtau. In my signs (1/2) A_{dtau kk} P = pi - 2L, where the thesis prints -pi + 2L (2.115).
So thesis units are mine with dtau -> -dtau. That step is done above.

### Printed equations that do not hold, and how that is shown

| equation | problem | evidence |
|---|---|---|
| (2.56) | factor 2 on dU, none in the matching (2.19): dtau d dtau gives (ip+ik) once | symmetry; halves the L coefficient |
| (2.164), (2.169) | axion-dilaton wall term quoted with no pi, but exchange quoted with -2 sqrt2 pi: different sides | four side choices |
| (2.55) against (2.172) | L+pi in one, L+pi/2 in the other; neither holds, it is L alone | both engines |
| (2.58) | follows from the two lines above | as above |
| (1.47) | i 2 sqrt2/pi; (1.46) twice over sqrt2 gives 2i/pi | arithmetic, and N_theta, N_phi checks |
| (2.64) | N_theta A = -i; (2.62) has N_theta = -i pi, which would need A = 1/pi, against 2/pi in (2.57) | two-point disc |
| (2.31) | sign of 16 dV against (2.24) | Grassmann measure |
| (A.34), (2.174) | dilatino polarisation not BRST closed | side dependence |
| (2.61) | exchange i pi u | cancels between NSR and RNS |

(2.167), the vanishing dilaton-kappa^1-phi vertex, holds. So do (1.68) and the kappa^1 shift 10 -> 8 in (2.38).

### What is uncertain

1. **L does not cancel.** With the printed annulus (+2L) and ghost entry (+2L), my entries leave -16 L. The printed ones leave -6 L.
   I did not use this to adjust anything. The NS modes are consistent among themselves: each Siegel-gauge mode rescales by
   -2L and each c0 mode by +2L, which accounts for 10 phi, kappa^1 and zeta^2. A missing +16 L in the Ramond sector is
   then expected. The on-shell theta map has none. My guess (CONJECTURE, not computed) is the tower of Ramond ghost zero modes, gamma_0^n on the
   theta vertex, which the thesis never mentions. If that tower matters, it could also carry a constant, and then no total built from the thesis's list of diagrams is safe.
2. I did not recompute the annulus or zeta^2 entries, apart from the sign and form of (2.114)-(2.115). The thesis prints two values for the
   ghost amplitude, -2 pi - 2L (2.49) and -pi - 2L (2.155).
3. Reading the l_k-slash p-slash term as a shift of phi rather than part of the theta trace is an interpretation. What supports it: same coefficient
   for axion and dilaton, and no dependence on l_p. Averaging it over anything would change 20 pi.
4. Large-L limit only. Terms falling as 1/L were extrapolated away.
5. No specialist has checked this.

## Comparison with PURE-SINGLE-MARK.md (added after the results above were written)

Everything above this line was finished before I opened that file, and nothing in it has been changed since, apart from the run time, the number of checks and the two
sentences about a_0 and A_1^2/A_2.

**Both numbers agree exactly:** 4 pi - 20 L for the ten phi and 20 pi for the sixteen theta.

| item | that file | here | verdict |
|---|---|---|---|
| phi map | 1 + 2L dtau - sqrt2 pi e, same for both pairs | the same, axion map 0 | agree |
| theta, dilaton | -1 + (1/4) p l_p (slashed) | -1/2 - (1/4) l_p p, in units -pi of my h | identical, since p l + l p = 2 |
| theta, axion | -1/2 | -1/2 | agree |
| extra l_k term | dropped, equal for both | same reading, as a shift of phi | agree, and the same assumption |
| one PCO side or the average | average for the axion vertex | one fixed side | same answer |
| (2.56), (2.169), (A.34) | faulty | faulty, same reasons | agree |

Independence: different code (Pfaffians and a lattice with cocycles here), and signs fixed here by bulk-against-wall checks. The shared inputs are the thesis's vertices, the
first-order rule for reading off the map, and the l_k reading. If one of those is wrong, both files are wrong.

**The Ramond piece.** I found, without a total, that L fails to cancel by -16 L and that the gap must lie in the Ramond sector of the thesis's list.
That file has +16 L there, from a picture-changer seam on the Ramond annulus. This supports its coefficient of L but not its constant -8 pi.
My guess about where the gap sits (gamma_0 tower) is different from the seam and has not been tested. Treat the seam as the better candidate.

**Not checked by me:** the seam constant -8 pi, and the value 2L for Y (printed 2 pi + 2L). The sum 15 pi therefore rests on those two as well.
