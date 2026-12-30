# t3: does the probe M5 on S_1 source the U(2) singlet of the unstable octet?

**Answer: yes, at order one in units of delta.** Labels: PROVED (derived here, no independent referee), NUMERICAL (double precision), CONJECTURE.
Scripts: `source.py`, `checks.py`, `amp.py` (outputs `*.out`); `flag.py`, `kk.py` are unmodified copies of the audit's `a2-flag.py`, `b1/kk.py`. All three run in well under a minute.

## 1. Source formula (PROVED)
Units: x = rho/L, k = 1/L, kappa^2 = l5^3, sigma = T Vol(S_1) in 5D Einstein frame, N = |n2|. [.] = outside - inside.

*Mode.* X(g) = Phi(x) tau.rho(g^-1)Lambda, tau = (phi, h_mn, c_mnp), with g_AdS -> (1+2 phi) g_AdS and phi = -tr h/6. Lambda = Qhat = T_8, the unit vector commuting with su(2)_1 = {T1,T2,T7}. S_1 = SU(2)_1/U(1) passes through the origin, so rho(g^-1)Qhat = Qhat on it and every density is constant.

*Tension.* delta sqrt(g) / sqrt(g) = t/Vol = 4 phi + (h_11 + h_22)/2.

*Charge.* The vol5 part of delta(*F4) is omega_2 = (5 phi + tr h/2) *G - *(h.G) + *dc. dF7 = 0 with box Phi = m^2 Phi gives d omega_2 = -/+ m^2 *c, hence delta C6 = m^-2 *5 dPhi ^ omega_2. The CS term cannot contribute: F7 pulled back needs five AdS legs. With w = int_{S_1} omega_2 and W0 = int_{S_1} *G > 0 (rho_S1 = L W0/(4 Vol)),

    S_src = -T int d^4y e^{4kx} [ t Phi - (w/m^2) d_n Phi ].

This is D1's formula; its form, its relative sign and D1's component expression for omega_2 are correct. Here d_n points outward and w has the orientation in which W0 > 0.

*Canonical field.* chi = Phi/sqrt(2 dim), S = kappa^-2 int [-(dchi)^2/2 - m^2 chi^2/2]; dim = 8 is from averaging over SU(3), dim = 1 for singlets. Then

    [chi'] = s = kappa^2 sigma (t/Vol) sqrt(2 dim),    [chi] = j = kappa^2 sigma (w/Vol) sqrt(2 dim)/m^2.

Couplings to an on-shell mode are enough: by the Green identity they fix the jumps of that mode, and contact terms from the constraints do not propagate.

*Gauge invariance.*
- Internal diffeo xi^m(x,y): changes t by a total divergence (S_1 is totally geodesic), and delta C6 by i_xi(*G), which has 5 AdS legs and vanishes on the wall. 2-form: omega_2 changes by nothing.
- Radial diffeo xi^rho(y): t-part 4k Vol xi, charge part W0 xi. They cancel exactly when rho_S1 = 1, the wall's own force balance.

## 2. Numbers (NUMERICAL)
| | p1 | p2 |
|---|---|---|
| m^2L^2 ; nu | -5.955153608 ; 1.398268 | -6.773587888 ; 1.665409 |
| dln(alpha_1^2, alpha_2^2, alpha_3^2) on S_1 per unit chi | 1.1799, -1.1676, 0.1261 | 1.2621, -1.1785, 0.0144 |
| dln g_AdS on S_1 per unit chi | -0.0922 | -0.0653 |
| c_mnp on S_1 per unit chi (orthonormal frame, R=1; psi~ = -136+145-235-246), horizontal gauge | 0.01554 psi~ | 0.29976 psi~ |
| (1/sigma) dsigma/dchi | **0.995456** | **1.131495** |
| charge coefficient w sqrt16/(4k Vol) | **1.053972** | **1.202395** |
| kappa^2 sigma L | 2.889946/N | 2.352159/N |
| s = [chi'] (units 1/L) | 2.8768/N | 2.6615/N |
| j = [chi] | -2.0459/N | -1.6701/N |

The table gives the eigenvector where g is on S_1, along Qhat; off S_1 the same tau also has T_7 and root components (`source.py: Src.fields`). There h is block diagonal. The overall sign of chi is a convention; the ratio s:j is not.
These are as large as the singlet couplings (s/sigma up to 1.45 at p1, 1.22 at p2).
So both t and w are nonzero, and they do not cancel (section 3).

## 3. Static amplitude at the wall
Flat wall (rho_S1 = 1). Off the wall chi = e^{-2x}(oscillation of frequency nu), so chi_+ - chi_- is one definite solution with envelope

    C = sqrt( j^2 + ((s+2j)/nu)^2 ) = |s + (2+i nu) j|/nu :     **C = 2.2228/N (p1),  1.7192/N (p2).**

This does not depend on boundary conditions. Consequences:
- (PROVED given s, j) At least one side has envelope >= C/2 = **1.111/N (p1), 0.860/N (p2)** for *any* inner and outer condition.
- With inner phase Psi and outer phase Theta (chi_- ~ e^{-2x} sin(nu x+Psi), chi_+ ~ e^{-2x} sin(nu x+Theta), x from the wall):
  A_- = C sin(Theta-beta)/sin(Psi-Theta), tan beta = nu j/(s+2j). A regular centre at distance x_w gives Psi = nu x_w - arctan nu. Theta is **not fixed by anything in the paper** (it needs the cut-off brane condition).
  A_- vanishes only at Theta = beta, one fine-tuned outer phase; it diverges at Theta = Psi, a zero mode.
- Two illustrative choices, neither unique: continuing the Delta formula (falloffs e^{-(2+i nu)x} outside, e^{(-2+i nu)x} inside) gives |chi_-| = |chi_+| = C/2 exactly. A grid of real phases gives N A_- of median about 2.4 (p1), 1.8 (p2).
- In metric terms C/2 is dln alpha_1^2 = 1.31/N (p1), 1.08/N (p2) on S_1.

BPS comparison: C is the continuation of |s-t_D5|/nu, which is zero for a no-force (D3-like) mode. It is not zero here.

*Interior.* The regular SO(4,1)-invariant solution has centre value A_- nu sqrt(1+nu^2)/(3 H^2 L^2). For A_- = C/2:
- quoted model (N = 1.08e31, HL = 2.5e-31): 1.3e30 (p1), 1.4e30 (p2); chi reaches 1 about 36 AdS lengths in from the wall (x_w = 71).
- if eps_true = 0.17/N (smeared back-reaction, untuned fluxes): about 2.6-2.7.
Either way linear theory about the vacuum fails before the centre.

## 4. Checks
1. *Singlets.* The same code in the trivial representation reproduces all 8 masses and all s_i/sigma, t_i/sigma of `d5-pert.py` to every printed digit (up to each mode's overall sign), so the relative sign and size of tension and charge terms are confirmed against dV/dn. rho_S1 = 1.000000000000 at p1, p2, equal to the paper's L R^2 f1/(4 alpha_1^2). kappa^2 sigma L was recomputed from the paper's flux formula and matches.
2. *Gauge.* Adding a random combination of all internal diffeos and 2-form gauge shifts (size 10-30 against an O(1) mode) changes t, w by < 1e-13.
3. *Second eigenvector.* The audit's B1 code (field equations, not action; different su(3) basis and flux convention) gives the same s, w to 14 digits.
4. *Bianchi.* d omega_2 = -m^2 *c for each of the 15 octets, residual < 2e-13.
5. *Independent route to the charge term.* dF4 = Q delta(S_1) makes c jump by c_PD, with d c_PD = the 8-part of the Poincare dual of S_1. The overlap of (0,0,c_PD) with each mode equals w/m^2 for all 15 modes to 6e-16. Summed over modes the metric part of the jump is pure gauge.
   A side guess of mine, that sum w^2/m^2 = |PD|^2, was wrong (1.71 against 1): the phi = -tr h/6 representative also contains a brane-bending jump. The correct statement -W(J,J) = |PD|^2 = 1 holds.
6. *Triplet 3_0.* Not sourced. PROVED by Schur: S_1 is an SU(2)_1 orbit, so the average of a triplet over it is zero. NUMERICAL: averages of both densities for T1, T2, T7 vanish to 1e-12, though the local T7 densities do not (-0.141, -1.520 at p1). The doublets vanish likewise.
7. Three of the 15 octets have t = w = 0. They match the 3-dimensional sector even under the audit's charge conjugation. The unstable octet is not among them.

## 5. What follows, and what does not
- (PROVED given probe action and existence of the mode; coefficients NUMERICAL) The wall displaces the unstable field at first order in 1/N. Vacuum on both sides does not solve the first-order equations in this channel.
- An SO(4,1)-invariant bubble with regular centre therefore cannot have the exact vacuum inside, except at the single outer phase Theta = beta. With an order-one amplitude the deviation is nonlinear near the centre. We have not shown that no nonlinear regular solution exists, only that the product-vacuum interior is not an approximation to it. The same solution is the regular one on the Euclidean ball, so the instanton's core has the same problem.
- Growth is not seeded only by quantum fluctuations. If the interior starts in vacuum at nucleation, the homogeneous part is minus the particular solution, so it is O(1/N); generic data overlap the growing modes. The vacuum fluctuation is parametrically (kappa^2/L^3)^{1/2} ~ N^{-3/2}, so the classical source is larger by N^{1/2} (scaling only). CONJECTURE for the actual nucleated state, which nobody has computed.
- Timescale illustration, worst case of a perfectly reflecting (Dirichlet) wall and a flat interior: gamma L = 0.183 (p1), 0.290 (p2), so 1/N grows to 1 in about 390 or 246 L/c for N ~ 1e31, versus a Hubble time ~ 4e30 L/c.
- The 3_0 channel remains unsourced, so its linear stability question is unchanged; but it lives on a background that the 1_0 channel has moved.
- Not shown: the end point of the growth, or anything fixed by the missing outer condition.

## 6. Limits
Probe M5; corrections relative O(1/N). One KK mode at a time: each mode's wall amplitude is finite, but the sum over KK levels near S_1 is singular as usual. Vacuum difference between the two sides and wall bending enter this channel at the next order. p1, p2 are the limiting points; the paper's quantised vacua differ from them by O(1/N) or less. No interval arithmetic.
