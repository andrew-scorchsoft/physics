# Adjoint scalars of AdS5 x SU(3)/U(1)^2 from a reduced quadratic action (blind derivation a2)

Answer: 15 physical real scalar multiplets in the 8, kinetic form positive definite, all m^2 real, and at every
solution evaluated exactly one of them lies below the BF bound m^2L^2=-4. No repository file, sibling folder or web
search was used and no answer was seen by accident.

Conventions: L11 = sqrt(-g)(R - 1/2|F|^2), so R_MN = 1/2 i_M F.i_N F - 1/6 g|F|^2 (as dark.tex). R5hat=-20/L^2.
The shape convention that solves Sigma=0 is **alpha_a^2 = R^2/s_a** (eq. "par"). The words above it, s_a=alpha_a^2/alpha_3^2,
are the inverse and are wrong (Sigma=-2.5e5 at p1 with that reading).

## 1. Reduced action (PROVED; any compact M6 with purely internal harmonic flux)
Fields: ds^2 = e^{2phi(x,y)} g5 + g_mn(x,y)(dy+A)(dy+A), internal c_mnp, A_mu^m = d_mu B^m, c_{mu np} = d_mu beta_np.
* Chern-Simons does not contribute: it needs F^{(p,2)}, p>=2, which vanishes when A, beta are pure gradients.
* Up to total derivatives, L = Kin + W, with D g = d_mu(h - L_B g), D c = d_mu(c - i_B G - d beta):
    Kin = 12(d phi)^2 + 4 d phi.tr Dg + 1/4[(tr Dg)^2 - tr(Dg)^2] - 1/2|Dc|^2      (12 = wrong sign conformal factor)
    W   = Int sqrt g6 { e^{5phi}[R6 + 20(d_m phi)^2 - 1/2|G+dc|^2] + e^{3phi} R5hat }
* W2 is diffeo + 2-form invariant because the background is stationary, so everything depends on
  ht = h - L_B g, ct = c - i_B G - d beta. (No gauge has been chosen for h or c.)
* Constraints. chi in h_{mu nu} = 2 nabla nabla chi: traceless (mu nu) Einstein eq gives E1: 6 phi + tr ht = 0.
  B, beta (as genuine vectors, not just their divergences; a scalar ansatz inserted blindly loses this) give
  E_m, E_np: ht,ct orthogonal to all (L_xi g, i_xi G + d lambda) in Kin.
* E1 is also the stationarity condition of Kin in phi. Inserting phi=-t/6, t=tr h:
    **L2 = -1/2 [ 1/2|d h|^2 + 1/6 (d t)^2 + |d c|^2 ] + W2(phi=-t/6,h,c)**
  (12/36 - 4/6 + 1/4 = -1/12.) The conformal factor's wrong sign is gone and the form is POSITIVE DEFINITE on all (h,c).
  Physical space = quotient by gauge orbits, with the quotient (submersion) metric, hence positive definite.
* The leftover equation E2 (trace, phi equation) holds identically on the horizontal space. Checked by hand from
  horizontality w.r.t. grad zeta, Ric eq and dG=d*G=0, and numerically (residual <1e-12).
* So delta S_eff = E_q with phi,B,beta solved: masses are eigenvalues of (M,K), M symmetric, K>0. **m^2 is real.**
This is why the constraint solution may be put back in the action: E_phi=0 and E_B=E_beta=0 there.

Killing vectors: L_xi g=0 and i_xi G = d lambda (it is exact), so that B direction drops out of the action, no scalar is eaten,
and the 5d SU(3) gauge field is massless.

## 2. Finite matrices
Equivariant maps T^2 -> tensor(x)8, e_i -> rho(T_i)/alpha_i. Multiplicities of the 8:
functions 2, vectors 6, h_mn 12, c_mnp 16, 2-forms 12.
Gauge rank = 13 = (6-1 Killing) + (12-4 closed). **Physical = 12+16-13 = 15** (all points; also with coincident
alphas or a zero flux component). Code: code/flag.py. Two eliminations are coded: (i) horizontal projection;
(ii) a random algebraic slice for (h,c) with phi,B,beta kept explicit and solved from E1,E_m,E_np. They agree to 1e-11 or better.

## 3. Results (NUMERICAL, double precision; m^2L^2; each entry is an octet)
| point (s1,s2) | m^2L^2, 15 values |
|---|---|
| KE (2,2), L^2=R^2/2 | **-4.467375879**, -2.978250586, 0, 1.021749414, 2.510874707, 16, 20, 25.489125293, 32, 32, 40, 42.978250586, 46.978250586, 56, 64.467375879 |
| (4,4), L^2=R^2/3 | **-5.956501172**, 5.021749414(x2), 16(x2), 24(x3), 40(x3), 50.978250586(x2), 72, 85.956501172 |
| p1 (2.87736498483033, 6.65331412229072) | **-5.955153608**, 5.253310709, 5.714978681, 13.828381814, 14.837587035, 17.680076836, 24.401381747, 26.931339289, 36.689512822, 38.478853975, 41.009557918, 57.468540044, 57.615919462, 67.810805121, 105.734611921 |
| p2 (3.55091105356851, 6.34567957803825) | **-6.773587888**, 10.285602325, 14.322709705, 20.932588036, 25.846721722, 26.158188708, 33.083078031, 40.704363193, 41.341078316, 42.700461280, 48.675621514, 53.925740121, 58.603538130, 62.388569792, 99.843808688 |
| quantised n1=16841,n2=21160: (2.87736497922252, 6.65331415346771) | **-5.955153608084**, 5.253310712, 5.714978692, 13.828381763, ... (logs/points.log) |
| triangle (3, 1.45400870612374) | **-4.453694965**, -2.900373780, -1.045782980, 1.097090770, 4.297544230, 14.59108293, ... |
| boomerang (7, 2.81934453446534) | **-5.963050221**, 5.284399250, 5.836220940, 13.22749566, ... |
| triangle, f2=0: (1, 5.78388218141501) | **-4.859785190**, -2.594604060, ... |
| boomerang, f2=0: (2.43847795304501, 12.7905422216427) | **-6.924004380**, 3.210192610, ... |
| boomerang, f1+f2=0: s1=s2=4.62710574513201 | **-6.907416420**, 12.73454318, ... |
Closed forms (identified to 12 digits): KE 30-6sqrt33 (see sec. 4, proved there); (4,4) 40-8sqrt33.
Horizontal K eigenvalues lie in [0.5, about 1.30]. All 15 positive.
Scan (code/scan.py, about 130 samples on each half component): exactly one octet below BF at every sample.
Triangle: lowest between -4.8598 and -4.452758122 (max at s=(3.201651,1.398617)). Boomerang: between about -6.933 and about -5.9479.
"Unstable on the whole curve" is NUMERICAL (dense sampling), not proved.
The three S3 images are equivalent (checked on one point).

## 4. Kaehler-Einstein point via Martin-Reall
Their conventions: R_mn=2c^2 g, l^2=2/c^2, F=cJ^J, same action normalisation. Criterion (Introduction, unnumbered display; and
eq. "instability" in subsec. "(1,1)-form perturbations"): unstable iff a primitive transverse (1,1)-eigenform has
2c^2 < lambda_(1,1) < 6c^2 (open interval), from m_-^2 = lambda+2c^2-sqrt(16c^2 lambda+4c^4) < -2c^2. BF is -2c^2.
Their Table 1 has "?" for SU(3)/T.
* Exact rational computation in the 8 (code/ke_exact.py): four such forms, charpoly (x-12)(x-8)(x^2-18x+48), x=lambda/c^2.
  **lambda = (9-sqrt33)c^2 = 3.2554373534620 c^2 is inside the window.** PROVED by exact computer algebra, given their reduction.
  m_-^2L^2 = 30-6sqrt33 = -4.4673758792281719591. The singlet Y has lambda=6c^2: exactly BF.
* Full comparison (code/martin_reall.py). lambda_0=4,6; lambda_1=8 (x2 real); no (2,0),(2,1),(3,0), AH tensors.
  Their printed table gives 18 values. Mine gives 15, and all 15 agree to 3e-14. The extra three (0, 8, 8) are not physical, see sec. 6.

## 5. Flux quantisation
n1,n2 integers => n1/n2=n12(s). At p1,p2 I get n12=0.7958884694942707562, -0.8918514440810215967. PROVED (exact, code/n12field.py):
both are roots of one irreducible degree-8 polynomial, so p1,p2 are excluded, as the paper says. Rational points of n12 are dense along the
curve, and each ratio n1/n2 in the range gives a one-parameter tower (n1,n2)->N(n1,n2); m^2L^2 does not depend on N.
D13,D23 generate H_4. Flag manifolds are stably parallelisable (KNOWN), so there is no half-integral flux shift.
For 16841/21160: s-s(p1)=(-5.6e-9,3.1e-8), rho_S1-1=1.23e-9>0, |n12(p1)-n1/n2|=6.9e-10 (not <1e-10 as the text's inequality says; harmless).

## 6. Mistakes found in the sources
1. dark.tex: s_a stated both ways (above).
2. dark.tex: first and last coefficients of P(s2) have the wrong sign. Correct: +2584(1+s^8)-19752s(1+s^6)+8689s^2(1+s^4)-459612s^3(1+s^2)+3496182s^4.
   As printed it has no root near 6.
3. dark.tex: footnote to eq. "KE" puts (2,2) and images on the boomerangs. Tracing Sigma=0 puts them on the curved triangle;
   the upper-right boomerang holds (4,4), 4.6271, p1, p2 (code/comps.py). NUMERICAL.
4. dark.tex, "Comments on perturbative stability": the 3-field potential keeps G harmonic as the metric varies. That is the singlet axion
   c = a(x) psi-tilde eliminated *statically*, but it is dynamical and mixes with the metric. True singlets number 4. Their Hessian equals the
   Schur complement of mine (reproduced to all digits). KE: theirs (-12, 8, 24), true (-4, 8, 24, 36). p1: theirs (1.95863, 14.34914, 31.54515),
   true (1.94719, 8.27053, 25.29535, 55.37221). Zero-mass loci are unaffected; other singlet masses and BF statements are.
5. Martin-Reall: sec. s-1f formula has (lambda_1+2c^2) unsquared, and eta_6 = 6J^3 should be J^3/6 (misprints).
6. Martin-Reall: missing restrictions. The harmonic nabla^+_(m nabla^+_n) Y vanishes at lambda=4c^2, and nabla^+_(m Y_n) vanishes at lambda_1=8c^2,
   so eqs 00eq3, 01eq3 do not arise there and there is one more gauge freedom. The massless scalar they attach to each Killing vector, and the
   4c^2 modes at lambda_1=8c^2, are pure gauge or absent. No effect on their stability criterion.

## 7. Checked / not checked / doubts
Checked: Jacobi, d^2=0, background Einstein eqs, symmetry of W, W(gauge,.)=0, E2=0, two eliminations, S3 image, Martin-Reall 15/15,
singlets against the dark.tex potential and field metric at KE, (4,4), p1, p2, quantised point, (7,2.819).
Not checked: other SU(3) irreps (1 and 8 only), vector/2-form sectors away from KE, interval-arithmetic bounds, back-reaction or bubble walls, higher derivatives.
Bug found and fixed on the way: an index slip in one Ricci term of W made W asymmetric off the KE point (caught by the symmetry test).
"Different gauge": sec. 1 fixes no gauge; the horizontal condition is nabla^m h_mn + 1/3 d_n t - G_n.c = 0 (sign convention-dependent), d*c=0,
which is neither transverse nor de Donder for h (it is coclosed for c), so elimination (ii) with a random algebraic slice was added.

## Rerun
cd code; python3 flag.py | martin_reall.py | ke_exact.py | points.py | special.py | ppoly.py | n12field.py | comps.py | scan.py triangle|boomerang
