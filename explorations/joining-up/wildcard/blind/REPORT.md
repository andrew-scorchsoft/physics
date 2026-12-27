# R^4 coefficient, supersymmetry and unitarity in D = 10 (IIB) and D = 9

Status labels: PROVED (argument written here, not checked by anyone else), KNOWN (published), NUMERICAL,
ASSUMES (physics input). Code: `checks.py`, output `checks.out`. Papers opened are listed at the end.

## 0. Conventions
Four-graviton amplitude = (R^4 factor) x 8 pi G [1/(stu) + alpha l_P^6 + ...], E = 64 alpha, Lambda = E^(-1/6).
Kinetic term R - (d tau)^2/(2 tau_2^2) = 2[R/2 - (d phi)^2/2], so canonical distance = (hyperbolic distance)/sqrt2.
Hyperbolic metric has curvature -1, Delta = y^2(d_x^2+d_y^2), P(z,xi) = Poisson kernel, |grad log P| = 1.
D = 9: inverse metric on M is (7/4)(nu d_nu)^2 + hyperbolic, same factor sqrt2.
On M with orbifold points everything is done with Gamma-invariant functions on the cover.

## (a) The inputs
**Supersymmetry.**
- D = 10: (Delta - 3/4)E = 0. KNOWN: Green-Sethi hep-th/9808061; amplitude derivation Wang-Yin 1502.03810. Local, no duality used.
- D = 9: L E = (6/7)E with L = Delta + (7/4)(nu d_nu)^2 + (1/2) nu d_nu (Green-Russo-Vanhove 1001.2535 eqs 6.2, H.9, H.13).
  L is NOT the Laplace-Beltrami operator of the scalar metric: it has a drift term (also noted in 2506.03253, footnote 22).
  GRV state (6.2) without a general proof. Wang-Yin 1505.05861 eq 5.40-5.42 get more from supersymmetry: three equations,
  whose solution is E = nu^(-3/7) f(tau) + B nu^(4/7), (Delta-3/4) f = 0, B constant.
  Caveat: the form of the three equations is from supersymmetry, but they fix the five numbers by matching string tree and one loop.
  Below, "L only" and "full" say which version is used.
- General D: eigenvalue 3(11-D)(D-8)/(D-2), plus source 6 pi at D = 8.

**Unitarity.** alpha = (2/(pi l^6)) int_0^inf (ds/s) Im A(s,0), so alpha >= 0. KNOWN: 2102.02847 app. C, 2212.00151, 2612.37743 eq 11.
- Maximal supersymmetry strips s^4, so only T/s^4 -> 0 is needed (T/s^2 -> 0 is expected). Unitarity of T is that of the supermultiplet.
- The graviton pole drops out: residues of 1/(s . stu) at s = 0 and s = -t are -+1/t^2 and cancel before t -> 0.
- Loops: the one-loop term scales as s^((D-8)/2) relative to alpha, and Im A ~ s^((D-8)/2), so the integral converges at s = 0
  iff D > 8. In D = 10 the loop is s log s + perms, with no scale ambiguity as s+t+u = 0. In D = 9 it is s^(1/2). So alpha is
  separately defined. The forward limit exists because the graviton-exchange cross-section int db b^(5-D) converges iff D > 6.
- Strict: E > 0 at every point, since Im A(s,0) contains the non-zero elastic term.
- ASSUMES: analyticity, Regge boundedness and crossing of the exact 2->2 amplitude, at every point of M.
- Non-perturbative numerics: alpha >= 0.114(3) (D=10), 0.2123(11) (D=9) in 2612.37743 (earlier 0.124, 0.223).
  These are extrapolated primal bounds, not rigorous. Called (B) below: E >= E_0 > 0 on M.

## Lemma 1 (representation) PROVED from standard theory
D = 10: positive solutions on H^2 are exactly E = int P(z,xi)^(3/2) dmu(xi), mu a positive finite measure, unique (Helgason/Karpelevich/Martin; s=3/2 is
the root >= 1/2 of s(s-1)=3/4). Gamma-invariance <=> mu is a Gamma-conformal density of dimension 3/2.
D = 9, L only: nu^(1/7)E is an eigenfunction (25/28) of the true Laplacian on the symmetric space R x H^2, so
E = int nu^k P^s dmu(k,s,xi), s >= 1/2, on the arc (7/4)k^2 + k/2 + s(s-1) = 6/7, i.e. a = (sqrt7/2)k obeys
(a + 1/(2 sqrt7))^2 + (s-1/2)^2 = 8/7. Centre at distance sqrt(2/7) from the origin, radius 2 sqrt(2/7).

## Theorem 1 (upper slope) PROVED
For every Gamma, at every point of M: |grad log Lambda| <= 1/sqrt(D-2) in canonical distance, D = 10 and 9 (L only is enough).
Hence |log Lambda(p)/Lambda(q)| <= dist(p,q)/sqrt(D-2): Lambda cannot vanish at finite distance.
Proof. grad log E is a mu-weighted average of grad log(nu^k P^s), of squared length (7/4)k^2 + s^2 (just 9/4 in D=10).
On the arc this is at most (|centre|+radius)^2 = 18/7, reached only at (k,s) = (-3/7, 3/2). Then sqrt2/6 x 3/2 = 1/sqrt8 and
sqrt2/6 x 3 sqrt(2/7) = 1/sqrt7. QED
Sharp: E = P^(3/2) (nu^(-3/7)P^(3/2)) has equality everywhere. In D = 10 equality at one point forces mu to be one atom, so
Gamma is trivial or parabolic cyclic (or an elementary group fixing it with |gamma'|=1). For every finite-area M it is strict, and approached at cusps.
If the plain Laplacian had been used in D = 9 the number would be wrong: the drift matters.

## Theorem 2 (guaranteed decrease) PROVED
D = 10, any Gamma, from EVERY point p and every r >= 0 (canonical):
  min_{dist<=r} Lambda <= Lambda(p) [P_{1/2}(cosh sqrt2 r)]^(-1/6) <= (pi/2)^(1/6) Lambda(p) exp(-r/sqrt72).
Proof. The mean of E over a hyperbolic circle of radius R is E(p) P_{1/2}(cosh R), and
P_{1/2}(cosh R) = (1/pi) int_0^pi (cosh R + sinh R cos t)^(1/2) dt >= (1/pi) e^(R/2) int cos(t/2) dt = (2/pi)e^(R/2). QED
Also, from every p there is one geodesic ray leaving every compact set with liminf(-log Lambda)/r >= 1/sqrt72:
some xi has mu(B_eps(xi)) >= c eps for all small eps (differentiate mu against Lebesgue), and E(z_R) >= c' e^(3R/2) mu(B_{e^-R}).
Sharp: Gamma trivial, mu uniform, E = P_{1/2}(cosh d(p,.)).
1/sqrt72 = 1/sqrt((D-1)(D-2)) at D = 10: exactly the lower bound proposed for the species scale (2306.16450).
There is NO pointwise lower bound on |grad log Lambda|: it vanishes at critical points (tau = i, e^(i pi/3) in IIB).

D = 9 (rate; prefactor polynomial in r):
- L only: 1/(3 sqrt7) = 0.1260, the nearest point of the shifted arc (a, s-1) to the origin, at k = 1/7, s = 3/2. Sharp, and BELOW 1/sqrt56 = 0.1336.
  Proof: average over directions of the circle of velocities; each term gives >= c r^(-m) exp(r|(a,(s-1)_+)|), minimised on the arc.
- Full equations: sqrt(2/63) = 0.1782 (both terms give (a^2+(s-1)^2) = 4/7), sharp, equal to the known rate for 11-dim M-theory decompactification, above 1/sqrt56.
- L only but Gamma\H^2 finite area: also sqrt(2/63), as a limiting rate along a suitable ray from every point (prefactor depends on the point), since only s >= 1 can occur and s > 1 terms are cusp atoms.

## Theorem 3 (global shape of M) PROVED
Let E > 0 solve the D = 10 equation on M = Gamma\H^2.
1. M is not compact (integrate Delta E = (3/4)E). Stronger: sup E = infinity, so inf Lambda = 0, on every M (Theorem 2).
2. E has no local maximum, Lambda no local minimum, since Delta E > 0. Lambda -> 0 happens only at infinite distance (Theorem 1).
3. Finite area is NOT implied. M = H^2 with E = c P_{1/2}(cosh d) satisfies everything, including (B). Nor is infinite area.
4. If M has finite area with cusps 1..k, then E = sum c_i E_i(z,3/2), c_i >= 0, not all zero. At a cusp with c_i > 0,
   Lambda ~ y^(-1/4), rate exactly 1/sqrt(D-2). At a cusp with c_i = 0, E ~ b_i y^(-1/2) -> 0 with b_i > 0, and Lambda GROWS at rate 1/sqrt72.
5. If M has infinite area and Gamma is finitely generated (more generally Gamma of convergence type), then along almost every escaping geodesic
   -log Lambda <= r/sqrt72 + O(1). So if Lambda falls strictly faster than 1/sqrt((D-1)(D-2)) along every infinite-distance geodesic,
   M is parabolic (carries no Green function), and for finitely generated Gamma it has finite area.
Proof of 4. Theorem 1 gives E <= C y^(3/2) in each cusp, so no Fourier mode can grow like e^(2 pi n y): positivity supplies moderate growth.
The zero mode is c_i y^(3/2) + b_i y^(-1/2), c_i >= 0. Then u = E - sum c_i E_i is O(y^(-1/2)), so in L^2 with its gradient, and int|grad u|^2 = -(3/4) int u^2, so u = 0. b_i is a sum of positive terms. QED
Proof of 5. In a funnel (or by Hopf-Tsuji-Sullivan for convergence type) almost every xi is an escaping direction, and mu has finite upper density with
respect to Lebesgue at almost every xi. Then E(z_R) <= C e^(3R/2) sum_j 2^(-3j) mu(B_{2^j e^-R}) <= C' e^(R/2). QED

With one cusp the loss in Theorem 2 disappears: for SL(2,Z), from every point Lambda(r) <= 1.29 Lambda(p) e^(-r/sqrt8)
(constant = [sup_F E/(2 zeta(3) y^(3/2))]^(1/6), sup = 4.59, NUMERICAL, at e^(i pi/3)).

D = 9: M contains R so is never compact. With L only, Gamma\H^2 may be compact (E = B nu^(4/7) + C nu^(-6/7)). With the full equations and Gamma\H^2
compact, f = 0 and E = B nu^(4/7), which -> 0 as nu -> 0. So (B) + full equations => Gamma\H^2 is non-compact, B > 0, f > 0.

## (c) Uniqueness
PROVED. For finitely generated Gamma in D = 10, the cone of allowed E has dimension = number of cusps if area is finite, infinite otherwise
(any measure on a funnel arc, spread by Gamma, converges because 3/2 > 1 >= critical exponent). So E is unique up to a constant iff M has finite area and
exactly one cusp. No growth, weak-coupling or string-perturbation assumption is needed: Green-Sethi assumed a power law at the cusp; positivity replaces it.
It is needed in some form: there are SL(2,Z)-invariant solutions growing like e^(2 pi y), and adding any multiple makes E negative at large y (checked).
- Weakest extra assumption found: "finite area with one cusp", e.g. Gamma = PSL(2,Z). With k cusps, one needs k-1 ratios c_i/c_j, or a symmetry permuting the cusps transitively.
- Infinitely generated Gamma: not settled here.
- Constant: (B) gives c/c_IIB >= 0.114/0.1389 = 0.82 for PSL(2,Z). There is no upper limit from these inputs.
- D = 9, full equations, one cusp: E = A nu^(-3/7)E_{3/2} + B nu^(4/7). A/B is absorbed by shifting log nu, so E is unique up to a constant and that field shift. L only: infinitely many.

## (d) Can E approach zero?
PROVED. E > 0 pointwise. On finite area, inf E = 0 iff some c_i = 0 (example: Gamma_0(2), Eisenstein series of one cusp: E sqrt(Y) -> 0.82 at the other cusp).
In general E -> 0 along the ray to xi iff mu(B_eps(xi)) = o(eps^(3/2)), at most at rate e^(-R/2) on finite area and e^(-3R/2) in general (E = P^(3/2) seen from the far side).
Two inputs with the sign alone therefore allow it, but only at infinite distance. It would need Lambda >> M_Planck and Im A(s,0) -> 0 at every energy, i.e. gravitational
scattering switching off at fixed G. (B) forbids it (NUMERICAL evidence, no proof here), and then every c_i > 0: Lambda -> 0 at EVERY cusp, at exactly 1/sqrt(D-2).
In D = 9 (full equations), (B) forces A f > 0 at all cusps and B > 0.

## (e) Comparison and what is published
- Upper bound 1/sqrt(D-2): proposed in 2303.13580 / 2310.07213, checked there numerically for IIB. 2506.03253 derives it from the Laplace equation for single exponentials
  (constant terms, asymptotic region), including the D = 9 circle: that circle and its numbers are KNOWN. For E_{3/2} of SL(2,Z), |grad E| <= (3/2)E is used in 2612.11903 (credited there to 2510.19927).
  Added here: every Gamma, every point, no string input, as positivity makes E an average of exponentials.
- Lower bound 1/sqrt((D-1)(D-2)) (2306.16450): derived in D = 10 as a "some direction" statement, not for every direction. D = 9 needs the full equations.
- Distance conjecture: we get Lambda -> 0 exponentially, not a tower. Link (ASSUMES weak coupling below M): 0 <= g_0 <= 3.000 x 8 pi G/M^6 (2102.08951 eq 3.42, D = 10),
  so the first state beyond supergravity has M <= (3/alpha)^(1/6)/l_P: it becomes exponentially light wherever E -> infinity. An infinite tower is not shown.
- Finite volume: 2412.03640 argues compactifiability (volume growth at most Euclidean) from finiteness of compactified amplitudes. It does not follow from our two inputs. Item 3.5 is a different route, via strict decay.
- Maths ingredients (positive eigenfunctions, conformal densities, Eisenstein cone) are classical (Sullivan, Patterson).
- We found no paper that combines positivity with the eigenvalue equation in this way. Searched arXiv/web 27 Dec 2026, about ten queries, plus the papers below; not a full search.

## (f) Other cases
- D = 8: first obstruction is the infrared one. int ds/s Im A diverges logarithmically, E runs and is defined only up to a constant, so its sign means nothing.
  Result, needing no positivity: Delta E = 6 pi, so M is not compact. The slope bound also weakens: even if E > 0, equation alone gives 5/18 > 1/6 for the square (5/18 is in 2506.03253).
- D <= 7: eigenvalue negative and the loop dominates R^4, so no sign rule. The sign rule must in fact FAIL. PROVED: if Delta E = -c E, c > 0, E not identically 0, on a complete finite-volume M
  then E < 0 somewhere (a non-negative one would be superharmonic on a parabolic manifold, hence constant, hence 0). Uses only the equation and finite volume.
  Check: SL(5) series gives E = -9.51 at the D5 lattice (alpha = -0.1485, matching 2612.37743), +1719 far out. The negative minimum values are KNOWN (2612.37743); we did not see this reason given.
- 16 supercharges: the inputs separate. t8t8R^4 has a convergent positive sum rule but is not half-BPS (2506.03253 sec 3.5), so there is no eigenvalue equation derived from supersymmetry.
  F^4 and R^2 are protected but only s^2 is stripped, so their constant term needs T/s^2 -> 0 with no margin and shares its sum rule with the graviton pole: no sign. F^4 is also tensor-valued on M. First obstruction: no single coefficient has both. (Argued, not proved.)

## Numerical checks (checks.py)
E_{3/2}: Fourier = direct lattice sum, Delta E/E = 0.75000, min 8.8927 (alpha 0.13895). Max |grad log E| over the domain to y ~ 150: 1.49975 < 1.5.
300 random measures D=10: max 1.500003 (finite-difference error 1e-6); 500 random D=9: 1.60340 <= 1.60357. Circle means match P_{1/2} to 1e-14.
Arc extrema: 0.377964 = 1/sqrt7, 0.125988 = 1/(3 sqrt7), 0.178174 = sqrt(2/63).

## Leaves open
A rigorous dual lower bound on alpha; D = 9 constants from supersymmetry alone; infinitely generated Gamma; whether a tower follows from alpha -> infinity at finite G.

## Opened
hep-th/9808061, 1001.2535, 1505.05861, 2102.02847, 2102.08951, 2212.00151, 2310.07213, 2412.03640, 2506.03253, 2604.27835, 2607.20603, 2612.11903, 2612.37743 (relevant sections only).
1502.03810 not read closely; 2303.13580, 2306.16450, 2510.19927 only searched for the formula cited.
