# Do the near-optimal throat states survive thermodynamics and finite momentum?
Notation of BRIEF.md; d=n+1, k=n-1, xi=mu rho/(Ts), H=1+xi, a=k xi/d, c=C/C_h, Sig=c(k+u+w), tau=-log f, C_h=1 below.
AI-derived, unreviewed. PROVED means a written derivation under the stated hypotheses. Momentum is written kk where it could clash with k.

## Answer
1. No, for the states of Claim B. They keep E>=0 but have an indefinite Hessian of eps(s,rho), and have finite-momentum static thresholds.
2. Modified throats, with part of the charge moved to the horizon, pass every test made here (homogeneous, thermodynamic, scalar-channel finite kk).
   They have v_B^2 below RN and Gubser-Rocha, but well above Claim B's bound.
3. Finite momentum is a further, independent condition at large xi. The true infimum with everything imposed is OPEN.

## 1. Thermodynamic plus homogeneous stability: exact criterion (PROVED)
Hypotheses: those of Gravity 05 secs 2 and 4, no scalar source (conformal, so eps homogeneous of degree d/n in (s,rho)), falloff fast enough
for (*) to be finite (dimension > d/2; otherwise (*) needs a boundary term, though the quadratic forms below stay finite).
The theory U, Z is held fixed. Only U'', Z'' along phi(b) enter, and these are fixed by the background, so the branch derivative needs no extra choice.

Derivation. With Q d/dQ on (*): Q dC_0/dQ=(d/n)(C_0-C_h), Q^2 d^2C_0/dQ^2|_phi=(d/n)(C_0-C_h), mixed derivative (d/n) dM[eta] with
dM[eta]=int eta d(Sig-C_h u). (Follows from K e-derivative = b K_b and delta log q=(1/n) int e.(eta e)_b.)
Relaxing phi: Q^2 C_0''=(d/n)[xi - sup dM^2/E]. For homogeneous eps, convexity <=> C_0''>(C_0')^2/(d C_0) <=> d log(mu/T)/d log(rho/s)>0
(equivalently positive specific heat at fixed charge and positive susceptibility). Combining and shifting eta=zeta+mu gives

  J[zeta,mu]/n = int zeta^2 d(-Sig) + 2 int u c zeta'^2 dtau - 2 mu int zeta du + mu^2 [ xi/(1+xi) + w_h - u_h ].        (T)

E>0 and local thermodynamic stability <=> J>0 for all (zeta,mu)!=0. Also min_zeta J/n at mu=1 equals n(dxi/dlog y - xi)/(1+xi), y=rho/s.
Checks: RN analytic (u=0 gives xi/(1+xi)+k xi; same as direct thermodynamics at xi=2, 8/3). Gubser-Rocha n=2 numerically
0.461538, 1.000000, 1.500000 at xi=0.3,1,3 against 2xi/(1+xi) exactly (joint.py).

Corollary (PROVED). If E->0 on a mode with dM!=0, the susceptibility diverges negatively before E fails.
A marginal-E state with such a mode is always thermodynamically unstable.

## 2. Claim B family (PROVED for the piecewise data, NUMERICAL for smooth)
All charge outside, throat u=d growing tau by t, neutral end. E>=0 iff t<=2a/(1-a). (T) holds iff
  t <= 2k xi/[n(d+k xi)],  so this family is limited to  v_B^2 >= (n+1)/(2n) exp{-2k xi/[n(d+k xi)]}.
Smooth throats, n=2 (claimB.py, l1 = log of throat start, horizon at 0):
| xi | Claim B bound | v_B^2 at E margin, l1=-40 | formula above | v_B^2 at joint margin, l1=-40 |
|---|---|---|---|---|
| 0.3 | 0.6006 | 0.6009 | 0.6848 | 0.6850 |
| 1 | 0.2759 | 0.2788 | 0.5841 | 0.5844 |
| 2 | 0.0137 | 0.0218 | 0.5027 | 0.5032 |
All states between the two margins that were tested have a static finite-kk threshold or a negative determinant at every kk scanned.
Not proved: that EVERY smooth sequence approaching (S) violates (T).

## 3. Better throats and the infimum under (T) alone
Move charge c: H->h outside, h->1 near the horizon (RN-like end). Exact for piecewise data:
  2/t = h d/(k(H-h)) + d/(h[(H-1)/H+k(h-1)]) - 1,   v_B^2 = d e^{-t}/(d+k h),  1<=h<H.
If the right side is <=0 for some h, t is unlimited and v_B^2->0. This starts at xi = 15.58, 9.91, 8.12, 7.25 for n=2,3,4,5
(against d/k = 3, 2, 1.67, 1.5 for E alone). So (T) alone gives no positive bound beyond those xi (piecewise; smoothing not proved).
This family is not optimal. Direct minimisation under (T), n=2 (CMA, cma.py; these are upper estimates of the infimum):
| xi | homogeneous bound (S) | piecewise family | minimum found | RN = Gubser-Rocha |
|---|---|---|---|---|
| 0.1 | 0.7000 | 0.7225 | 0.7211 | 0.7317 |
| 0.3 | 0.6006 | 0.6726 | 0.6666 | 0.6977 |
| 1 | 0.2759 | 0.5335 | 0.5045 | 0.6000 |
| 2 | 0.0137 | 0.3890 | 0.3263 | 0.5000 |
| 3 | 0 | 0.2806 | 0.1941 | 0.4286 |
| 5 | 0 | 0.1312 | 0.0538 | 0.3333 |
Small xi: the problem linearises to a semidefinite program (slope_sdp.py), giving v_min^2 = (n+1)/(2n) - sigma xi + O(xi^2):
n=2 sigma=0.30 (0.3028, 0.3038, 0.3007 on 20, 40, 80 cells; solver status AlmostSolved), n=3 0.370, n=5 0.419 (40 cells).
Compare the homogeneous slope k/n (0.5 at n=2) and RN dk/(4n^2) (0.1875 at n=2). NUMERICAL. No closed form or nonlinear analytic lower bound under (T) was found;
the only proved lower bound at finite xi remains (S).

## 4. Finite momentum, coupled scalar (sound) channel, n=2
Method (derive.py, constr.py, fk.py). Static perturbations cos(kk x) in isotropic gauge h_bx=0, h_xx=h_yy, which forces beta=-alpha. Six first-order equations;
three source-free UV solutions, three horizon-regular ones (T and mu uniform). det(kk)=0 is a static threshold.
Why thresholds decide: Jansen, Rostworowski and Rutkowski (arXiv:1909.04049) state that the potential matrices of the coupled master equations "turn out to be
symmetric, and positivity of the eigenvalues is sufficient (though not necessary) for linear stability". Given self-adjoint UV conditions, omega^2 is real and
an instability can only start at omega=0. I use this as an input; I did not re-derive the UV conditions for the master fields.
Checks: exact kk=0 pure-gauge solution satisfied to 1e-12 (t0.py); the unused yy equation satisfied to 1e-12 for arbitrary data at kk=0,3,50,400 (consist.py);
det(kk->0)=0 at l2=-1.104339 against (T)=0 at -1.104325, and -1.095660 against -1.095649 for a second family (ctrl.py). The two calculations are independent.
Controls: RN (xi=0.3,1,3,19) and Gubser-Rocha (xi=0.3,1,3) have no threshold.

Small kk: if the Hessian of eps is indefinite, the hydrodynamic diffusion constant is negative (sigma_Q>0), so the state is dynamically unstable (Gubser-Mitra type).
This is an EFFECTIVE argument, not a proof. It is supported by 458 random smooth states (rand.py, near.py): 316 satisfying (T) had no threshold and 142 violating E or (T) had exactly one.

The converse, "(T) implies finite-kk stability", is FALSE (NUMERICAL counterexamples). For example xi=18, v_B^2=0.082, E>0, (T) minimum +0.98,
has an unstable band kk b_1 ~ 2.3 to 50 (b_1 = throat start), seen at two resolutions and three matching points; xi=5, v_B^2=0.142 likewise. Neither homogeneous nor
thermodynamic tests see it. For split-charge throats at xi=1 and 2 the finite-kk margin nearly coincides with (T) (0.5384 against 0.5380 and 0.4028 against 0.4022).

## 5. States that pass everything tested (NUMERICAL; reg.py, regopt.py)
Couplings with Z=Z_0(1+O(phi)) at phi=0, dimension 2, n=2. Margin (T)>=0.01 to 0.02, no threshold for kk b_1 in [1e-5,30].
| xi | v_B^2 | RN | Claim B bound | log q_h | Delta phi | log(Z/Z_UV) range |
|---|---|---|---|---|---|---|
| 0.3 | 0.6782 | 0.6977 | 0.6006 | 2.8 | 7.3 | 0 to 3.2 |
| 1 | 0.5469 | 0.6000 | 0.2759 | 5.5 | 12.1 | 0 to 4.3 |
| 2 | 0.4116 | 0.5000 | 0.0137 | 6.0 | 10.9 | -1.0 to 3.7 |
| 3 | 0.3666 | 0.4286 | 0 | 4.9 | 9.8 | -0.9 to 2.6 |
| 5 | 0.2282 | 0.3333 | 0 | 5.5 | 9.8 | 0 to 5.5 |
| 10 | 0.1396 | 0.2143 | 0 | 12.3 | 18.4 | -9.2 to 0 |
| 18 | 0.0373 | 0.1364 | 0 | 4.6 | 6.7 | -1.5 to 2.6 |
These are short, unconverged searches (45 to 60 s), so they are existence results, not infima. The less regular profile family reaches 0.5386 (xi=1) and 0.4015 (xi=2).
The old linear bound 3/4-xi/2 is not approached by any fully tested state.

## 6. Null energy, Z and scalar range
PROVED: for real scalars and Z>0 the null energy condition holds identically; along b it is u>=0, and Z>0 (with charge) is w>0. All smooth states have min u>0, min w>0.
Claim B sequence: Delta phi = sqrt(2nd) log(b_2/b_1), unbounded as the bound is approached. n=2, xi=1: l1=-6,-15,-40 give Delta phi=21, 52, 139 and log(Z_h/Z_UV)=14, 32, 82.
U falls like -q^2 and stays below its UV value in the section 5 states. In throat.py the choice c=1+xi(1+b^k)^-p gives K-K_0 ~ b ~ phi^(1/2), so Z'(phi) diverges at phi=0. This is
repairable (section 5 profiles do it) but those exact states do not come from a coupling smooth at phi=0.

## Not settled
- The infimum with finite kk included, and whether it is zero for any finite xi. No analytic lower bound better than (S).
- Vector channel (coupled gauge and shear) for these profiles, all channels for n>2 at finite kk, nonlinear stability, UV completion.
- Finite-kk scans use 16 to 60 momenta; a pair of thresholds between samples would be missed. Double precision throughout.
- Earlier versions of fk.py (4th-order steps, approximate UV data) gave false signs in deep throats at small kk; the current version uses 6th-order Magnus steps
  and the exact UV gauge mode and is converged between resolutions. joint.py caps UV stiffness (1e8; 1e6 in the CMA table), which can only make the test stricter.
Files: joint.py (T), pieces.py, cma.py, runs.log, slope_sdp.py, fk.py, fast.py, claimB.py/.log, hthroat.py, rand.log, near.log, large.log, reg.py, regopt.py, ro1.log, ro2.log.
