# Referee report on Claims A, B, C (AI-derived referee work; verdict reached before opening sharp/, proof/, global/)
d=n+1, k=n-1, l=log b, tau=-log f, x=1-f, c=C/C_h, h1=mu rho/(Ts), a=k h1/d, M=c(k+u+w), delta=2n v_B^2.

## Verdict: CORRECT WITH CHANGES
A: PROVED as a statement about the homogeneous, fixed-charge, fixed-entropy scalar block. No algebra error found.
B: PROVED for that block, once the smoothing argument below is added. As a statement about *stable black branes* it is FALSE:
   states near the bound are locally thermodynamically unstable (section 5), with a finite gap at every fixed 0<a<1.
C: PROVED for the block only. Under full local thermodynamic stability it is unproved and the numerics point the other way.

## 1. Operator, form, boundary terms
Metric -F/S^2 dt^2+dR^2/F+R^2dx^2, R=1/b, r=F b^{2-d}/S. sym.py: G_tR=-(n/2)F_t/(R F), so delta F/F=(1/n)e.chi (momentum constraint);
the null combination gives delta S/S=(1/n)int phi_b.chi_b b. Flux Q is conserved, so A_t only shifts U->X.
Then deltaA/A=dF/F-dS/S and the scalar equation gives exactly L of BRIEF. e.Le=-n[C(k+u+w)]_b: symbolic residual 0.
E[eta]/(nC_h) = kH + int c[k(eta^2)'+g(eta^2)'+2u eta'^2]dtau  = kH - int c[k(-(eta^2)')+gG+2w eta'^2]dtau. Step (ii) OK.
Boundary terms:
- Kinetic term b r|e|^2 eta eta_b: horizon, r=0. UV ~ b^{1-d+2D+(d-1)}=b^{2D}->0 for trial (iii), since tau~C_0 b^d/d.
- Mass term: horizon, eta^2=O(f). UV, n C_0(k+u+w)->nkC_0; this needs u,w->0.
- sqrt f is in the weighted L2 space (weight b^-n/(qf)). eta non-zero at the horizon is a form limit (log cutoff). chi=eta e needs no division
  by phi_b, so zeros of phi_b are harmless. The C^1 trial with piecewise C^2 is fine by density.
- The literal integral of b r|chi_b|^2 diverges for D_-; E must be the chi.L chi (eta) form.
UV data allowed (e must satisfy the linearised condition): D in ((d-2)/2, inf), D>0, with
 (a) standard, or alternate, quantisation with zero source; (b) scale-invariant multi-trace, phi_s=W'(phi_v) with W of degree d/D_-
 (includes Gubser-Rocha, n=2, D=1). At BF saturation only the no-log solution.
Excluded: non-zero source, non-marginal multi-trace, BF log branch. Source-free is not "u->0" alone.
So the class is *spontaneous or Z'(0)-forced hair in a conformal theory*. If u=0 (RN), E=0 and the result holds trivially.
At a=0 it says u=0: a source-free neutral hairy planar brane is always unstable.
Hypotheses not needed: flat target (Riemann(e,.,.,e)e=0), one gauge field (several just add w), any energy condition on U.

## 2. v_B and thermodynamics
With dr=dR/q, -g_tt g_rr=1, v_B^2=4piT/(n h'(r_h)), h=R^2: gives 2n v_B^2=4piT b_h/q_h=C_h b_h^d/q_h. OK.
Needs two-derivative Einstein gravity, minimal matter, isotropy, planar horizon, T>0, and UV light speed 1. Fails with higher-derivative/
Horndeski terms or anisotropy.
C_0-C_h=Q int Q b^{n-2}K/q=Q mu (A_t=0 at horizon), so H=1+mu rho/(Ts). This radial identity holds even with sources. Reading C_0=A(eps+P)
needs the scale-invariant boundary condition. It fails with axions/momentum relaxation, magnetic field, or flux carried by charged matter outside the horizon.

## 3. Line check of A
(i) dx/dl=R; d log R/dl=d-g; so dR/dx=d-g. OK. (ii) above. Dropping c>=1 requires G>=0 and (eta^2)'<=0: both hold. g,w>=0 holds.
(iii) tau<t1: G=(1-a)[1+a-(1-a)tau]/2 >= (1-a)^2/2>0; after: G=(1-a)^2 e^{-(tau-t1)}/2; continuous. k(H-1)=da. OK.
(iv) W'=e^tau(1-a)[2a-(1-a)tau]/2>=0, W1=(1-a)^2e^{t1}/2, int_0^{t1}G=(1-a)t1/2=a. With I(x)=int_0^x g,
 int gW dx=W1 I(1)-int I dW >= W1(I(1)-d x1)+da. Hence I(1)<=d x1. QED. Strict for h1>0 (regularity excludes R=0 on an interval).

## 4. Claim B and C: smoothing argument
Step state: C(k+w)=kH in the RN piece; E/(d n C_h)=-(1-a)eta1^2+eta2^2+2 int eta'^2, minimum 2/(t+2)-(1-a). So t<=2a/(1-a). For a>=1 any t.
Criterion (one scalar, phi_b>0, so every chi=eta e). If a finite m(tau) solves m'=-(m-M)^2/(2uc) for all tau, with m(0)<=kH and m>=M near the horizon, then
 E/(nC_h)=[(m-M)eta^2]_hor-(m(0)-kH)eta(0)^2+int 2uc(eta'-(m-M)eta/(2uc))^2 >= 0.
Construction (fix t<2a/(1-a), beta small, then eps, then kappa):
 1. l<=l1: K const, u=eps h(l) nondecreasing, h~b^{2D}. Then u rises monotonically to d in O(1) log-width WITH K STILL CONSTANT.
    There c(k+w)=kH-int cwu dl, so |M-kH|<=C u. dtau=(R/f)dl with R=O(beta), so the ODE from m=kH closes on |m-kH|<=C'u, change O(beta).
 2. Then K falls smoothly to kappa K at u=d: change O(beta). [K falling while u=eps destroys stability: the order matters.]
 3. Plateau u=d, c,1+w/d=1+O(kappa): y=k+d-m, y'=y^2/(2d), y(0)=d(1-a)+o(1), so m_end>=k+2s for some s>0 because t<2a/(1-a).
    For a>=1, y(0)<=o(1) and m stays near or above k+d for any fixed t.
 4. u falls from d to eps in O(1) log-width. dM/dl=cu'-2ucw+cw dlogK/dl<=0. While M>m>=k+s, M-m<=2u, so |m'|<=2u and the change is O(beta).
 5. Tail u=eps, K=kappa K: M<=k+s/2 and non-increasing. (m-M)'>=-(m-M)^2/(2uc) keeps m-M>0 to the horizon.
Then E>=0, u>0, K>0, phi(l) strictly monotone, so U(phi), Z(phi) are as smooth as the profile; tune Q for exact a. delta->d e^{-t}; t->2a/(1-a).
At phi=0: smooth if D=1 (allowed for d<=4) and h analytic in b; in general U has phi^{2+d/D} terms, so at least C^2. Exact dependence on D is
the only loose end. PROVED at that regularity; confirmed numerically below.

## 5. Main objection: these states are not stable black branes
Allow Q to vary: delta Q=theta Q, at fixed b_h. From formula (*) (renormalised where needed)
 (2n/d) delta^2 C_0 = E[eta]+2 theta dP[eta]+theta^2 P,  P=C_h h1,
 dP=eta_h C_h w_h - int D[k eta+eta_l+int_{-inf}^l u eta_l]dl,  D=C w.
Let F=min over eta at theta=1. chi_rho>0 at fixed s iff F>0. With conformal scaling, eps(s,rho) is convex iff
 F > C_h h1^2/(nH).     (V)
det<0 means Gubser-Mitra: the charge-diffusion mode grows at small non-zero k.
Test on exact STU n=2, p=1 brane: code gives F and (V) to 1e-6, changing sign at Q/r_h=2 and 3/2, the exact values.
Step family (exact): chi_rho>0 iff t<=2a/(n-a); (V) iff t<=2a/(n(1+a)). Both far below 2a/(1-a).
PROVED gap: suppose E>=0 states approach the bound at fixed 0<a<1. The dropped terms in A must all vanish: E[trial]->0, int(c-1)(-(eta^2)')->0,
 int cw eta'^2->0, R->0 on (0,x1). So c->1 for each tau>0, all charge sits at tau->0 where eta->1, and (after cutting eta off at large tau, cost ->0
 because int_{x1}^1 g->0) dP->-d a C_h. Then E-dP^2/P->-(d a)^2 C_h/h1<0. So chi_rho<0. Hence (n+1)/(2n)e^{-2a/(1-a)} is NOT the infimum over
 locally thermodynamically stable branes; that infimum is strictly larger.
What the true infimum is: OPEN. Upper limits on it (states satisfying E>=0 and (V), optimiser, 3 grids):
 n=2 a=.2: delta/d<=0.7986 (Claim A .6065, RN .8696). n=4 a=.3: <=0.7415 (A .4244, RN .8421).
 n=2 a=1: <=0.307 (Claim C says 0). n=2 a=1.5: <=0.170 (C says 0). At a=1, 1.5 the search is short; no conclusion about a floor.
The step-family value exp[-2a/(n(1+a))] is not the answer: the optimiser and, for n>=4, RN go below it.

## 6. Numerics (NUMERICAL)
core2.py: log variables, horizon-side sums for 1-x, series/parallel elimination e->s e/(s+e)+g (no a-b^2/p).
Smooth near-bound (step.py), critical t for E>=0 -> delta/d, bound:
 n=2 a=.5: beta=.1,.03,.01,.003 -> .18898,.14943,.13947,.13648; bound .135335
 n=3 a=.3: .46345,.43419,.42708,.42509; bound .424373.   n=4 a=.4: .30865,.27440,.26652,.26439; bound .263597
 8000 and 24000 cells agree to 1e-4 or better. Critical t for chi_rho and (V) converge to the step formulas above.
Attack (final.py, differential evolution over 21-parameter profiles): best ln(delta/d)/a: n=2 a=.2 -2.4867 (limit -2.5); n=2 a=.5 -3.890 (limit -4). None below.
False alarms met and removed: (1) plain LDL pivots, n=3, gave delta/d=.356<.424; (2) trapezoid mass with K falling fast gave ln ratio -7.3 and -8.8.
 In each saved case of (2) the paper's trial has E<0 at all grids. One seed (n=2 a=.5 seed 3) is marginal, unstable on finer grids, and above the bound anyway.
Double precision, no interval arithmetic. optimiser is evidence, not proof.

## 7. Literature
arXiv API (abs "butterfly velocity" with bound / lower bound / inequality / null energy / stability / thermodynamic) and web search. Text read or searched:
- Feng-Lu 1701.05204 (6.9): UPPER bound, null energy condition, for fixed entropy. Mezei 1612.00082 (eq 3.9): v_B <= Schwarzschild value.
- Kim-Niu 1704.00947: diffusion bounds, not v_B. Lilani 2411.09667: v_B in thermodynamic variables, equality in one family. Qi-Yang 1705.01728: causal lower limit (bulk light speed), not thermodynamic.
No exponential bound and no sharp stability-based lower bound found. Absence from a search is not proof of novelty.
Related: correlated-stability literature (e.g. hep-th/0508220, 1102.5331) for why thermodynamic and scalar-block stability differ.

## 8. Required changes
1. Title/abstract/statement: replace "stable" by "stable against homogeneous neutral-scalar perturbations at fixed charge and entropy".
2. State boundary-condition class, D range, conformal UV, T>0, isotropic two-derivative gravity.
3. Include the smoothing proof, with u rising before K falls, and state the regularity of U,Z at phi=0.
4. State the thermodynamic instability of the near-extremal states; drop "sharp for stable branes" and "infimum 0" without that qualifier.
5. Say extremal states have q_h ~ exp[d(1-e^{-t})/beta], log-range diverging, tuned U,Z, no known string embedding.
6. BRIEF: (*) diverges for D_-<=d/2 and needs the renormalised form; J, (3n-1) identity agrees with mine.
## 9. Significance
A short clean variational inequality, elementary proof, apparently new. It bounds one quantity in one class of holographic models, assumes the source-free UV,
and its extremisers are unphysical. Not a breakthrough and no statement about real materials or chaos in general. As is: a section or short note (JHEP/PRD level, major revision).
The better paper is the bound under (V); that would be sharp among states that can exist, and it is open.
After reaching this verdict I opened sharp/, proof/, global/ : same proof of A; sharp/ flags the smoothing and thermodynamic tests as undone. Sections 4 and 5 supply them.
