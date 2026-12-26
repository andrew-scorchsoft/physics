# Referee 2 log (starsharp)
CONFIRMED
- Lemma C by hand line by line (D', Y', T' incl. sigma terms, a_L slopes p,q ODEs, -5p/-5q, f/ah barriers); T<=0 => T'>=1.5|T|, bounded at -inf => T>=0. L(y,z) exists/unique: du/dx=-(1-k0u)wg/z<0, slopes bounded => no folds => u monotone in u_c at fixed z.
- lemma.cpp rebuilt: VERIFIED s=1,1/3. central W: VERIFIED with n=16 for k=.02246 and .02248/.031 (n<=6 fails: n is not recorded in report). star: C* enclosure reproduced. NOTE central arg s must be '.333', '3' silently means s=1.
- fuzz: sharp3 and central T ops incl. refresh: 0 violations. Coverage MC all 19 cases: 0 uncovered; c(0-)>0, dc<0, g<3s, |Jv|>.5 for all.
- W hits (whole box, st>0, modes 1-5) are inside the verified W, only from modes 1 and 2 sub 0.
PROBLEMS
- Step 4: ext star y/z quoted up to .2641 but W verified to .264 only: need decline >7.2e-5 from u_c; true decline 9e-4. FIXABLE one line.
- Table lower value at 1/3 (.2707337) > C*=.27073365: rounded up. COSMETIC/false as printed.
- Item 7: "y/w bounded" insufficient (t ~ ln(w/(z-k0y))), uniformity z->0 not addressed. Repair in (v,y,z,J): J'=-(c2+c1J+c0J^2) k-free.
- Step 5: 'Y=O(1) decays at rate 3' false if X->0 at centre (k unbounded); use J.
- CONFIRMED: inclusion test sharp3 (cases 1/3, .4,.6,.8,.93): 35268 inclusions, 0 out; 1461 exit tests 0 bad.
- CONFIRMED: W signs by finite differences 0/300 fail; 643 random reachable states in W: max Psi_k-C* = -1.7e-7, D>=0,T>=0 to rounding.
- Item 7 repair (sympy pj.py): at terminal data P_J = t J[2C(1-C)+J]/(1-2C)^2 + t^2 {C z(21C^2-30C+10)/(1-2C)^3 + O(J)} + ..., bracket>0 for C<.5299, k-free; P_C = t C^2/(1-2C)+.... In (v,y/z_T,z/z_T,J) everything is smooth down to z_T=0, so P_J>=-c t|J| uniformly.
  integral: q=z-k0y, sigma dx=-dq/(wg), t<=c ln(w/q); int ln(w/q)(-dq)/w = [-G(rho)] + int rho ln(1/rho)(-dln w), rho=q/w, rho ln(1/rho)<=1-rho=(1+k0)y/w, and int y(-dw)/w^2=[y/w]+int(-dy)/w<inf. Finite always.
- Step4: u_c-u >= .012*(1.262*.595*.2077)/2=9.3e-4 so u<=.26315 on z>=.012: inside W.
- Attack (marg.cpp): tuned marginal layered stars, s=1/3: 3860 stars, max C-C* = -3.8e-9 (<0). C* reproduced .270733651311.
- Reruns with my build: jobs6 53/53 (box counts identical), jobsg0.6 36/36. Other 16 caps and s=1: outputs parsed + coverage only, not rerun.
- X_T>0 scan: VERIFIED by me on u in [.04,.2638]; below .04 the interval scan was too slow here, only floating checks (X_T .94-.996). Only affects the label "first mass maximum".
VERDICT: no FATAL. A, B, C survive with the repairs above.
