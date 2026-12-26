# Sound identity and bound (U): derivation, line check, attack
Notation as BRIEF.md: d=n+1, k=n-1, r=qf/b^d, e=b phi_b (vector), u=|e|^2/2n, w=-bC_b/C, S=(1-cs^2)H, a=(nS-k)/d.

## 0. Hypotheses
H0 n>=2; two-derivative action of the brief; neutral scalars, flat target, U in C^2, K>0 in C^2; regular nonextremal planar horizon; q(0)=1 finite, C(0) finite; the metric function is f=1-C_0 b^d/d+o(b^d) (automatic from f_b=-Cb^n/q).
H1 Two solutions with the same source J differ by O(b^{d-s_i}) componentwise, 0<s_i<=d/2 (s=d/2: phi=b^{d/2}(J log b+beta)). Logs from resonances (d-s=ms) depend only on J and drop out of the difference. At least one source is nonzero (otherwise conformal: cs^2=1/n, CLAIM.md case).
H2 (stability) Q[chi]=int chi.L chi >=0 for ALL source-preserving chi. This is stronger than E[eta]>=0 along e when there are several scalars or e has zeros.
H3 No source-preserving static zero mode (kernel of L trivial). Then the map phi_h -> J at fixed b_h,Q has invertible Jacobian and the implicit function theorem gives a C^1 family at fixed J and s/rho. Strict H2 implies H3. At a zero mode cs^2 may diverge to -infinity; take limits.

## 1. Identity, without any off-shell functional (PROVED under H0-H3)
(a) Linear response at fixed b_h, Q. Let psi be a variation solving L psi=0, sigma=delta ln q, sigma(0)=0, sigma_b=e.psi_b/n.
 n r_b=X/(q b^{n+2}) and (re)_b=X_phi/(q b^{n+2}) give [n(dr+sigma r)-r e.psi]_b=0; r=dr=0 at the horizon, so dr/r=e.psi/n-sigma.
 dln f=dln r-sigma, hence (dln f)_b=(e_b.psi-e.psi_b)/n. As dln f=-dC_0 b^d/d+..., dC_0=(1/n) lim b^{1-d}(e.psi_b-e_b.psi).   (1)
(b) The tangent. lambda=ln b_h along fixed J and s/rho (Q b_h^n fixed). The dilatation tangent is -e with J_i->kappa^{-s_i}J_i, Q->kappa^{-n}Q, C_0->kappa^{-d}C_0. So psi=phi_lambda+e has d b_h=dQ=0, dJ_i=s_i J_i, L psi=0, psi-e=O(b^{d-s}).
(c) Thermodynamics. w_enth=eps+P=Ts+mu rho=C_0/A (C_b integrated: mu=Q int b^{n-2}K/q). dP=s dT+rho dmu at fixed J. Along the adiabat d w_enth=(1+cs^2) w_enth dln s, dln s=-n dlambda. Subtract the dilatation: dC_0[psi]=C_0(1-n cs^2).   (2)
(d) Trial zeta e with zeta(0)=1, zeta-1 source preserving; chi=zeta e-psi. Integrating by parts, E[zeta]=int zeta e.L(zeta e)=int psi.L chi+Q[chi]; the Wronskian boundary term is evaluated by (1),(2):
   n cs^2 = 1 + (E[zeta]-Q[zeta e-psi])/(n C_0).   (I)   EXACT.
 H2 gives n cs^2 <= 1+E[zeta]/(n C_0). Equality iff zeta e=psi, possible only if psi is parallel to e.
 (I) needs no division by e: it covers several scalars (all sources held fixed) and zeros of phi_b. With zeros, minimising E over regular zeta gives only an upper bound on cs^2.

### Source terms, first law
C_0 off shell must be defined as d lim[q b^{-d}+int_b^{b_h} X/(nq b^{d+1})]; the brief's (*) diverges for s<d/2 when J is nonzero. By (a), at a static solution under a source-preserving chi=dbeta b^{d-s}: dC_0=(s(d-2s)/n) J dbeta, NOT zero. The stationary functional is
   A eps=(n/d)[C_0-(1/n) sum s_i(d-2s_i)J_i beta_i]+scheme(J)   (standard normalisation, no resonance; in general B(J).beta).
Its partials at fixed phi give T ds and mu drho exactly (d eps/db_h = -nC_h/b_h; d eps/dQ=mu), so the first law at fixed J is proved in the class. J-dependent scheme terms shift eps and P oppositely and cancel in eps+P and cs^2.
Numerical check n=2,s=1: residual 1e-8 to 1e-4 with the J beta term, 2e-2 to 9e-1 without (fl.py; one row 2e-3 and one 6e-2, where the source fit is ill conditioned).

### Range
- 0<s<d/2, s=d/2 (log source): covered. s<d/2 with integer resonances: covered.
- Slow log running with s=0 (IHQCD type): (a)-(d) are formal and only need psi/e->1, C(0), q(0) finite. Not tested, status CONJECTURE.
- Unsourced, either quantisation: conformal, cs^2=1/n.
- Alternate quantisation, source J on b^{d-Delta}, d/2-1<Delta<d/2: zeta(0) is free. With kappa=Delta(d-Delta)(d-2Delta)J beta the fixed-J form is E[eta]-kappa eta(0)^2, and
   n cs^2 <= 1+(E[zeta]-kappa(1-zeta(0))^2)/(nC_0). With zeta(0)=1 this is the same inequality, so (U) holds, given positivity of the correct fixed-J form. Equality needs the optimal zeta(0).
- Not covered: double-trace deformations, irrelevant sources, charged scalars, x-dependent sources, curved target, higher derivatives, magnetic field (needs P_perp).

### Trial admissible when
b r e^2 zeta_b^2 integrable, zeta(0)=1, zeta=O(sqrt f) or finite at the horizon. For s<=d/2 the weight inverse is integrable at 0 so zeta(0) is defined and C_c functions are dense in zeta(0)=0. The two-piece trial has zeta-1~b^d, is in the class, and is O(sqrt f).

## 2. (U) line by line (PROVED under H0-H3, 0<=a<1)
E[zeta]/(nC_h)=kH-I, I=int c[k(-(zeta^2)')+gG+2w zeta'^2]dtau. (I) gives I<=nS. c>=1, G>=0, w>=0 so int gG dtau<=nS-k=d a.
Trial: at t1 value 1-a, slope matches G and W; G=(1-a)(1-(1-a)(tau+1)/2)>=0 then zeta^2/2; (Ge^tau)'e^{-tau}=(1-a)(a-(1-a)tau/2)>=0 up to t1; int_0^{t1}G=a (sympy). Gamma(x)=int_0^x g<=dx from R>=0. Rest as CLAIM.md. Exponent -2a/(1-a)=2-2d/(n(2-S)) (sympy).
zeta=1: a>=g_h/d>=0, where g_h=u_h+w_h. Neutral: n cs^2<=1-u_h<=1.
(U) >= the older linear bound (3n-1)/(2n)-S, because (U)/(d/2n)=e^{-2a/(1-a)}>=1-2a (compare log series termwise).
E>=0 with S>=2: (U) says nothing. Neutral S<2 means cs^2>-1.

## 3. Sharpness (PROVED as an infimum over potentials; not attained)
Neutral: c=1. Sound data: 1-n cs^2=sup_zeta{int u[-(zeta^2)'-2zeta'^2]dtau+u_h zeta_h^2}; R_x=d-u.
Take u~0 for x<eps, u=d until tau=t1, u~0 after. R=d eps in the middle; sup on [0,t1]: zeta linear, zeta(t1)=2/(2+t1), value d t1/(2+t1)=d a with t1=2a/(1-a); R(1)->d e^{-t1}. Both sides of (U) meet as eps->0.
Realisable: with t=ln b, u(t)>0 and w(t)>=0 are free functions; R=C b^d/q, dx/dt=R fix the background; phi is monotone so U(phi), K(phi) are read off: X/n=(u-d)q^2 f-q^2 R. UV: u analytic in b^s, s=d/m, m>=3, makes U analytic at 0. Stability: on zeta(0)=0 the form is d[zeta_1^2+2 int zeta'^2]>0. The small-u regions change the sup by o(1): in x<eps a Cauchy estimate int dtau/u ->0 pins zeta. The family in the fixed U exists by H3.
Charged: put a w-phase that lowers C from H C_h to C_h inside x<eps, with u>=sqrt(eps) there to pin zeta. Then every pair H>=1, (n-1)/n<=S<2 is approached, so (U) is sharp in S at each H. (Error estimate written in outline only; numerics below.)
So the sharp neutral lower envelope is exactly vB^2=(n+1)/(2n) exp[2-2(n+1)/(n(1+cs^2))], -1<cs^2<=1/n.
Reconstructed fixed potentials, re-shot, cs^2 by finite differences (extq.py, pin.py):
 n=2: cs2 .29986 vB2 .55508 U .55122 (1.007). n=3: .22103,.55531,.55465 (1.0012); .16838,.50423,.50267 (1.0031); .08539,.42598,.42218 (1.009).
 Charged n=3 H=2.694: cs2 .71061 vB2 .55526 U .55406 (1.0022); n=2 H=3.037: .76868,.55503,.54899 (1.011).
These potentials have a long exponential stretch exp(gamma phi), gamma->sqrt(2d/n) (sqrt(8/3) at n=3, the edge of the good-singularity range), then a flat region: tuned, not generic.

## 4. Attack on ordinary flows (scan.py, scan.out)
cs^2: central differences of ln C_0 against ln J at fixed Q b_h^n. Stability: zeros of the regular Jacobi field d phi/d phi_h (Sturm), equal to the sign count.
520 stable rows (11 neutral, 8 charged models, n=2,3): 0 violations of (U), 0 with a<0. FD and minimised identity agree to 1e-3 or better (DGR charged rows with s=.075: 1.6e-3). 39 rows have a zero of phi_b: there min E lies above cs^2, as (I) says.
Unstable rows violate (U) often (e.g. 33 of 38 for n=3 gamma=1.6): stability is essential.
Two scalars (multi.py): 156 stable, 0 violations, min ratio 1.022; 83 of 118 unstable violate.
Alternate quantisation n=2 (alt.py): 113 stable, 0 violations, min ratio 1.012; 30 of 63 unstable violate.
Random (u,w) profiles, n=2..6 (rand.py): 4166 stable; deficits only at near-conformal rows, at most 1.3e-4, consistent with grid error (spot refinements reduce it but are not cleanly monotone).
How close: every flow tends to the conformal point where ratio=1. Away from it (U<.95 max) smooth models have ratio>=1.03 neutral (except when U merely enters the window), typically 1.1-1.4 near the sound minimum.
 GN gamma=1/sqrt2,b=1.942: min cs2 .0013 (paper: 0), vB2 .521, U .343.
 GN/DGR .606,2.057: min cs2 .045, vB2 .541, U .384.
 Potential of 1706.00455: min cs2 .155, vB2 .585, U .490 (ratio 1.19).
 DGR charged Q=3 phi_h=3: H 1.194 cs2 .199 vB2 .582 U .383.

## 5. Content
Neutral floor, n=3: cs2=.15 -> vB^2>=.4847, vB>=.696 (conformal .816). cs2=0 -> (2/3)e^{-2/3}=.342, vB>=.585. n=2, cs2=0: (3/4)/e=.276.
General: neutral vB^2>=cs^2+(n-1)/(2n)>cs^2, and cs^2>=0 implies vB^2>=((n+1)/2n)e^{-2/n}.
Only a statement about this class. No claim about real QCD; 1/N and higher-derivative terms are known to break the unsourced case (kill/report.md sec 2).

## 6. Errors found
1. BRIEF: eps=nC_0/(dA) is false with a source (missing J beta).
2. BRIEF (*) diverges with a source, and after regularisation static solutions are not its critical points at fixed J. kill/report.md sec 5 used it; its final identity is right, its derivation is not.
3. "E>=0" is too weak a hypothesis with several scalars or zeros of phi_b; H2 is needed.
4. "Equality for the true family tangent" fails when e has zeros (39 rows) or psi is not parallel to e.
5. kill's vB^2>=(1+cs^2)/2 is confirmed false: extremal flows give .504 against .584 at cs2=.168, n=3.
Unreviewed: one AI agent. Novelty not checked.
