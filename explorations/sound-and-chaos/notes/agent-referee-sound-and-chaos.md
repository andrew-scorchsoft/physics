# Referee report: c_s^2 <= v_B^2 - (n-1)/(2n) <= 1/n (neutral static planar Einstein-scalar branes)
Verdict: CORRECT WITH CHANGES. The inequality is right; Steps 1-2 of the note are wrong as written once a source is on.

## 1. Clean proof (mine, from the action; uses no scale invariance)
Slices: h = b^-2[db^2/(q^2 f)+dx_n^2], time-symmetric. The Hamiltonian constraint R[h]=|dphi|^2/2+U is linear in q f:
  (q f b^-d)_b = U/(n q b^{d+1}),  q = q0 exp int b|phi_b|^2/2n.
E[phi;b_h] := (d/n) A eps, holographically renormalised (scalar counterterms, multitrace W included). At fixed boundary data E = d b_h^-d+ d int_0^{b_h}[U/(n q)+d]b^{-d-1}db (renormalised).
(a) First law along the true family (fixed b.c.), lam=ln b_h: E' = -d C_h, hence E''_true = n d C_h (1+c_s^2).
(b) Trial family: phi_lam(b)=phi(b exp[lam kappa(b e^-lam)]), kappa=zeta-1=O(b^d). This alters phi at relative O(b^d), so alpha, beta, hence source, vev, any multitrace condition, all counterterms and logs are unchanged EXACTLY, not only to first order. Zeros of phi_b are harmless.
(c) phi frozen (kappa=0): dE/dlam = d U_h/(n q_h b_h^d) = -d C_h; again, with b U_b/U=2u and b q_b/q=u: E'' = d C_h(d-u_h).
(d) kappa: mixed term 2*(-(d C/n) int e_b.chi) = -2 d C int kappa u_b; pure term (d/n) int[kappa^2 e.Le + b r|e|^2 kappa_b^2].
    Sum: E''_trial = d^2 C + (d/n) E[zeta], with E[zeta]=int[-nC u_b zeta^2 + b r|e|^2 zeta_b^2]. All UV boundary terms vanish like b^{2s} (or b^{2(d-s)}).
(e) Each static state is critical at its own b_h, so E''_trial - E''_true = Q[psi], psi=difference of tangents, boundary-condition preserving. Q>=0 gives n c_s^2 <= 1+E[zeta]/(nC).
(f) zeta=1: E/(nC) = -u_h. zeta=sqrt f: E/(nC) = -(1/2)int_0^1 u df = (delta-d)/2, delta=C b_h^d/q_h=2n v_B^2.
    Hence c_s^2 <= v_B^2-(n-1)/(2n), and delta<=d since q is nondecreasing.
sqrt f is not smooth at the horizon, but Q is finite there and smooth approximants suffice (one sentence needed).
v_B: v_B^2=4 pi T/(n h'(r_h)) in ingoing coordinates gives C_h b_h^d/(2 n q_h). Confirmed.
Second variation: d^2E=(d/n)Q, Q=int[b r chi_b^2 + chi.(Hess U/(q b^{d+1}) - (r e e^T)_b/n)chi]. Rederived, agrees with the brief.
Curved target: covariant derivatives plus curvature term; trials are tangent to the curve, where the curvature term vanishes. psi need not be tangent, so stability must be against ALL scalars.

### Errors in the note
- Step 1 uses one symbol C_0 for (d/n)A eps and for A(eps+P). They differ by source*vev, not a constant (source*vev/(eps+P) = -0.06, -0.19, +1.01 in n=2 examples).
- Step 2: 'zeta=0 has second derivative d^2C_0' and 'no term linear in zeta' are both false with a source: zeta(0)=1 moves the source, and source*vev enters at first and second order. The errors cancel in the total. The zeta=1 direct check in Step 3 is in fact the right starting point.
- (*) in the brief is divergent for s<d/2.
- Finite boundary terms (chi~b^{d-s}, e~b^s) do occur in the integrated form chi.Lchi, but not in the eta-form with kappa=O(b^{d-2s}); irrelevant for the two trials.
- Family existence: needs no zero mode of L (det d alpha/d phi_h !=0 at fixed b_h). At a zero mode s turns and c_s^2 -> -inf on the stable side, +inf on the other. State strict stability.
- Notes say '<=1/n'; for non-constant phi it is strict (u not identically 0), and v_B^2-c_s^2 >= (n-1)/(2n).
- Steps 4 also works for n=1 algebraically (c_s^2<=v_B^2<=1).
- Corollary worth stating: no strictly stable neutral hairy brane with scale-invariant b.c. (it would have c_s^2=1/n).

## 2. Stability
Linear k=0 equation in area gauge, delta M=0=delta b_h: -(b r chi_b)_b+V chi = -W chi_tt, W=b^{-n}/(q f). L with the given b.c. is self-adjoint and Q<0 for some regular chi implies (horizon has zero capacity) a normalisable mode growing as e^{Omega t}. So (S) <=> no growing k=0 mode, up to marginal cases. Violating (S) is thus a genuine dynamical and microcanonical instability; (S) is necessary for physical stability, not sufficient (states with c_s^2<0 satisfy it). It is weaker than canonical stability and does not require global dominance.
Direct solve of the growing mode (t7.py): U=-12cosh(1.1 phi)+B phi^2, n=3: none at phi_h=.5,1; Omega/(4 pi T)=.0135,.038,.159,.203 at 1.05,1.1,1.5,2.5. Onset coincides with c_s^2 flipping -1.28 -> +2.12.

## 4. Numerics (core.py,t1.py): c_s^2 FD at fixed source | Ritz minimum | zeta=1 | sqrt f | v_B^2-(n-1)/2n
n=2 s=1 phi_h=1, free:       .454733 .454733 .459184 .482968 .482968
n=2 s=1, -0.3 phi^4, 1:      .241492 .241389 .403923 .467426 .467427
n=2 same, phi_h=2 UNSTABLE:  2.382  (Ritz form indefinite) bound .350
n=3 s=1 cosh .606, 3:        .173551 .173551 .178496 .263905 .263908
n=3 QCD-like (cosh .65, Delta=3.4), 4: .077050 .077051 .085781 .221227 .221231
n=3 cosh 1.1, 1.5 UNSTABLE:  .5456 bound .2408
sqrt f agrees with the v_B formula to about 1e-5 throughout. Violation implies instability in every case; the converse fails (cosh 1.1, phi_h=4: unstable, c_s^2=.155 <1/3).

## 5. Counterexample search
One scalar, random potentials, all local slopes of a general multitrace condition: 1329 backgrounds, 27347 boundary conditions, 0 stable violations, ~10400 unstable ones; max n c_s^2 stable .99994.
Two scalars, target dx^2+(1+k x^2)dy^2: 871 backgrounds, 801 stable, 0 stable violations, 36 unstable ones.
A first pass flagged 2 'stable violations' (c_s^2=9.8 vs .41; .508 vs .498). Both were UV-cutoff artefacts: with cutoff b=e^-18 they give .0798 and .49486. Warn authors: alpha extraction at large phi_h is dangerous.
1702.00017 (n=3, SO(3)xSO(3) truncation, beta=lambda alpha; c_s^2 up to .47, 'first example of the violation'): I reproduce c_s^2 max .469; all 12 states phi_h=.02-6 fail the stability test and four checked have an explicit growing mode, Omega/(4 pi T)=.01-.13. So that published violation is on an unstable branch. This belongs in the paper.

## 6. Literature
- Lucas (4) is argued for N~1. For large N he says holographic v_s 'often appears to be much larger than v_B', proposes v_LC=max(v_s,v_B) and 'no contradiction with (4)'. So 'this is Lucas's conjecture' is unfair; say 'the inequality of eq. (4), which he does not assert for holographic v_B'.
- Cherman-Cohen-Nellore: prove leading high-T, one scalar, 4D; conjecture at HIGH T for all 4D gravity duals, energetically stable, mu=0; only speculate about all T. The result proves the all-T version in this class, not 'the bound' in general.
- Gubser-Nellore (18), n=3: 1/3-(1/2)(V'/V)^2 = (1-u_h)/n with u_h=n U'^2/(2U^2). Exact match. New: it is an upper bound on stable branches.
- Schiffrin-Wald (15),(20)-(21): the comparison B[trial-true]>=0 is their bilinear lemma. The note does not cite it; it must. The mechanism is theirs, the trial and the v_B evaluation are not. Hollands-Wald canonical energy too.
- Yang-Yuan (17),(27)-(31): yes, V depends on z_H. At mu=0 V is linear in g=1-G/int_0^{z_H}, with phi(z) independent of z_H. For A=-0.3z^2, d=3, V(z=1.5) = -192.8,-188.1,-187.7 at z_H=1.5,2,3. So their c_s^2 is a derivative across different theories, not at fixed V. (Their extremum argument is then about the wrong quantity.) State this politely and explicitly.

## 7. Theorem I would accept
Let n>=2, d=n+1; R-(1/2)G_ij dphi dphi-U(phi), positive-definite G, U with an AdS_{d+1} vacuum. Let a static planar black brane with T>0 and regular horizon asymptote to it with scalars dual to relevant or marginal operators, obeying fixed homogeneous sources or fixed local multitrace conditions. If the second variation of the renormalised energy at fixed entropy density is positive on all homogeneous scalar perturbations preserving these conditions (with no zero mode), then the state lies on a smooth family with the same boundary conditions and c_s^2=dP/deps along it obeys
  c_s^2 <= [1-u_h]/n  and  c_s^2 <= v_B^2-(n-1)/(2n) <= 1/n,
the last strict unless phi is constant. Equivalently, violation implies an exponentially growing k=0 mode.

## Significance
Two-page variational argument, known ingredients. The class (neutral, two-derivative, no charge, no axions, no flavour branes, no higher derivatives) is the easy one, where the bound was widely believed; v_B>c_s fails with charge. No consequence for QCD or real matter. v_B^2 here is only a horizon quantity, so 'stability orders sound and chaos' oversells: nothing about chaos is used. Novel: all-T proof from dynamical stability, the gap (n-1)/(2n), the adiabatic formula as a bound, instability of the published violation. PRD (regular article or short), or JHEP as a short paper; PRL unlikely. Not a breakthrough.

## Not checked
Step 5 (only 3 neutral spot checks, consistent). Functional-analytic details of self-adjointness at the BF bound. Exhaustive literature search.
