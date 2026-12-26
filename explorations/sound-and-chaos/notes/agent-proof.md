# Energy functional, static solutions, v_B and Fisher information
AI-derived, unreviewed. Labels: PROVED (derivation below, given stated hypotheses), NUMERICAL, CONDITIONAL (needs the holographic dictionary), FALSE.

Notation as in BRIEF.md: d=n+1, e=b phi_b, u=|e|^2/(2n), q=exp int_0^b u/b, r=qf/b^d, v=qf, X=U+Q^2b^{2n}K/2.

## Hypotheses
(H1) neutral scalars, two derivatives, Z>0, C^2 couplings along the profile, homogeneous isotropic sector.
(H2) slice with K_x^x=0 (contains the time-symmetric case K_ij=0), area radius 1/b, 0<b<b_h, r>0 there, r(b_h)=0 simple.
(H3a) fast: phi-phi_UV=O(b^{d/2+eps}) with derivatives, same for variations; or
(H3b) marginal: Delta_- in (d/4,d/2), no cubic coupling, no logs, phi=al b^{D-}+be b^{D+}, be=W'(al), W homogeneous of degree d/D-. (n=2, D-=1, W cubic is Gubser-Rocha.)

## 1. Formula (*)  PROVED, symbolically checked n=2,3 (sym.py: residual 0 against G_munu-T_munu, two scalars, flux, time dependence)
Write the slice metric B^2db^2+b^{-2}dx^2 and DEFINE r by B^{-2}=b^2 P, P=r q b^d. Then R_slice=n b P_b-n d P, and K^2-K_ijK^ij=0 because only K_b^b is nonzero. With Pi=normal derivative of phi, the Hamiltonian constraint is
   n r_b=[X+|Pi|^2/2]/(q b^{n+2}).      (1)
It is linear in r. r(b_h)=0 and C_0/d=lim(q b^{-d}-r) (since f=1-C_0b^d/d+..) give, for Pi=0,
   C_0/d = q_h/b_h^d + int_0^{b_h}[X/(nq)+(d-u)q]b^{-d-1}db.     (2)
(2) converges for H3a and H3b. Under H3a it reduces to (*). For H3b (*) itself DIVERGES (integrand coefficient D-(D--d/2)al^2/(2n) b^{2D--d-1}); (2) must be used.
Energy density: the boundary term gives A eps=(n/d)C_0 for H3a,H3b. For a non-marginal W it is A eps=(n/d)C_0+(D+-D-)[W-(D-/d) al.be]; nC_0/d alone is then not the energy.
Moving data: Pi^2 only adds a non-negative term, so at fixed b_h,Q,phi time-symmetric data have least energy.

## 2. Critical points and second variation  PROVED
First variation. l=delta log q, l_b=e.chi_b/n. Integrate by parts using r(b_h)=0:
   delta(nC_0/d)=int EL.chi db + boundary(b=0),   EL=grad X/(q b^{n+2})-(r e)_b.     (3)
No horizon term appears although chi(b_h) is arbitrary: every horizon boundary term carries r(b_h)=0.
Boundary at 0: zero under H3a. In general it is ((D+-D-)/d)[D- al.dbe-D+ be.dal], zero exactly when be=W'(al) with W of degree d/D-.
Critical <=> EL=0, the static scalar equation. Then C:=-(b r_b+(d-u)r) satisfies f_b=-Cb^n/q identically and, using EL=0, C_b=-Q^2b^{n-2}K/q. So the critical points are exactly the static solutions with horizon b_h, flux Q and this boundary condition (regular horizon, C_h>0). At fixed phi, d(A eps)=-n(C_h/b_h)db_h+mu dQ, i.e. d eps=T ds+mu d rho.
This is a sector version of the Sudarsky-Wald extremal-mass theorem (cited as such in Hollands-Wald and Hertog-Hollands hep-th/0508181 App. B); NOT new as a principle. Mass at fixed horizon radius as an effective potential in al is also known (Battarra 1110.1083 Sec 1-2 and refs).

Second variation. At a critical point (1) gives delta r=r(e.chi/n-l) [same ODE, both vanish at b_h]. This is also the integrated momentum constraint. Substituting,
   delta EL = -(b r chi_b)_b+[Hess X/(q b^{n+2})-(r e e^T)_b/n]chi = L chi,
so for EVERY admissible chi, parallel to e or not, vanishing at the horizon or not,
   (n/d) C_0''=int chi.L chi db = E[chi].     (4)
Under H3b, L chi is the differential expression (equivalently the form with its Robin term), and the path must preserve be=W'(al) to second order.

NUMERICAL. charged.py: exact charged two-scalar backgrounds, n=2 (H=1.65) and n=3 (H=1.18), chi including transverse and nonzero-at-horizon. |ratio-1|<1e-12, first variation <1e-12. gr.py: Gubser-Rocha a=0.5 and 3. C_0 reproduced to 1e-19; bc-preserving paths (n/d)C_0''-E=1e-13, 1e-11. Straight path phi+eps chi violates the condition at O(eps^2) and misses by exactly the predicted -(2/3)al be (-0.015625, -3.375).

## 3. v_B bound from (4)  PROVED under H3, d^2C_0>=0
C_0'' along phi(b(1+eps eta)) has chi=eta e. (7) of Gravity 05: e.Le=-n[C(n-1+u+w)]_b, so
   E[eta]=int eta^2 e.Le + b r|e|^2 eta_b^2.
eta^2=f, f_b=-Cb^n/q. One integration by parts (boundary value n(n-1)C_0 at b=0, zero at b_h) gives
   E=n(n-1)C_0+n int f_b C(n-1+u/2+w)db.
Put R=-b f_b=Cb^d/q. Then (CR)_b=-f_bC(d-u-2w), R_h=delta=2n v_B^2, so
   E/(n C_h)=(n-1)H+delta/2-(3n-1)J/2,  J=int C(-f_b)db/C_h>=1.
E>=0 and J>=1 give v_B^2>=(n+1)/(2n)-((n-1)/n)mu rho/(Ts).
NUMERICAL: identity with E replaced by the numerical C_0'': two fast charged backgrounds agree to 3e-8 (vb.py); Gubser-Rocha E/C_h=3a^2/(4(4+a)) to relative 1e-8 (gr.py).
Only one trial direction is used, so C_0''>=0 is needed only along the reparametrisation eta=sqrt f.
Nonperturbative corollary (PROVED): if a static solution minimises C_0 at fixed b_h,Q, comparison with constant phi_UV gives C_0<=d b_h^{-d}+d Q^2K_UV b_h^{n-1}/(2n(n-1)). For Q=0, q_h>1 gives C_0=d/int_0^{b_h}(b^n/q)>d b_h^{-d}: a neutral hairy brane is never the minimum.

## 4. Canonical energy and Fisher information
PROVED (classical).
(a) In the gauge delta h_xx=0,K_x^x=0 the gravitational symplectic potential pi^{ij}delta h_ij vanishes identically (pi^{bb} is proportional to K_x^x). The Maxwell part vanishes at fixed Q. So the pulled-back symplectic form is (1/A)int delta p.delta phi, p=sqrt(h)Pi.
(b) nC_0/(dA)[phi,p] at fixed b_h,Q is the Hamiltonian. Quadratic part (1/2A)int[chi.L chi+|chi_t|^2/(b^n v)], reproducing L chi=omega^2 chi/(b^n v).
(c) Hence W(delta,L_t delta)=(1/A){E[chi]+int|chi_t|^2/(b^n v)} per unit volume. So E/A IS the Hollands-Wald canonical energy, for time-symmetric homogeneous perturbations with delta A=delta Q=0. For general data it is only the potential part. Consistent with their (47), E_can=delta^2M-(kappa/8pi)delta^2A, because the area and charge are fixed to all orders. Hollands-Wald state it for vacuum, asymptotically flat; here it is derived directly in this sector, so no transfer theorem is needed. H3b includes the W term.
It is not the second variation of mass in general: that equality needs delta^2 A=delta^2 Q=0. The surface held fixed is the EXTREMAL surface b_h (K_ij=0,b_l=0), not the perturbed event horizon.

CONDITIONAL: beta E/A=Fisher information density. Needed:
 1. State family. rho_eps=reduced state on one boundary of a two-sided state whose classical data are phi_eps on the right. Left may be unperturbed if chi vanishes near b_h; sqrt f e is a form limit of such data (cutoff cost exponentially small), or extend it as an odd function of proper length. Exterior data ALONE do not fix the fine-grained entropy: a one-sided (pure-state) completion has S=0, so D/V=s even at eps=0.
 2. Existence of CFT states with these data. Marolf et al 1709.10101 give "evidence" at linear order in sources only. Not a theorem.
 3. sigma=exp(-beta(H-mu N))/Z, grand canonical, H including W. Then D=beta(dE-mu dN)-dS is exact. dN=0 since Q is fixed.
 4. Entropy. b=b_h is extremal for every eps, and minimal on its slice (projection to x; b<=b_h). With null energy condition and Wall's maximin=HRT theorem (1211.3494 Thm 15, under its hypotheses) it is the HRT surface. So S is fixed exactly at order N^2, for finite eps. The next term, bulk entropy, is O(N^0) and is NOT shown fixed: the metric changes at first order in eps.
 5. Order of limits: volume, then N to infinity at fixed eps, then eps to 0. Result: D/V=beta(eps[phi_eps]-eps[phi]) + O(N^0), F=D''/V=beta E/A.
 6. Meaning of F: the Hessian of relative entropy, i.e. Kubo-Mori metric, not the SLD Fisher information of metrology (which is <= F). 1508.00897 uses d^2/d lambda^2 in (4) and half of it in (13); the brief uses the full Hessian.
1508.00897 proves the vacuum-ball case and says of black holes "It would be interesting to understand whether in these cases also canonical energy may be identified with Fisher information", so it cannot be cited for this case. For the full Gibbs state, items 3 and 4 are an elementary replacement.
With 1-5, E=A T F and 2n v_B^2=(3n-1)J-2(n-1)H+(2/n)F/s, F taken for the family phi(b(1+eps sqrt f)).

If the brane is not the dominant saddle: sigma is dual to another geometry, so D is not beta E and D>=0 says nothing about E. E>=0 is then only linear stability. A metastable brane state sigma_meta might have a boost-generated modular Hamiltonian on its code subspace, giving the second-order statement by JLMS; that is a CONJECTURE here. Conversely E<0 for one trial excludes the brane as the Gibbs state: neutral hairy branes under H3 are never Gibbs saddles (energy lower at the same entropy). Entropy version already in Herzog-Stergiou, per Gravity 05.
Dominance implies E>=0 AND the full Hessian of eps-Ts-mu rho in (b_h,Q,phi) >=0, i.e. also thermodynamic convexity. So "Gibbs" is a stronger hypothesis than homogeneous stability, and the v_B bound needs only the latter.

## Errors or gaps in the brief
- (*) is wrong (divergent) for alternate/mixed scalars; use (2).
- "fixed horizon area" must read "fixed extremal surface area"; "fixed entropy" is leading order in N and needs the two-sided completion.
- "If dual to the Gibbs state" is dominance, not stability.
- The Fisher line re-expresses the algebraic identity; it gives no v_B constraint beyond E>=0. F depends on the profile, so it is not an independent measurement.
- eps=nC_0/(dA) fails for sources or non-marginal W.
