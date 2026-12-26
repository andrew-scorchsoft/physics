# Prior art for CLAIM.md and CLAIM2.md (AI search, 26 Dec 2026)
"Read" = I opened the text at the cited place. Coverage: arXiv API abstract queries (q1-q3.txt), 9 web searches, citation trails. No INSPIRE full text or citation graph. A miss is not proof of novelty.
Two small calculations of mine are marked CALC (scripts dt.py, gn.py); AI-derived, unreviewed.

## (a) v_B versus c_s
- Roberts-Swingle 1603.09298 (read): "As necessary for vB to be an upper bound on operator growth, we find vB >= vs for CFT"; for z>1 sound must vanish at least as fast as v_B. v_B for hyperscaling violation, eq 7.
- **Lucas 1710.01005 eq (4) (read): "we conjecture that vs <= vB"**, argued from the light cone of the retarded function at small N. Same paper: "A puzzling feature of many holographic models is that vs often appears to be much larger than vB", and it proposes v_LC=max(vs,vB), eq (16).
- Amrahi-Asadi-Taghinavaz 2305.00298 (read): v_B^2>=c_s^2 at every point for 1RCBH and "every black hole solution" of AdS5-RN; says the relation should be studied "by mathematical arguments". The RN half is false (v_B->0 at extremality, c_s^2=1/3; kill/report.md sec 4).
- Giataganas et al 2509.15021 (read, sec 3.4): "In a homogeneous, isotropic relativistic theory, one typically finds vB >= cs"; c_s>v_B "not fundamentally inconsistent". Uses it as a constraint, no proof.
- Holographic QCD comparison 2505.15357 (read): notes similar thermal profiles of v_B and c_s and says the reason is not known.
- Grozdanov 2008.00888 eq (14), sound section (read): bounds v_s by lambda_L, |zeta_0| and the univalence map. For maximal univalence omega=+-v_B q, so v_s=v_B. Also a sufficient condition for 0<=v_s<=1/sqrt(d-1). Conditional on univalence, not on stability; no v_B>=c_s. Follow-up 2205.06076.
- Grozdanov-Schalm-Scopelliti 1710.00921: pole skipping lies on the sound dispersion curve. No inequality.
- Baggioli-Li 2005.06482 (read): translations broken spontaneously, sound tends to a constant and v_B->0 at low T. So v_B>=c_s fails there.
- Yang-Yuan 1705.07587 eq (27) with v_B formula gives exactly c^2_s0=2v_B^2-1 [my algebra]. This is the "(1+c_s^2)/2" relation which kill/report.md calls a false strengthening. It is exact in potential-reconstruction models if one follows their convention.
- NOT FOUND: any proof of v_B>c_s from stability, or a margin such as v_B^2>=c_s^2+(n-1)/(2n).

## (b) c_s^2 <= 1/n
### Proofs and partial proofs
- Hohler-Stephanov 0905.0900, Cherman-Cohen-Nellore 0905.0903 eqs (6)-(7) (read): leading order at high T, single scalar. CCN conjecture: high T, all 4D theories with duals, "at least for energetically stable systems" at zero chemical potential. HS argue positive trace anomaly from stability (Gamma double-prime > 0), not the sound bound.
- Gubser-Nellore 0804.0434 eq (18) (read): adiabatic APPROXIMATION c_s^2 ~ 1/3 - V'(phi_H)^2/(2V(phi_H)^2). **This is identical to (1-u_h)/n.** So the kill/report.md inequality n c_s^2<=1-u_h says: the Gubser-Nellore approximation is a strict upper bound on stable branches. I found nobody saying so. CALC gn.py, V=-12cosh(phi/2), n=3, 8 rows: c_s^2 below (18) in every row, e.g. .304226 v .306639, .258350 v .260830. This is the best way to present Claim 2's neutral corollary.
- **Yang-Yuan 1705.07587 eqs (27)-(31), Summary (read): "We also proved that c_s^2<=1/d for all temperature and chemical potentials (at least for d<=7)".** A published claim of an all-temperature proof. Must be cited. Weakness (my reading): the warp factor w(z) is held fixed as z_H varies while V in eq (17) contains g, hence z_H and mu. So derivative (22) moves between different bulk theories. At finite mu it is also in tension with the violation reported in 1609.03480.
- Lu-Lu-Yang 2610.35264 (26 Oct 2026, read): conjecture C_Q<=(d-1)S, eq (3.11), "NEC => ...", proved only for g_tt g_rr=-1; eq (1.8) d(E-E0)>=(d-1)TS proved from NEC (App A), which is H>=1. At zero charge (3.11) reads c_s^2 >= 1/n, THE OPPOSITE SIGN to Claim 2. It is restricted to source-free asymptotics (A.2). There, neutral stable branes are Schwarzschild and both are equalities. Applied to sourced flows (3.11) would be false (gn.out). Earlier: Lu-Lu 2507.17812.
- NOT FOUND: proof from stability, second variation of mass, Friedman or Hollands-Wald argument.
### Violations, checked against "neutral, two-derivative, homogeneous-stable"
| case | c_s^2>1/n? | consistent? |
|---|---|---|
| Buchel-Pagnutti 0904.1716 (neutral, AdS4, two scalars) | yes in exotic hairy phase (reported in 0905.0903 ref 17, 1609.03480 fn 1) | yes: 1010.5748 finds unstable mode at q=0 with positive specific heat (read) |
| **Anabalon-Andrade-Astefanesei-Mann 1702.00017 eq (30), fig 2 (neutral, AdS5, double trace)** | yes, up to ~.47; "first example of the violation ... with an everywhere positive convex energy functional" | yes by CALC dt.py: all 30 branes scanned have exactly one homogeneous negative mode by a Sturm/Robin test. They did not test dynamics. 1707.00521 and 2101.01892 repeat the violation without this caveat |
| Exotic RG flows 1805.01769 sec 4 (read) | c_s^2 up to +infinity on one branch | yes; authors say "most probably" unstable. Claim 2 would prove it |
| Hoyos et al 1609.03480 eq (3.76), 1707.00521 | yes | finite density, outside neutral statement |
| Holographic solids 2005.06482 | longitudinal sound always above | axions depend on x: outside class. Stiffness obeys bound for N>3/2 |
| Sakai-Sugimoto, D5-D5 etc., Lifshitz (listed in 1609.03480) | yes | no AdS UV, or finite density, or non-relativistic |
| Conformal order 2011.11509 (neutral, source-free) | equality 1/n | u_h>0 then violates n c_s^2<=1-u_h, so unstable: a two-line proof of a known result |
No stable neutral two-derivative counterexample found.
SCOPE: CLAIM2 assumes 0<s<d/2 and a fixed source, so mixed and double-trace conditions (1702.00017) are formally excluded. The zeta=1 argument needs only that phi(b) is frozen while b_h moves, which keeps ANY boundary condition on phi and leaves the W term constant. So the neutral bound should extend to them. Write this out; it turns a referee objection into a result.
Related: Gursoy-Jansen-van der Schee 1603.07724 (read): neutral single scalar, zero-momentum instability with positive specific heat and positive c_s^2, full nonlinear evolution. Good independent test of n c_s^2<=1-u_h; I did not run it.

## (c) Variational formula for c_s, specific heat, d^2 eps/ds^2: PARTLY KNOWN
- **Schiffrin-Wald 1310.5117 eqs (12)-(15), (20)-(21) (read).** B=d2M-T d2S-Y d2X. Lemma: B(family tangent, any delta)=T' dS+Y' dX. For a trial t with the same dS,dX as the true tangent tau, bilinearity gives at once
  T'S'+Y'X' = B(t,t)-B(t-tau,t-tau) <= B(t,t) if B>=0 on dS=dX=0.
  This IS Step 1 in abstract form. They use it for turning points and do not state the inequality or mention sound. So claim only: explicit planar form n c_s^2<=1+E/(nC_0), and its use for transport and chaos.
- Hollands-Wald 1201.0463 (canonical energy = second variation), Green-Schiffrin-Wald 1309.0177. Buchel hep-th/0507275: c_v<0 implies imaginary sound.
- NOT FOUND: minimax or variational formula for holographic sound speed itself.

## (d) Sharp or exponential lower bound on v_B from thermodynamic data: NOT FOUND
Nearest: upper bounds (Mezei 1612.00082; Feng-Lu 1701.05204), v_B>=v_E (Mezei-Stanford 1608.05101), diffusion bounds. 1711.09749, 1805.05351 and similar bound diffusion or complexity, not v_B.

## Verdict per claim
| claim | verdict |
|---|---|
| CLAIM A exponential bound | NOT FOUND |
| CLAIM B sharpness, extremal profile | NOT FOUND |
| CLAIM C infimum zero for a>=1 | NOT FOUND |
| (upper half v_B^2<=(n+1)/(2n)) | KNOWN |
| CLAIM2 Step 1 | PARTLY KNOWN (Schiffrin-Wald lemma) |
| CLAIM2 bound (U) | NOT FOUND |
| corollary neutral c_s^2<=1/n on stable branches, all T | statement CONJECTURED/claimed (CCN; Yang-Yuan); proof from stability NOT FOUND => PARTLY KNOWN |
| corollary n c_s^2<=1-u_h | formula KNOWN as approximation; as bound NOT FOUND |
| corollary v_B>c_s, neutral class | statement KNOWN as conjecture (Lucas eq 4; Roberts-Swingle; 2305.00298); proof and margin NOT FOUND => PARTLY KNOWN |

## Published statements the claims contradict or correct
1. 1702.00017 (and 1707.00521, 2101.01892): neutral violation presented as physical. Unstable by CALC.
2. 2610.35264 eqs (3.11),(3.20): opposite sign if extended to sourced flows. Not contradicted inside its stated source-free class.
3. 1705.07587: finite-mu half is in tension with 1609.03480 (scalar charge q=1e-5 there); mu=0 conclusion agrees, proof is not for a fixed theory.
4. 2305.00298: RN statement false (independent of the claims).
5. 1701.05204 eq (1.7): see lit/report.md (d).

## Must cite
0905.0903, 0905.0900, 0804.0434, 1705.07587, 1702.00017, 1609.03480, 1707.00521, 0904.1716, 1010.5748, 1603.07724, 1805.01769, 2610.35264, 2507.17812, 2005.06482, 1710.01005, 1603.09298, 2305.00298, 2509.15021, 2505.15357, 2008.00888, 1710.00921, 1310.5117, 1201.0463, 1309.0177, hep-th/0507275, 2011.11509; plus from lit/report.md 1612.00082, 1701.05204, 1608.05101, 2612.01537, 2204.12239, 2302.04654, 1008.1581.

## CALC details and limits
dt.py: n=3, potential (31) of 1702.00017 in the brief's normalisation, phi_h .1-6. Family tangent at fixed b_h gives chi0~b^2(-a0 ln b+b0). With b.c. beta=lam alpha: stable iff chi0 nodeless and lam>b0/a0. For phi_h<=3.5 the Robin test fails. For phi_h>=3.75 a0<0, so chi0 has a node at ln b=b0/a0 ~ -360 to -1250 (analytic, beyond the grid). Separately c_s^2>(1-u_h)/3 in all rows, which by itself implies instability if Claim 2 is right.
My c_s^2 tends to .467 as phi_h->0 (onset of the branch at finite T), whereas the paper says the conformal value is recovered at small alpha. Unresolved; do not quote either as settled.
gn.py also shows (U) and (n-1)/(2n)+c_s^2 below v_B^2 in all 8 rows; v_B^2 is also above (1+c_s^2)/2 there.
