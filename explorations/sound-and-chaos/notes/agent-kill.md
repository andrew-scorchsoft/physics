# Prosecution report: is there a general lower speed limit on scrambling?

Verdict. The slogan "a system in true thermal equilibrium cannot scramble arbitrarily slowly, by an amount fixed by thermodynamics" is FALSE. It already fails inside two-derivative holography, at zero charge, in stable textbook solutions. One hypothesis of the original bound (no scalar source) can be removed if the sound speed is added to the thermodynamic data. That replacement is the best survivor and it is still a statement about one class of gravity duals.

Notation: n planar directions, d=n+1, H=(eps+P)/(Ts)=1+mu rho/(Ts), J>=1 as in the brief. OLD bound: vB^2 >= (n+1)/(2n) - ((n-1)/n)(H-1).

## 1. FALSE outside the hypotheses (two-derivative)
| case | result | source | status |
|---|---|---|---|
| Sourced neutral scalar, z=1 hyperscaling violation (theta<0) | vB^2=(n+1-theta)/(2(n-theta)); D2: 5/7<3/4, D4: 3/5<5/8, limit 1/2 | vB: Roberts-Swingle 1603.09298 eq 7 (read). Dp values of theta: memory | kills OLD at mu rho=0 |
| Asymptotically AdS4 flows, U=-6cosh(phi/sqrt3), Delta=2 source | vB^2 from .748 down to .669, all pass homogeneous test | flow.py | kills OLD |
| Linear axions, n=2, rho=0 | vB^2=pi T/r0=(3-a/2)/4, a=k^2/r0^2; ->0 as T->0 | Blake 1604.01754 eqs 2.2-2.10 (read) | kills any floor from T,s,mu,rho |
| Magnetic field, n=2, rho=0 | vB^2=3/4-B^2/16 (r_h=1) ->0; violation starts at arbitrarily small B | Blake-Davison-Sachdev 1705.07896 (read); 1905.07684 app. (read) | kills OLD as written; new form with P_perp holds |
| Magnetic brane, n=3 | transverse vB=2 pi T/(3^{1/4} sqrt B)->0, parallel ->1 | 1805.05351 eqs 25-26 (read) | kills OLD and the upper bound (parallel) |
| Anisotropic sourced | vB_par ->0 in the IR; vB_perp^2 can exceed 2/3 | Giataganas-Gursoy-Pedraza 1708.05691 (read) | kills both |
| Lifshitz z>1 | vB ~ T^{1-1/z} ->0 | 1603.09298 eq 10 (read) | kills if neutral |
| Near-extremal charged | vB^2 ~ T, but mu rho/(Ts)->infinity | RN exact | OLD true but empty once mu rho/(Ts)>(n+1)/(2(n-1)) |
| Charged scalar (superconductor), unsourced, n=2, m^2=-2, probe order 1/q^2 | R=(3/4-vB^2)/[(1/2)mu rho/(Ts)]: 3/8 at Tc (RN), falling to .14 (Delta=1), .04 (Delta=2) | sc.py | NOT killed; OLD holds with growing margin |
| Boosted equilibrium exp[-beta(H-vP)] | upstream front (vB-v)/(1-v vB)=0 at v=vB | kinematics | law needs the rest frame |

Axions in closed form: with P_perp=<T_xx>, vB^2=3/(2(3-H)), H=(eps+P_perp)/(Ts) in (-inf,1]. So even that thermodynamic datum gives no positive floor.
Inside the ORIGINAL neutral class there is no content: stability forces the scalar to vanish, so vB^2=(n+1)/(2n) exactly.

## 2. Higher derivative
Gauss-Bonnet, neutral, n=3: vB^2=(2/3)(1+sqrt(1-4 lambda))/2 (1409.8180 eq 29; 1811.09641 eq 2.12; read). Causality window -7/36<=lambda<=9/100 (0906.2922 eq 4.2, read): vB^2 from .778 to .600, against 2/3.
Any lambda>0 violates the bound with H=1 and cs^2=1/3 unchanged. This sign is realised: the N=2 Sp(N) theory has c>a and vB=sqrt(2/3)(1-1/(16N)) (1811.09641 eq 2.13; 0812.2521 sec 2-3). So OLD and NEW are both FALSE at order 1/N in a consistent CFT; no order-one failure shown (finite lambda needs higher spins, 1407.5597).
N=4 SYM: vB=sqrt(2/3)(1+23 zeta(3)/(16 lambda_t^{3/2})) (1811.09641 eq 3.15). This respects the lower bounds and breaks the UPPER bound.

## 3. Non-gravitational
- SYK chain (1609.07832 eq 5.9, read): vB^2=2 pi D T, D independent of T, rho=0. vB->0. A lattice, momentum not conserved.
- Critical O(N), 2+1 (1703.02545, read): vB/c ~ 1 with ~10% numerical error, lambda_L ~ 3.2T/N. Above 3/4. Rate is parametrically slow, so only a SPEED law was ever possible.
- Same model, gapped phase (their estimate): vB ~ sqrt(T/mu) ->0, neutral, relativistic, translation invariant. Kills every order-one law for relativistic thermal states unless it contains cs or T/m.
- Weakly coupled matrix phi^4 (1512.07687) and Gross-Neveu (1805.12299): I found no vB value in either text. No claim.
- 1+1 CFT: large c gives vB=1 (1412.5123, read); n=1 makes the formula say vB=1 for all states. The Ising CFT in that paper shows no such scrambling, so the statement has no content for integrable models. Free fields likewise.

## 4. The shock formula
2n vB^2=C_h b_h^d/q_h agrees with vB^2=4 pi T/(n h'(r_h)) (h=b^-2, dr=-db/(q b^2)) and reproduces the axion, dyonic, HV and Dp results. Correct for isotropic two-derivative gravity with minimally coupled matter. Wrong for Gauss-Bonnet (extra factor) and for anisotropic states (direction dependent, 1705.07896 B.10-B.11).
Possible slip in 2305.00298 (see C07 in CLAIMS.md for the checked version): it claims vB^2>=cs^2 for ALL AdS5-RN. Its own eqs 60-61 give vB^2=(2/3)(1-M/(2 r^4)), not (1-M/(4 r^4)); vB^2->0 at extremality, so the claim is false.

## 5. What survives
### Identity (derived below; numerically confirmed)
Same action as the brief, any fixed homogeneous scalar source J, b phi_b ~ b^s with 0<s<d/2. Let cs^2=dP/d eps at fixed s/rho and J. For every zeta with zeta(0)=1 and zeta-1 source preserving, let F[zeta] be E of the profile zeta e. If E>=0 on source-preserving variations,
   n cs^2 <= 1 + E[zeta]/(n C_0),
with equality for the true family tangent (the minimiser).
Derivation. Along the adiabat take delta ln b_h=1, delta ln Q=-n, chi=(zeta-1)e. Second variation of the brief's functional (*):
 no-chi part: dC_h(d-u_h-w_h)+2nd(C_0-C_h); cross part: -2d int (zeta-1)[C(n-1+u+w)]_b; quadratic part (d/n)E[zeta-1].
 These sum exactly to d^2 C_0+(d/n)E[zeta]. The first law makes the true value nd C_0(1+cs^2). True = trial minus E[trial-true] <= trial.
### Theorem candidate (NEW)
Take zeta=sqrt f (allowed: sqrt f-1 ~ b^d) and the brief's value of E[sqrt f]:
   vB^2 >= (3n-1)J/(2n) - (1-cs^2)H >= (3n-1)/(2n) - (1-cs^2)(1+mu rho/(Ts)).
 - Unsourced: cs^2=1/n, returns OLD exactly.
 - Neutral, sourced: vB^2 >= (n-1)/(2n)+cs^2. With cs^2>=0 this is an absolute floor (n-1)/(2n), and vB>cs for n>=2.
 - Taking zeta=1 (chi=0) instead: cs^2 <= 1-(n-1+u_h+w_h)/(nH). Neutral: n cs^2 <= 1-u_h <= 1. Charged: cs^2<1. Consistent with Cherman-Cohen-Nellore's conjecture (0905.0903) and with 1609.03480's remark that the known zero-density violation is unstable.
 - n=2 with magnetic field: replace K by K+B^2 Z/Q^2, P by P_perp, and cs^2 by dP_perp/d eps at fixed s/rho and s/B.
Status: derivation by hand by one AI agent, NOT REVIEWED. Independent shooting check, n=2, m^2=-2, 33 rows (13 neutral, 20 charged, 4 of them dyonic; flow_neutral.out, flow_charged.out): finite-difference cs^2 equals the minimised formula to about 1e-5 in 25 of the 27 rows with no negative mode. The other two: one neutral row sits next to a turning point (-2.049 v -2.046), and in the stiffest dyonic row (cs^2=.217 v .273) e most likely changes sign, so zeta*e no longer contains the true tangent and the formula is only an upper bound, as observed. NEW and the sound bound hold in all 27; NEW fails in 5 of the 6 rows that do have a negative mode. General n checked at weak source for n=2,3,4 to 0.3% (ncheck.py).
The E>=0 test covers only variations along e, so passing it does not show a row is fully stable.

### FALSE strengthening
vB^2>=(1+cs^2)/2 is an equality for z=1 hyperscaling-violating branes, holds at leading order for every tested relevant source (pert_source.py), and holds when u is monotone. It is false in general: a reconstructed n=3 stable flow has vB^2=.65932 < .66009 (bump.py, conv.py; grid converged).

## 6. Strongest conjecture not killed, and tests
C1 (gravity). NEW, extended to minimally coupled charged scalars. Decisive test: fully backreacted charged-scalar flow with a source, near q^2 where backreaction is order one; compute vB, H, cs; one stable violation kills it. Status CONJECTURE; probe limit supports the unsourced case only.
C2 (field theory). For isotropic, translation-invariant, relativistic states at zero density and zero field, vB>=cs. Survives: the gravity class above, Gauss-Bonnet with n>=3 (equality at n=3, lambda=1/4), critical O(N). Fails with charge (RN). Test: vB/cs in the gapped O(N) phase at T<<mu, where both scale as sqrt(T/mu) and only the coefficient decides (cs^2=2T/mu for a dilute 2d gas: textbook). C2 has no derivation. Prior mention of vB>=cs for CFTs: 1603.09298.
Neither is a general law of thermal equilibrium.

## 7. Notes on the brief
- It omits the key hypothesis: sqrt(f) e must preserve the boundary condition. Sourced scalars are outside OLD.
- The unsourced neutral statement is an equality, not an inequality.
- "C_0/C_h=1+mu rho/(Ts)" needs P_perp with a magnetic field, and C_0 diverges with axions.
- I did not test the Fisher-information identification.
