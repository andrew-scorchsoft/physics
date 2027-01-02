# Hostile referee report on "every weight-six solution is canonical, hence c_half = 0"
Written before opening a3/NOTE.md; comparison in the last section. Scripts here; engine for the algebra is a2's (not independent of a2).

## 0. What is false as stated
"S6=(S4,K)-g Delta K, hence the integral is unchanged" is **FALSE** as a general rule on this field space.
M={w != 0} -> M/U(1) is a nontrivial circle bundle, so the BV integral with a slice is only invariant when the slice is closed.

Bosonic counterexample (PROVED, toy_vortex.py): S=N^2/2+cT, F=0, K=c eps w* wbar* + N c c*. Then (S,K)-g Delta K = g N (up to sign).
Both ends have the *exact compact* U(1), K is polynomial, and yet int rho N != 0. So neither "canonical" nor "starts and ends strict" is enough.
Reason (Gysin): for a deformation that keeps T, the induced top form on M/U(1) is F_A ^ dh, whose integral is (Chern number) x [h].

What saves the real problem is structure the toy lacks: lambda, mu and F. See 1(d).

## 1. Gauge volume
(a) *Density and flux.* With one ghost c, the c-linear part of the QME says only that d_i(rho V^i)=0. Gauge fixing by chi(X)=0
(cbar, B and Psi=cbar chi) gives int rho delta(chi) V(chi), the flux of rho V through the slice. On a closed global slice the signed flux is
zero; "dividing by the gauge volume" means one crossing per orbit. T has no global section on M: arg(u.w)=const ends on the vortex u.w=0.

(b) *Effect of K_a=c eps w* wbar*.* S0 is unchanged; V -> T + a omega dS, and rho omega^{ij}d_jS ~ d_j(rho omega^{ij}). The change of flux
is exactly the boundary term int_{u.w=0} rho omega. PROVED, and checked numerically (0.45757430585 both ways at f=0.7).
Relative f^4 coefficient per unit a: u parallel F: 8/(3 sqrt(pi/2)) = 2.1277; u perpendicular F: 0; u averaged: 8/(15 sqrt(pi/2)) = 0.42554.
So 0.43 is an average over vortex positions. It is not gauge invariant and is not an amplitude. PROVED.

(c) *Correct prescription.* Sen, 2012.11624 (sect. 2 item 3, sect. 6.4) and 2101.08566 below (3.13), and SWY below (2.9): dtheta = J dtheta0, where
J is read from the transformation of a string stretched to a **spectator** brane, and one may add trivial symmetries when doing so (Sen's last
paragraph of 6.4 asks exactly our question). J is not always trivial: in Sen's 2d example it changes an amplitude. So J cannot be waved away.
In our language: use the slice arg z=const on M x C*, z the spectator. V = T_w + T_z + a omega dS + R z d_z. The bundle is trivial there, the slice is
closed, and (omega dS)(arg z)=0. Hence:
 - K_a changes nothing, for every F (PROVED);
 - K=kappa(X) c c* gives O0=g kappa and rate 1-kappa, which cancel (PROVED). Dropping J here would be a real error: N c c* would give relative 2.5532;
 - there is no strict-to-strict K with a nonzero integral: int rho kappa = int rho omega.dA = 0 since A=d arg z is flat (PROVED). The counterexample of
   section 0 disappears because K there makes T_z run at rate 1-N.
Equivalent partition of unity: f_a must be replaced by its BV-closed lift f_a + a c omega^{ij} d_i f_a X*_j. With the lift the patches sum to zero change.
With the bare f_a, which is no longer V-invariant, they give the vortex term.

(d) *Could the spectator rate itself move?* R must be a gh-1 cocycle of weight 2. The space is 7-dimensional (cN, c chi^2, c gamma lambda*, ...).
H^1=0 (rank 3+4=7), strict_scan.py. None of the seven contains F. So R=delta Lambda and is removed by z->z(1+Lambda).
For a real multiplet, a second D3 as spectator (w',mu' and antifields, bilinear in them, classical): H^0 at weight 6 = 0 (220 invariants,
ranks 51+169), spectator_coh.py. So the normalisation of the ghost by a D3-type spectator cannot carry a physical sqrt(g) term. Finite machine result;
spectator loops and D(-1)-type spectators not covered.
On a3's rank-one cone gamma=s t (cone.py): scalar-rate H^1=0 again and unprimed H^0=0 (agrees with a3), but the D3-spectator H^0 at weight 6 is **3, not 0**.
All three classes have a gamma^0 part that is exact, so they can be written with gamma^{>=1} only. They change neither the action nor the U(1) rate at gamma=0. No loophole found, but
"everything is empty on the cone" would be false once a spectator is added.
Without spectators: scanning all 30 gamma^0 generators, those that keep V=T form a 23-dimensional space and all have zero response, at F=0 and at generic F.
F on its own already forbids K_a: it leaves c(Fw)w*, which no other generator cancels.

(e) *Can c(lambda mu)w* be physical?* It can appear in an SFT effective action. It is removable, and by (c),(d) it cannot move a correctly divided amplitude.
Also, at fixed F with g->0 the vacuum is one orbit and ordinary BV perturbation theory with a local slice applies. If the vortex is kept away from
the vacuum its effect is O(exp(-F^2/2g)) relative (toy_vortex.py), so no term in powers of g can come from it. This is a check, not a proof for the F^4 coefficient.

## 2. Collective coordinates
Add rigid ghosts eps^{alpha A}, a^mu for the eight D3-preserved, instanton-broken charges and translations. Linear part: s theta=eps, s x=a+gamma theta,
s eps=0, s a=-gamma eps. (theta,eps),(x,a) are contractible pairs (Koszul), and the corrections raise weight. So K removes all dependence on theta,x,eps,a
from S6 order by order, field-dependent frames E,E' included. Equivalently (Frobenius) eight anticommuting charges with eps-shift of theta can be
straightened: Q theta'=1, Q X'=0, with the Berezinian in the density. PROVED given that these charges close with constant ghosts on the D3 vacuum.
Changes of variables have no boundary terms because w, not N, is the coordinate and the shifts are polynomial or nilpotent.
With photons the charge acts on (theta,X,Phi) together, and straightening gives density(theta',X';Phi)=density(0,X';e^{theta'Q+xP}Phi), so frames that depend on Phi are
covered too. "theta^8 saturating differently" is the derivative expansion of this exponential and nothing else.
Terms left with x*,theta* need the undotted index contracted, e.g. gamma gamma F x* x*. They are quadratic in antifields and vanish on x*=theta*=0. They do not mix into the
c-orbit, because x and theta are neutral and c acts on them only through R-type terms that (d) also excludes at this weight (no undotted-index-free candidate).
No relative-weight-2 effect found.

## 3. Hard photons versus constant F
(a) At four points ker(Qbar) is generated by q (kinematics.py: 4 per A). delta^8(q) then leaves the eta^0 term: four V+ photons in the theta-stripped density.
Undotted F is therefore never needed; it is the theta^4 descendant. Degree: 8 = 4 + 4, and the remaining p^4 needs two lambdatilde per leg and
no lambda. So any term with an explicit k.k, alpha' k^2 or form factor is p^10 or higher, or vanishes by k_i^2=0. A k with an open undotted index must pair with another k.
Lorentz invariants of weight (2,2,2,2): 3; S4-symmetric: 1, and it is K(s^2+t^2+u^2). So the p^8 contact coefficient is exactly the
constant-F (F.F)^2 coefficient, at every order in g at which the amplitude is analytic at p^8. PROVED under that proviso.
(b) Reducible/nonanalytic pieces. Use a=sqrt(g)A: disks carry 1/g, D3 propagators g, F weight 2.
 - D3 exchange between two w wbar clusters: (1/g)^2 g N^2=N^2/g. This is **leading**, one channel of the SWY w^4 disk, not a correction. With one external F it is F.M N/g, weight 6, inside S6.
   No pole in an external invariant: one photon has k^2=0, and the two-photon channel needs a charge-zero three-photon vertex, which vanishes in the abelian theory.
 - DBI F^4 with three external legs: F^3 f/g with f~M: weight 8, relative g. Its pole needs the charge-one two-point function at q=-k4: p^4 p^6/p^2=p^8, so it does have
   the right degree, but it is relative g and vanishes on shell after delta^8. With two external legs: weight 8 again.
 - F^2 without w (closed exchange, unmarked annulus): g^0 F^2, weight 8, relative g. F g alone has weight 6 but is a triplet.
 - Massless D3 loop on one cluster: gN, chi^2 N^2/... , weight 6, inside S6.
 - Cuts: (charge 0, >=p^4)x(charge 1, >=p^8)x phase space p^0 >= p^12; bulk cut p^2 . p^4 . p^6 log = p^12 log. No log at p^8.
So D367 section 1 survives. Its weak point is not the algebra but the assumed analyticity and the use of a small-k expansion at fixed power of sqrt(g).
(c) D367's remark that mixed annuli carry sqrt(g) is right: gN is in S6 and must be treated with J, not alone (see 1(c), 2.5532).

## 4. Verdict
c_half=0 stands **conditionally**. The quoted inference "canonical, hence zero" is invalid by itself and must be replaced by: canonical on the space with a charged spectator,
where the slice is global. Remaining assumption: the string light effective action, including the measure and the rule for dividing by the gauge volume, is a polynomial
(integer powers of g) solution of the QME with constant gamma and inert F, that differs from S4 only at weight 6 by terms in the a2 ansatz, and its gauge volume is defined by the
charge rate on a spectator (Sen), extended to this order. Nothing here derives that from string field theory.

## 5. Comparison with a3/NOTE.md (read after sections 0-4 were written)
- Sec. 1(e), 5: a3 takes the amplitude to be int a(X) rho with sX=c a(X) T X+.... **This is incomplete.** For K_a, V-T contains c(Fw)w*, c(lambda mu)w*, which are not
  a multiple of T, and even the part N T is ambiguous: with F=0 in the bosonic model it is both a trivial symmetry and a rate. "a(X)" read from w would be 1+N and give a wrong
  shift; read from a spectator it is 1. So (e) needs the spectator definition (or "first bring V to T by a trivial symmetry with F on"). Sen 2012.11624 sect. 6.4 supports this.
- Sec. 5 claim that the two parts cancel for c*c f(X): agree, and reproduced with another engine for f=chi^2 and N (strict_scan.log).
- Sec. 4, D367 sec. 1: agree that Qbar kills the density only modulo total charges; harmless with delta^8(q) delta^4(P). Agree on weight >=4 for source renormalisation and on p^12 for cuts
  (counted here, no graph computed).
- Sec. 4 straightening: same argument as section 2. I add that the frame may depend on the photons.
- Sec. 7: H2 should be restated as above. H4 (no zero-momentum obstruction), H7 and H8 remain the physical inputs; I did not test H4 or H8.
- Independence: my algebra scripts use a2's engine, so they share its S4, signs and weights. The toy integrals and kinematics are separate.
