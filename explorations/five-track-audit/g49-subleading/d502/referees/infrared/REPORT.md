# b1 hostile referee report (written before opening a3)

**Verdict.** The claim as worded is FALSE at *leading* weight. It is repaired by one extra zero-momentum closed insertion. After the repair I found no surviving obstruction and no log at relative weight 2. The repaired statement is derived under named assumptions, it is not PROVED.

## 1. The break: constant gaugino class of the D3 (leading weight)
Two insertions with zero momentum, gamma (common dotted supercharge U) and constant F, meet on the D3 disk with no D(-1) boundary. [Lambda;F]_o has open ghost number 2-n=1 and is the constant D3 gaugino state (F.gamma), dotted, in the 4. It is a nontrivial p=0 class. b0/L0 does not see it: b0 kills it, Q kills it at p=0. So 1-P0 fails on the state itself, although P0 has measure zero in every momentum integral. The correct identity is

    1/2 (S,S) - g Delta S = (F.gamma)^{adot A} dS/d(lambda_D3)^{adot A}|_{p=0}   (up to sign convention)
                          = (1/g) c (F s)_a t_A (wbar^a mu^A + w^a mubar^A) + higher weight.

Weight: -1/2+2+1+3/2 = 4 over g, i.e. leading, not subleading. Checked exactly on the leading action with auxiliary D (check_flux_class.py): Q_U S0=0 at F=0, residual exactly this term at F!=0. No local F-linear gamma-free counterterm other than F wbar w itself exists.

Repair: insert also the closed state for the charge V broken by the D3 with parameter gamma'=-F.gamma+..., that is U'=U+M(F)V. V shifts lambda_D3 by a constant (cancelling the class) and shifts lambda on the D(-1). Then Q S_F=0 exactly. Equivalent fix: keep lambda_D3 constant as a source and let the source vary (then F and its multiplet are not inert). V-closure: {U,V} and {V,V} classes vanish for gamma=s t, gamma'=(M s) t, because t^A t^B is symmetric. The repo already knew this charge (D356, D310, D485).

## 2. Any further p=0 class? (check_reps.py)
D3 open source gamma^n F^m has ghost number 2-n. Exact characters: n=0 none; n=1 only the (1,2;4) gaugino, once for every m<=4; n=2 (constant ghost singlet) none; n>=3 no cohomology. Same slot as V, whose leading map is invertible, so V's parameter solves it order by order.
Relative weight 2 members: gamma F^2 (disk) and gamma g (D3 annulus). Omega(-1)^{F_L} (U even, V, F, lambda odd) forbids both if the vertices are twist symmetric. If not, V absorbs them, but then lambda* gamma F^2/g and lambda* gamma terms of relative weight 2 enter S on the D(-1).
Non-cohomology L0=0 pair (B,B*) at p=0 on the D3: B* could have a singlet tadpole at order g (relative weight 2, wbar w B). It is exact (B*=-QB), twist odd, harmless, but b0/L0 misses it too. It must be declared.
Closed: [Lambda^n]_c has ghost number 3-n. n=2 could give the transverse six (U^2 and the one-form gauge parameter, i.e. c* gamma gamma chi). Rank one kills it. n=3, G=0 is only the NSNS scalar, wrong statistics. n>=4 none. Disks emit closed strings with continuous p_perp, so no class.

## 3. Infrared (check_chain.py, check_integrals.py)
Explicit 56-state massless 3-3 complex with Q^2=0, {Q,h}=1 (p!=0), [Q,m]=0. Chains h(mh)^n: n=0 worst 1/p^2; n=1 worst lam*->C and C*->lam at 1/p^2; n>=2 vanish identically. So IR degree >=2 in R^4. Dimension bound without explicit algebra: open degree >=1; closed >=2 on R^6, >=6 on R^10, even with four gammas.
Explicit: int e^{-b p^2}/p^2 = 1/(16 pi^2 b) in R^4, delta_mn/(64 pi^2 b^2) for p_m p_n/p^2, 1/(128 pi^3 b^2) in R^6, 1/(4096 pi^5 b^4) in R^10. End-of-moduli terms fall as s^-2, s^-3, s^-5 (s^-1 with one gamma in the chain). No delta(p).
Each extra wbar w on a 33 line brings its own d^4p, because the D(-1) does not conserve momentum. So no 1/p^4 on one momentum and no w^4 log. R^6 exchange at separation chi is entire in chi^2. log chi arises only from light ND loops, which are retained.
n D3 tadpoles on a sphere tree: degree 2n+2.

## 4. Diagram classes at relative weight 2
Weight 6/g: chi^2(wbar w)^2, (wbar w)^3 chains, D3 cubic vertex, with degree 2, 4, 2. Weight 2, g^0: wbar w phi phi loop (2), lam-C gamma loop (2), closed exchange with D3 end (4), with D(-1) end (8), 33-closed mixing (6). All finite and local. Nonzero coefficients are not excluded: this says nothing about c_half by itself.
gamma has weight -1/2, but ghost number ties each gamma to an antifield: w*gamma 5/2, lam*gamma 2, c*gamma gamma 3. So each weight still has finitely many terms.

## 5. L0=0 algebra (check_L0zero.py)
NS: (xi^1,B*) contractible with a local h that is not b0/L0. Ramond: P0={1,gamma0} in picture -1/2, {c0,c0 beta0} in -3/2; X0 is an isomorphism between them and X0 h=h X0=0. No infinite tower at fixed ghost number. No obstruction. Point (2) of the attack fails.

## 6. What is derived, what is assumed
Derived (formal, physicist level): with Lambda=U+M(F)V, algebraic h at L0=0, and entire Gaussian-damped vertices, S_eff obeys the master equation with no p=0 or boundary term, and is finite and local through relative weight 2.
Assumed: (a) the MSV vertices admit a linear-in-x photon state and a constant gaugino shift at infinity with no surface term; F.(p_m p_n/p^2) at p=0 is direction dependent and first matters at relative weight 4; (b) closed massless chains were bounded by dimensions, not built; (c) a section choice with Spin(4)xSU(4) and twist symmetry; (d) infinite-dimensional BV pushforward is legitimate; (e) all orders in g ("exactly") was not tested beyond power counting. D in the brief is not an L0=0 state, it is an auxiliary added by hand. No specialist has checked this.

---
# Addendum, after reading a3/NOTE.md (sections above left as written)

**Agreement.** a3 had already replaced the worded claim by (P') with gamma_+ and the rank-one cone. Same class, same repair, same closed gamma^2 class, same L0=0 result. a3 covers one class I omitted: closed R-NS ghost 2 at order gamma^1, any genus. I checked it by hand: 10x16 = 16'+144 and the dilatino is 16', so no state in the representation of gamma exists (dotted ones are all in the 4 of the conjugate type). No obstruction.

**FALSE in my section 6(a).** I said the surface term of constant F first matters at relative weight 4. Wrong for a literal constant shift of the open field: the kinetic cross term <F|Q|A> against the instanton's 1/x^3 tail is delta(p) p_m p_n/p^2, a finite F.W/g of LEADING weight. a3 section 4 is right. It must be removed by taking on-shell photons with k!=0.

**Gap in a3 that follows.** At k!=0 on shell, [Lambda;F(k)]_o is a gaugino of momentum k, while constant gamma_+ only makes one at momentum 0. They do not cancel. The residual is F.gamma [dS/dlam_D3(k) - dS/dlam_D3(0)], so F is not inert at k!=0. At k=0, F is inert but A is linear in x and the F.W coefficient is ambiguous. (P')(a) is therefore a statement about the limit k->0. The IR degrees (>=2 explicit) make the residual vanish continuously, so I expect the limit to hold, but a3 does not write it. This is the exact remaining step.

**FALSE in a3 section 2 and a3's class table.** "s lambda = g kappa gamma ... Nothing forbids it." The twist Omega(-1)^{F_L} does: w->wbar, wbar->-w, mu->i mubar, mubar->-i mu, lambda->i lambda, D,F->-D,-F, gamma->-i gamma is a symmetry of the leading action and of U and U+M(F)V, and both kappa g gamma and F^2 gamma shifts are odd (check_flux_class.py, PASS). It needs twist-symmetric vertices, which can be arranged by averaging. Without that choice a3's statement stands. The same twist removes the B* tadpole, which a3 does not list.

**Smaller.** a3 quotes smallest infrared degree 1 (ghost-ghost-gamma-gamma). On the cone that channel vanishes identically, and the explicit minimum on the D3 is 2. The closed chains remain bounded by dimensions in both notes.

**Final status.** Original claim: FALSE. (P')(a),(c) as a k->0 limit: not broken, conditional, not PROVED.
