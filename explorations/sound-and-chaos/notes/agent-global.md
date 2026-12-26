# Global-energy inequalities: report (AI-derived, unreviewed)
z=mu rho/(Ts)=H-1, delta=2n vB^2, lam=d/(4 pi T b_h)=d/(C_h b_h^d), y=b/b_h, R=C b^d/q (R_h=delta), f_t=-R, R_t=R(d-u-w), t=log b.
"b.c." = source-free fast fall-off, or W homogeneous (scale invariant), W(0)=0. Trials share b_h, Q and need r>0 outside.

## 1. (*) checked
Finite trials, not only second order: neutral m=3 (t1.py, agreement 1e-7), charged n=4 family (t5.py, cut-off limited ~1e-5), GR/RN (t2.py).
CORRECTION TO BRIEF: (*) diverges for 1/b for n=2, Delta=1. Renormalised form, q normalised to 1 at cut-off e:
 E = 3[e^-3 + phi_e^2/(4e^3) - r_e] + (3/2)W(phi_e/e), equals C_0 on shell. Exact identities below use only scale covariance and survive.

## 2. Exact trial energies (PROVED from field eqs)
Partial integral: int_0^y(...) = r(y) - y^-d + C_0/d.  Charge part: int_0^y Q^2 b^{n-2}K/(2nq) = (C_0-C(y))/(2n).
Dilation phi(ab), a<=1, y=a b_h:  C_0[phi_a]=a^d{C_0+d r(y)+d(a^{-2n}-1)(C_0-C(y))/(2n)}.
 => (D) global eq implies, b_h=1:  q f >= (C_0/d)(1-y^d) - (y^{1-n}-y^d)(C_0-C)/(2n)  for all y. RN: equality.
 => with h=C_0/C, T=log(1/y): dlog f/dT <= 1/[h(e^{dT}-1)/d-(h-1)(e^{2nT}-1)/(2n)] where bracket>0.
Freezing phi(min(b,y)): r(y) >= -(1/(nq))[U(y)(y^-d-1)/d + Q^2K(y)(1-y^{n-1})/(2(n-1))].
Bald (a->0): C_0 b_h^d <= d + d kap/(2n(n-1)), kap=K_UV Q^2 b_h^{2n}=K_UV(4 pi rho/s)^2, ie H/lam <= 1+kap/(2n(n-1)).
 Inserting this in Gravity05 (15) removes lam: floor depending only on H and K_UV(rho/s)^2.

## 3. Neutral no-hair (PROVED given b.c.)
C_0-C_0[phi_a] = d C_h int_y^1 b^n[1-q(y)/q(b)]db (b_h=1) >0, and increases as a decreases. So the dilation is a path of monotonically
decreasing energy from the hairy brane to the bald brane: never a global minimum nor a local one. Excess: E_hair/E_bald=1/lam exactly.
No lower bound on the excess from vB alone (put the u-spike near b_h: q=1 until then; excess ->0, delta->0).

## 4. RN curve
Y=R((n-1)C_0/C+d)-2nd(1-f) obeys Y_t=(b^d/q){d[(n-1)C_0-G]-(n-1)C_0u}, G=C(n-1+u+w), Y_h=delta((n-1)H+d)-2nd. (PROVED)
RN and the GR brane have Y=0 identically, vB^2=(n+1)/(2n+(n-1)z). All STU branes n=2 (4 charges, PROVED by algebra); n=3 (3), n=5 (2) NUMERICAL.
Compare Feng-Lu 1701.05204 vB^2=TS/(2 V P) (their R-charged examples). As a lower bound: FALSE.
Small charge, K=1+k phi, one scalar: sign[vB^2-RN curve]=sign(Delta-(n-1)) at O(Q^4k^2), zero at Delta=d-2 (zero PROVED, sign NUMERICAL).

## 5. Explicit stable family below the curve (PROVED linear, homogeneous one-scalar block)
B=b^{n-1}, 0<a<=1: C=C_0/(1+B), q=(e^B/(1+B))^a, u=(n-1)aB^2/(1+B), K=q/(1+B)^2, Q^2=(n-1)C_0,
phi=2 sqrt(2na/(n-1)) (sqrt(1+B)-1), U from X=-n q b^d(C+(d-u)r). Delta=n-1, z=B_h.
G=(n-1)C_0[1-(1-a)B^2/(1+B)^2] non-increasing, phi_b>0 => E[eta]>=0.
n=2,a=1: vB^2 = z^3 e^-z/(4 gamma(3,z)), below 3/(4+z) for all z>0; exponentially small.
Second family (N): 1+B/N factor, u-> a(n-1)(N-1), H->N. For H>2n/(n-1) (z>(n+1)/(n-1)) delta->0 as b_h->inf at fixed limiting H:
 no positive bound in H alone. Below that H Gravity05 Sec 16 has a lam-free floor: threshold is exact.
 For z<(n+1)/(n-1), a->1: vB^2->(n+1)/(2n)-((n-1)/(2n))z, so the known coefficient (n-1)/n can at most halve.

## 6. Global test by dynamic programming over all profiles in [-1.5,phi_h] (dp4.py, fin.py, fin2.py): NUMERICAL
n=4 (Delta=3 standard): z=6 vB^2=.0733 (curve .192); z=12 vB^2=.0047 (curve .114): DP optimum=solution to ~1e-6. Global minimum.
Same with smooth convex extension beyond phi_h (plateau family, H=2.77, 3.02).
Plateau u->d+0.3..0.5, H=2.96-10: solution remains the minimum with vB^2 down to .014, lam to 3e-9. So global eq does not restore H-only floor (evidence, not proof).
z=20,30 and plateau excess 2: linearly stable but E unbounded below (tiny-scale blob). Strict separation linear/global.
n=2,a=.6: W coefficient -.054: local min, conformal energy unbounded below for large alpha.

## 7. Excursion bound (PROVED given b.c., E bounded below)
Trial: phi=phi_UV to b1 e^-T, linear ramp in log b along a path of length L to phi_h, then frozen; b1->0. Energy ~ b1^-d[(1+U_+/(nd))e^{dT}-|U_h|e^{-L^2/(2nT)}/(nd)].
Bounded below => |U_h|<=(nd+U_+)e^{sqrt(2d/n)L}, U_+=max(0,max U on path). Horizon identity -U_h=n q_h^2 delta(1+w_h/2n), q_h=4 pi T b_h/delta:
 2n vB^2 >= ((4 pi T b_h)^2/d)(1+w_h/2n) exp(-sqrt(2d/n) L)/(1+U_+/(nd)).
RN: equality. GR: satisfied (ratio 1.15 at a=.1, 6.4 at a=3). All DP-stable cases satisfy it. Not implied by linear stability (first family violates it at large z).
