# B1 blind result: SU(3)-invariant AdS5 x SU(3)/U(1)^2 vacua and the adjoint spin-0 spectrum

**Blindness note.** Nothing in the repo, sibling folders or web was opened. However, the background text copied into my
prompt said that an earlier paper claims an instability and mentioned a "-4.45 bound". No equations, code or
other numbers were seen. Everything below was derived from the field equations. My sharp number (-4.452758...) comes from the exact
characteristic polynomial, not from that hint.

Rerun: `sh scripts/run_all.sh` (about 2 min, one process; log in `scripts/run_all.log`). `scripts/explore/` is non-essential search code.

## Verdict
- Every admissible background has exactly one real scalar multiplet in the **8** (within the 12-dimensional C-odd physical
  sector) with m^2L^2 < -4.  **PROVED WITH COMPUTER ALGEBRA.**
- Uniform sharp bound: sup over the family of the lowest mass is **m^2L^2 = -4.45275812194911505**, rigorously in
  (-4.4527581220, -4.4527581219). It is attained on the "curved triangle" at m*=49.1413479376339. PROVED W.C.A.
- On the three "boomerangs" (the ones relevant to the dark bubble) the bound is **-5.94794427739**, in (-5.9479442774,-5.9479442773). PROVED W.C.A.
- An explicit constant-coefficient trial fluctuation gives < -4.1 on the whole triangle and < -4.2 on the boomerangs. PROVED W.C.A.

## Part 1: backgrounds

**Setup.** a_i=alpha_i^2>0, j_i dual to root plane i with cyclic orientation, dj_i=psi. L = R*1 - F^F*/2 + CS (Martin-Reall conventions).

**Ansatz is forced (PROVED).** (i) SU(3) is transitive on M6, so an invariant warp factor is constant: warping gives nothing new.
(ii) The isotropy rep is three inequivalent real 2-planes (roots r1,r2,r3) with no zero weight, so there are no invariant 1-forms (no mixed metric)
and the invariant metric is diag(a1,a1,a2,a2,a3,a3). (iii) AdS5-invariant forms have degree 0 or 5, so F is internal. Zero weights of
Lambda^4 = *Lambda^2 give F = *6 Sum beta_i j_i. (iv) dF=0 is automatic; F^F=0 in M6; d*F=0 iff **beta1+beta2+beta3=0**
(paper: beta1=R^2 f1, beta2=R^2 f2, beta3=-R^2(f1+f2)).

**Einstein (orthonormal frame).** R_i=(a_i^2-a_j^2-a_k^2+6a_ja_k)/(a1a2a3), x_i=beta_i/a_i, S=Sum x_i^2:
R_i = S/3 - x_i^2/2, L^2=24/S. Hence S=2 Sum R_i and

    beta_i^2 = 2 a_i^2 N_i/(3 a1a2a3),  N_i = -5a_i^2+a_j^2+a_k^2+12a_i(a_j+a_k)-6a_ja_k.

beta's with zero sum exist iff the Heron form of (beta_1^2,beta_2^2,beta_3^2) vanishes; this equals -9 x (paper's Sigma) after clearing denominators (exact).
**Fluxes are automatically real (PROVED).** Heron form=0 gives (u1+u2-u3)^2=4u1u2, so all u_i=beta_i^2 have the same sign. For the
middle-sized a_i, scaling the largest to 1 (1>=p>=q>0), N = 1+p(12-5p)+12pq-6q+q^2 > 0 since 12p-5p^2>=7p>=7q. So all u_i>=0.
Then the signs with Sum beta=0 exist and are unique up to F->-F; at most one beta vanishes. So

> admissible backgrounds (mod scale, mod F->-F) = {a_i>0, Sigma(a)=0}.   PROVED

**Parametrisation.** Normalise e1=1, y=e2, z=e3. Sigma is quadratic in z with discriminant -64(22y-5)^2(128y^2-77y+11), a conic with
rational point y=1/3. With one parameter m:

    e2/e1^2 = (m^2-4m+103)/(3(m^2+128)),   e3/e1^3 = (m-14)(7m^2-88m+346)/(162(m-8)(m^2+128)),
    a_i = roots of T^3-T^2+yT-z,
    disc = -(m-68)(m-14)^2(m-2)(m^2-36m+200)(m^2+2m+100)/(972(m-8)^2(m^2+128)^3),
    S e1 = 108(m-8)(5m^2-32m+440)/((m-14)(7m^2-88m+346)),
    N1N2N3/e1^6 = (m^2-36m+200)(37m^3-42m^2+1776m-13184)^2/(243(m-8)^2(m^2+128)^3).

**Theorem 1 (PROVED).** Admissible backgrounds up to scale, permutation and F->-F correspond one-to-one to

    m in [2, 18-2sqrt31] (boomerangs)   or   m in [18+2sqrt31, 68] (triangle);   18-+2sqrt31 = 6.86447127434, 29.1355287257.

*Proof.* m <-> conic point is a bijection of P^1. The map conic -> (y,z) is injective on real points: the only double point is y=5/22, where the conic
coordinate is imaginary. At the pole 64y=15 one sheet has z=infinity (m=8) and the other is finite and covered. With e1=1, a positive triple exists iff
the cubic has three real roots and y,z>0 (then all roots are >0 by sign rule). y>0 always; disc>=0 iff m in the two intervals or m=14; z>0 on both
intervals, z=0 at m=14. The parameter's infinity gives (y,z)=(1/3,7/162), disc<0: not admissible. So nothing is added or missed. QED

- **Endpoints** (simple zeros of disc, two a's equal, curve smooth there): m=2: (1:1:4)=(s,s)=(4,4). m=18-2sqrt31: s=(12+2sqrt31)/5=4.62710575 (root of 5s^2-24s+4).
  m=18+2sqrt31: s=(12-2sqrt31)/5=0.17289425. m=68: (1:1:2)=(2,2) Kahler-Einstein.
- **Components:** permutations glue 6 copies of each interval at endpoints. Boomerang interval -> 3 circles (the largest a is distinguished:
  at both ends the two *smaller* a's coincide). Triangle interval -> 1 circle. Total 4 smooth circles.
- **Rationality/genus:** unordered curve is rational; the ordered curve (plane octic Sigma=0) is an S3 cover, 8 transposition points
  (2,68,18+-2sqrt31, roots of m^2+2m+100, m^2+128) and one 3-cycle point (m=8), so 2g-2=-12+24+4 and **g=9**: no rational parametrisation of ordered a_i.
- **Isolated/exceptional points:** (1,1,0) (m=14, double root of disc) and the acnodes with one a=0, e2=5/22. All have a vanishing a_i and are excluded; none is a
  limit of admissible points. The admissible set is compact, so **no alpha->0 or infinity limit exists** (min a_i/e1 = 0.0524995, NUMERICAL).
- **Vanishing flux component:** exactly one beta_i=0 at m=18-+2sqrt31 (the unequal a) and at m=5.17271979482 (real root of the cubic; boomerang, smallest a). All are simple
  sign changes; going once round any of the 4 circles sends beta->-beta, so metric+flux space is 4 circles, each a connected double cover. f1f2 changes sign there.

**Checks of the source.** Verified exactly: Ricci (these are orthonormal components), f1^2, f2^2, f1f2, Sigma, (2,2),(4,4), Kahler cases, "f^2>=0 is implied".
rho_{S1}=1 is equivalent to R_11=0, giving s1=s2/sqrt(1-6s2+s2^2). p1=(2.87736498, 6.65331412), p2=(3.55091105, 6.34567958) (m=2.69115773, 6.77510559).
Errors found:
1. **P(s_2) as printed is wrong in one sign.** Exact elimination gives +2584(1+s^8) -19752 s(1+s^6)+8689 s^2(1+s^4)-459612 s^3(1+s^2)+3496182 s^4.
   The printed "-2584" has real roots -10.657,-0.0938,0.2582,3.8725 and none near 6. (Typo; their p1,p2 are right.)
2. **The KE points (2,2),(1/2,1),(1,1/2) lie on the curved triangle, not on the boomerangs** (footnote to eq. KE). Boomerang/diagonal crossings are s=4 and 4.6271.
3. The three-scalar potential in "Comments on perturbative stability" omits a fourth SU(3) singlet, A_3=chi psi~ (d psi~ != 0), which mixes linearly with the shape modes. If the
   Hessian is taken as described (f_i eliminated through n_i), chi is silently integrated out and masses change (KE: -12,8,24 instead of the true -4,8,24,36). Zero-mass
   points are unaffected (vanishing Schur complement). I have not seen their actual code.

## Part 2: fluctuations in the 8

**Equations.** h_mn=H, h_munu=phi g_munu, A_mnp=a; scalar gauge h_mum=0, traceless h_munu=0, A_mumn=0. The traceless (mu nu) equation gives phi=-tr H/3. Other A components
carry no spin-0 field for non-constant harmonics; CS terms drop out. Then

    box H_mn = 2 nabla^p nabla_(m H_n)p - nabla^2 H_mn - nabla_m nabla_n h - 2 delta T_mn,   h=-(2/3)tr H
    box a_npq = -nabla^m[(da)_mnpq + (h/2)F_mnpq - (H.F)_mnpq]
    constraints: nabla^n H_nm + (1/3)nabla_m tr H = (1/6)F_m^npq a_npq,   nabla^m a_mnp = 0.

So box X = M X, X=(H,a), i.e. m^2=eig(M). By Frobenius, dim: H 12, a 16, constraints rank 13, physical 15 = 12 (C-odd) + 3 (C-even), at **every** point.

**Variational principle (PROVED, plus exact algebra).** K(X,X)=(1/4)[|H|^2+(tr H)^2/3]+(1/12)a_npq a^npq (the reduced kinetic term) is positive definite for all a_i>0.
The constraints say exactly X is K-orthogonal to im Q, Q(xi,Lambda)=(L_xi g, i_xi F+dLambda), the internal gauge orbit. Hence ker C and im Q meet only at 0: every nonzero X in ker C is
physical. (The leftover conformal-Killing compensator exists only for special non-normalisable modes with m^2L^2=5.) By the linearised Bianchi identities M preserves ker C and
the trace (mu nu) equation then holds (residual 4e-13). On ker C, KM is symmetric: verified *exactly* in the 12-dim odd sector over Q(m). So the lowest m^2 = min <X,KMX>/<X,KX> over ker C.

**Explicit solution of the constraints (odd sector).** For each plane i (cyclic i,j,k): tau_i=(r_j-r_k)(X_i), sigma_i=r_i(X_i) where H|_i=a_i X_i g-type, X_i in the Cartan; p_i = coefficient of
the root-i part of H_{jk}; a|_{plane i ^ root j}=a_ia_j(s_i -+ D_i/2), D=delta a + (a x w)/|a|^2, w_i=psi_i/a_i, Sum psi_i=0. Then sigma_i=-(R_i/2+Sum R/6),
R_i=(tau_k-tau_j)/3+2[(p_i-p_k)/a_j-(p_i-p_j)/a_k]+a_i(x_k d+_j+x_j d-_k). Free data tau(3),p(3),s(3),delta,psi(2)=12, valid for all a_i>0 including coincident a's and
beta_i=0: **no rank change**. (`gram.py: vec`; annihilated identically by the constraints.)
All choices below are S3-covariant, so matrix elements are symmetric functions of the background, i.e. elements of Q(m).

### (a) Trial fluctuation (PROVED W.C.A., `trial_cert.py`)
e1=1, d(v)_i=v_j-v_k, psi=0:
- triangle: tau_i=7800-11000a_i; p_i=-250+470a_i+69a_ja_k/a_i; s_i=-390d(x)_i+1600d(a beta)_i-120x_i d(a)_i; delta=-650 Sum x.
- boomerang: tau_i=3500+62000a_ja_k; p_i=-360+620a_i+77a_ja_k/a_i; s_i=-890d(x)_i+4000d(a beta)_i+970a_i d(x)_i+2600beta_i d(a)_i; delta=-6500 Sum a beta-1400 Sum x.

The exact quotients are rational functions of m of degree 15/15 and 18/18 (`trialq.pkl`, `run_all.log`). <v,KMv>+(mu S/24)<v,Kv> has no zero or pole on the closed
interval and is negative at a sample point, with mu=4.1 (triangle), mu=4.2 (boomerang); <v,Kv> is likewise zero-free and positive. Root exclusion uses Arb isolation of *all* complex roots of the
exact polynomials at 300 bits. Values: triangle between -4.34 and -4.133; boomerang -5.10 to -4.208 (samples).

### (b) Characteristic polynomial (PROVED W.C.A., `gram.py, charpoly.py, sturm.py, sharp.py`)
P(lambda;m), degree 12 in lambda, exact over Q(m), common denominator (m-8)^7(5m^2-32m+440)^12, coefficients of degree <=31. It was found by rational reconstruction, then proved by
agreement at 455 rational points (degree argument needs 368). P(-4;m), P(-4.45;m), P(-4.4527581219;m) have no zeros in either closed interval, so (real eigenvalues, constant rank,
continuity through the endpoints) the number of eigenvalues below each is constant; samples m=4, 50 give exactly 1. P(-4.4527581220;m) has 2 roots in the triangle interval, so the bound is sharp.
Repeated eigenvalues are harmless: the argument uses only nonvanishing of P.

| point | m | lowest m^2L^2 in 8 |
|---|---|---|
| (4,4) | 2 | 40-8sqrt33 = -5.95650117 |
| boomerang local max | 2.39850378 | -5.94794428 |
| p1 | 2.69115773 | -5.95515360 |
| boomerang min | 5.33098418 | -6.93860078 |
| p2 | 6.77510559 | -6.77358789 |
| (4.6271,4.6271) | 6.86447127 | -6.90741642 |
| (0.17289,0.17289) | 29.13552873 | -4.85978519 |
| worst case | 49.14134794 | **-4.45275812** |
| KE (2,2) | 68 | 30-6sqrt33 = -4.46737588 |

The second-lowest odd mode and all three C-even modes are above -4 (even: minimum -2.97825059 at KE, NUMERICAL, 800-point scan).

**Validation.** (1) KE: spectrum matches Martin-Reall's formula with primitive (1,1) eigenvalues lambda/c^2=9-+sqrt33, 8 and scalars 4, 6. 9-sqrt33=3.2554 lies in their window (2,6), so their "?" for
SU(3)/T is answered: **unstable**. (2) The same code in the trivial rep agrees to all printed digits with a separate *nonlinear* 5D reduction (a_i,chi) at 5 points. (3) 11 gauge zero modes appear in M at the three
points inspected; M preserves ker C to 1e-11. (4) Numeric (`kk.py`) and exact (`exact.py`) implementations agree to 1e-13 (same formulae, separate code).
**By-product (NUMERICAL):** a singlet is also below BF for about 3.692<m<6.344 (min -8.0805 at m=5.24; p1,p2 are *outside*) and for 29.14<m<47.85; at KE it sits exactly at -4 (lambda=6c^2).

## Status and doubts
- PROVED: Part 1 theorem, components, genus, flux reality. PROVED W.C.A.: 8-instability, trial, sharp bounds, exactly one odd mode below -4. NUMERICAL: even-sector minimum, singlets, min a_i.
- Exact symmetry of KM on ker C is certified for the odd sector only (floating point 1e-16 in the even sector, which the claim does not use).
- The general Bianchi/gauge argument is standard but written briefly; it was checked by zero modes, E_phi=0 and the nonlinear singlet test, not by formal proof.
- Computer-algebra certificates rely on FLINT/Arb and on structure constants/bases converted from floats to exact rationals (closure and constraints then verified exactly).
- Scope: classical, linearised, un-walled AdS5 with standard BF criterion. Nothing here addresses the bubble wall, flux quantisation beyond density, or novelty.
