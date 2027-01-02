# Blind derivation: mixed two-particle cut of the torus-reduced (2,0) tensor multiplet

Blind status: STAYED BLIND. Nothing under /home/user/physics was opened. CLAUDE.md was in my inherited context; it mentions
"an independent wrapped-M5 worldvolume calculation (D358)" but no formula or number. Sources: the five papers in src/.
Scripts: scripts/a_components.py, b_superspace.py, c_bubble.py, d_cutoff.py (each runs in seconds). No specialist has checked this.

Conventions: eta=diag(-+++++), eps_{012345}=+1 (lower indices), (*H)_abc = eps_abcdef H^def/3!, E=1 so s=4; s'=4m^2 at threshold.
t = beta^2 sin^2(theta) = (n_2)^2+(n_3)^2, n the 6d unit vector of l, theta measured from e1.

## 1. External tensor
- *H1=+H1, *H2=+H2 (PROVED by exact components). H1, H2 are also closed and co-closed on shell.
- K_mn = H1_mab H2_n^ab + (1<->2) = -8 u_m u_n at E=1, i.e. K = -2s u u (PROVED). Other duality sign (eps -> -eps) flips both, not K.
- delta^8(Q) with q=lambda.eta: the coefficient for H1,H2 is prod_{I=1,2} u_AB q_I^A q_I^B, q=q_l+q_l' (PROVED: lambda1 zeta1 ^ lambda2 zeta2 ~ u).
  Its eta_l^4 (scalar) term is (u.l)^2; since u.P=0, u.l'=-u.l, so it is proportional to K^{mn} l_m l'_n = 2s (u.l)^2.
  All five scalars give the same coefficient (1,1,2,1: the 2 is a two-state ordered pair).
- The same superspace expression is the form factor of T_uu. Hence 4-pt(H1,H2->X) = c K^{mn}<X|T_mn|0> with ONE c for all X.

## 2. State sum (units: one real massless scalar, angular average 1, i.e. times 15/8 from angle dependence)
| sector | angular (x 15/8) | averaged | beta=1 | beta=0 |
|---|---|---|---|---|
| 5 scalars | 5 t^2 | 5 b^4 | 5 | 0 |
| 8 fermion states | 8 t(2-t) | 20 b^2 - 8 b^4 | 12 | 0 |
| 3 tensor states | 16-16t+3t^2 | 30 - 20 b^2 + 3 b^4 | 13 | 30 |
| total | 16, flat | **30** | 30 | 30 |
One scalar at the same beta is b^4, so total / (one scalar at same beta) = 30/b^4 (diverges at threshold).

PROVED (superspace): total = prod_I int d^4eta (u q q)(v q q) = [const det M (u.v)]^2 ~ s^2 (u.v)^2. No dependence on angle or beta at all.
Per I: t + t + (4-2t) = 4, giving sectors: scalars 4t^2+t^2; fermions 2(2t)(4-2t); tensors (4-2t)^2-t^2; sum 16. The cross-symmetric pieces vanish.
Component check (NUMERICAL, 1e-8, independent): explicit self-dual 3-forms, 8x8 gamma-matrix chiral spinors, no supersymmetry in the
form factors. Each state normalised by <X(l)|T_mn|X(l)>=2 l_m l_n with positive Gram matrix. Agrees sector by sector.
Known-value check: C_T ratios. d=4: 6 scalars+4 Weyl+1 vector = 40/(4/3)=30. Averaging t over S^4 gives 5+20+45=70 = 84/(6/5),
the 6d (2,0) tensor value relative to a scalar, sector by sector. (KNOWN C_T values quoted from memory.)

Sign/phase justification. T_uu = (T_vv)^dagger. So sum_X <0|T_vv|X><X|T_uu|0> is a norm, non-negative in EACH sector. No extra (-1) for
fermions: unitarity sums over physical states; the closed-loop -1 cancels the crossing phase. What supersymmetry adds is equality of c_X:
(i) the identity above; (ii) q_{-l}=+-q_l is forced for both lines by Q conservation, and the form factor is degree 2 in each I, so any
common crossing phase is the same in all sectors; (iii) the forward limit <X(l)|T|X(l)>=2ll gives c_X (p.l)^2 for every X, and the forward
value of delta^8(Q) is state independent. A flipped fermion sign would give 30-40b^2+16b^4: angle dependent, 6 at b=1, violating (i)-(iii).
Scope: the product is positive up to the common external factor c K.

## 3. Threshold
Scalar b^4 (L=2), fermion b^2 (L=1), tensor -> 30 (L=0, massive spin-1 pair with spin 2), before the phase-space factor b.
Discontinuity: one scalar b^5, full b^1. Total is isotropic at all s. Individual sectors are not isotropic.

## 4. Bubble and KK sum
Scalar: A_1 = -30 int_0^1 dx D^2 log D, D=m^2-x(1-x)s; full: A = -30 s^2 int_0^1 dx log D (common factor and polynomials dropped).
Taylor (exact): A_1: s^2: -log m^2 ; s^3: +1/(14 m^2) ; s^4: +1/(252 m^4). Full: s^2: -30 log m^2 ; s^3: +5/m^2 ; s^4: +1/(2m^4).
Ratios full/scalar: **30** at s^2, **70** at s^3 (sectors 5,20,45), 126 at s^4.
Lattice, charge k != 0, E_k = sigma_{-1}(|k|) exp(-2 pi|k| y) (PROVED, Poisson in a; equals Kronecker):
  [Sum' log m^2]_k = -2 E_k   (from log(y|eta|^4)),    [Sum' 1/m^2]_k = (V/2pi) E_k.
| order | one scalar | full |
|---|---|---|
| s^2 | 2 E_k | 60 E_k |
| s^3 | V E_k/(28 pi) | 5 V E_k/(2 pi) |
Full next/leading = **V/(24 pi)** (times s), for every k and y. One scalar: V/(56 pi).
Both sums diverge (6d: quadratic and log); all divergences sit in the zero-winding, x-independent sector, removed by local 6d counterterms.
Caveats: for a single scalar, s^0 m^4 log m^2 and s^1 m^2 log m^2 terms also have nonzero Fourier modes (~1/V^2, 1/V); they are cut-free and
cancel in the full bubble. The a=b=0 mode is massless, gives -30 s^2 log(-s), and must be kept out of the Taylor expansion.

Absolute check (derived; needs the brane-action quartic L_4 = T_mn T^mn/(4 T_3) [+trace]): one-loop/tree = -(s^2/(64 pi^2 T_3))[log(-s)+Sum' log m^2].
With T_3=1/((2pi)^3 alpha_E^2), t=alpha_E s/2 this is -(pi/2) t^2 [log(-s)+log(y|eta|^4)+const]: nonzero modes pi E_k t^2, exactly f_1 = Z_1/2 of
1503.02077 (3.11). So N=30 is right including sign and normalisation. This is a match to a known coupling, not a new prediction.

## 5. Cutoff and scope
Cutoff s'<Lam^2, full, N stripped: c0 = 2 artanh b0 - 2 b0, c1 = b0^3/(6m^2), b0=sqrt(1-4m^2/Lam^2).
- PROVED: fixed V,y,k and Lam->infinity gives the same coefficients. Poisson gives a finite sum over b|k. The difference from the log is
  C^1, a function of t/R with R=Lam sqrt(Vy)/(4 pi), second derivative integrable, so two integrations by parts bound the error by O(1/(n^2 R)).
  Edge behaviour (1-t^2/R^2)^{3/2} gives the actual, oscillating error ~R^{-3/2} at s^2 and ~R^{-7/2} at s^3. NUMERICAL: y=.3,V=1,k=1:
  Lam=10: 0.643,0.648; 100: 0.9925,0.99992; 1000: 1.0011,1.0000001 (ratio to exact).
- NOT uniform as V->0 (PROVED): if Lam^2 V < 16 pi^2 y all x-dependent modes (b!=0) are above the cutoff and both coefficients are exactly 0,
  while the uncut s^2 value is V independent. Limits do not commute; control parameter is Lam^2 V. Also not uniform in k or y at s^2: a power-law edge
  error competes with exp(-2 pi k y).
- D3 comparison. (3.9)-(3.14): f_1=Z_1/2, f_2 has modes of Z_{3/2}: 8 pi sqrt(y)|k| sigma_{-2}(k) K_1(2 pi|k|y). So
  f_2k/f_1k = 8 sqrt(y)|k| sigma_{-2}K_1(2pi|k|y) e^{2pi|k|y}/sigma_{-1} -> 4 sqrt|k| sigma_{-2}/sigma_{-1} at large y. It depends on k and y; the cut's
  V/(24 pi) does not. No rescaling of V or s repairs this. With alpha_E = 2 pi l11^3/sqrt V the cut contributes f_2k/f_1k = V/(12 pi alpha_E) =
  V^{3/2}/(24 pi^2 l11^3) -> 0. The s^3 KK term therefore drops out of the IIB limit and neither derives nor contradicts f_2=Z_{3/2}.
  The s^2 term has the right harmonic form, but that is f_1, already fixed by supersymmetry, SL(2,Z) and tree data.
  Source notes: (3.4) writes f_n t^{n+1} but (3.9) writes f_n t^n; "f_2=E_{3/2}" means Z_{3/2}=2 zeta(3)E_{3/2} given (3.10).
- Not determined by the cut: any c_2(tau,V)s^2+c_3(tau,V)s^3, including charged modes (branes, membrane/gravity KK effects); 6d LOCAL counterterms cannot be
  charged, but a UV completion can supply such terms. Also undetermined: seagulls and tadpoles from delta(quartic)/delta(metric), including
  metric-dependent self-duality; the chiral two-form measure/phase, zero-mode lattice and period sum; external renormalisation; the
  graviton-loop and multi-particle cuts; higher loops; f_0. Only the s-dependence of this one two-particle cut at leading quartic order is fixed.
  Supersymmetry may relate the contact terms to the cut, but that is an extra argument not supplied here (UNRESOLVED).

Verdict of the derivation: the free-multiplet cut numbers 30, 70, V/(24 pi) are solid. They do not constrain the UV-complete s^3 coupling.
