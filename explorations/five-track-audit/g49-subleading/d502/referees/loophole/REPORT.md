# c1 hostile referee report: flux multiplet, one-boundary rule, spectator
2 January 2027. Written from own engine before opening check_flux_multiplet.py, check_spectator.py, check_two_spectators.py; comparison in section 7. No specialist has checked this.

Engine: a2's superalgebra (written separately from d502), with D on shell, extended here by sources C=c3, p=phi, q=psi (srcs.py, eng.py). Ranks mod 2^31-19 after random projection (ranks can only be too low).

## Verdict
- **A: TRUE.** Reproduced: 2 / 1 / 0 classes (with c3 / without c3 / inert F) for free gamma; 4 / 3 / 0 on the cone. Response nonzero.
- **B: not broken.** It is a topological count, correct for connected diagrams in true fields, with the scheme conditions in section 2. Two are essential and must be written down.
- **C: TRUE as algebra, and stronger than claimed.** Zero classes, free gamma and cone, with the weaker on-shell-D form of the rule, and even when the D3 supersymmetry law is allowed its own relative-weight-2 corrections.
- **D: FALSE as worded, repairable.** The *raw* charge rate of a spectator is not invariant: the allowed generator c z* zbar* shifts it by chi^2 + D, with a nonzero F^4 average, and the shift may differ for D_s and a second D3. Both spectators agree only if the rate is read **modulo trivial (equation-of-motion) symmetries of the spectator itself**. Also (iii) is misworded: c_s* c r(X) has ghost number -1, so it is a generator, not a term of S. Section 5.
- c_half=0 therefore stands **conditionally**. Nothing here proves it from string field theory.

## 1. Claim A (NUMERICAL, exact linear algebra mod one prime; representatives exact over Q)
| weight 6, D on shell | dims gh -2,-1,0 | H^0 |
|---|---|---|
| free, full multiplet | 12,115,553 | 2 |
| free, no c3 | 12,103,450 | 1 |
| free, inert F | 8,52,174 | 0 |
| cone, full / no c3 / inert | 492 / 390 / 143 (gh 0) | 4 / 3 / 0 |

Free gamma: the two classes restricted to gamma=phi=psi=c3=0 stay independent mod exact terms (24 closed, 22 exact). With chi^2=Pf(chi), N=eps^{ab} b_a w_b, F.F=4(F01^2-F00F11), J=rotation generator of all light fields on their antifields:
- class 1: (F.F/4)[ chi^2 - (3/2) N ]
- class 0: 2 c F.J + (2/3)(F.F) chi^2

**Meaning.** (i) F^2 chi^2 is a D(-1)-D3 force term with no open string between the branes: a two-boundary (closed exchange) operator, here with an illegal factor 1/g. (ii) c F.J gauges the SU(2)_R rotation along F. There is a matching closed ghost -1 class at weight 6 (H^-1=1): F.J is a symmetry once s psi=F gamma can absorb the rotation of gamma. They are not polarisations of a quartic multiplet invariant: no source-only weight-6 cocycle exists.

**Response.** Class 1 has no ghost term, so no gauge-volume part: absolute F^0,2,4,6 coefficients 0, 3/8, 3/8, 1/8. Relative to the leading F^4 coefficient this is 3 sqrt(2/pi) = 2.394 per unit (g=1). Class 0 body: 0,-1,-1/3,-1/15.

The FALSE step is thus "supersymmetry + QME + linear symmetries force c_half=0".

## 2. Claim B
**Argument checked.** Sewing open strings keeps chi additive, so order 1/g is a disk with one circle. Labels change only at *external* ND insertions: an internal ND propagator is a strip, and the surviving circle still runs along both its edges. Hence 2, 4, ... ND letters or none. A label-3-only circle is not connected to the instanton. Results by attack:
- 3-3, massive mixed, D(-1)-D(-1) propagators: no effect. Closed propagator between two disks: g^0. Spheres carrying gamma insertions sewn to a disk: still one circle.
- PCOs, vertical integration, stubs: bulk or moduli-space data; they do not change boundary labels.
- chi^2 F^2: exists, but as an annulus at g^0, total weight 10. At 1/g it is forbidden. This is exactly what kills class 1.
- g^0 terms: unrestricted in the tests. With the rule also imposed there: still 0.
- Auxiliary D: not a string state. Integrating out D_true (D_true=M+L) has propagator label (-1)(-1), so off-shell rule implies on-shell rule. I used the on-shell form, the weaker hypothesis. In the action, -F.(M+L) has a term F lambda* gamma with no ND letter; it cancels against lambda* s psi when one passes to true fields. **Testing the rule in shifted fields, or without that term, would be wrong.**
- Canonical maps: the rule is stable under the classical bracket (charge conservation: each sourced factor has at least 2 ND letters; one contraction leaves at least 2); 3367 brackets tested, 0 violations. At weight 4 every exact rule-obeying term is d of a rule-obeying K (6=6), at weight 6 also (75=75). So bringing S4 to standard form stays inside the rule. Delta can remove the letters but costs g, where the rule is silent.
- D3 non-linearity: s psi can get kappa F^2 gamma, kappa' g gamma, etc. In shifted variables S4 sees sources only through F and sF=0, so S6_shifted stays closed, but the rule then tolerates chi*v(phi)+lam*v(psi)+c*v(c3). Re-run with all such violations allowed: free 79=79, cone 81=81, **0 classes** (ext.py).
- Weaker sufficient rule: forbidding only F (not phi,psi,c3) without ND letters already gives 0 (95=95). Forbidding only pure-source terms leaves 2; forbidding only F^2 terms leaves 1.

**Where B really fails (scheme conditions).**
1. In the a3/b1 repair with a compensating closed parameter gamma_+ = M(F) gamma, a pure D(-1) disk carries F through the bulk insertion: lambda* F gamma/g with no ND letter. B holds only when the gaugino is kept as an open source and gamma_+ = 0. The two schemes must not be mixed.
2. B counts labels, so it needs S written in true string fields. Any chi-phi redefinition hides violations.

## 3. Claim C
| | closed & rule | exact & rule | classes |
|---|---|---|---|
| free | 75 | 75 | 0 |
| cone | 77 | 77 | 0 |
| spectator bilinear, free | 49 | 49 | 0 (also 0 without rule) |
| spectator bilinear, cone | 49 | 49 | 0 (**2 without rule**) |
| scalar charge rate, gh 1, weight 2, cone | | | 0 (**1 without rule**) |

So on the cone the charge-rate statement needs the disk rule. This was not stated.

- **K depending on phi, psi, c3: harmless.** Every external variation is proportional to gamma. At gamma=0, s_ext=0, and setting sources to zero commutes with the bracket: S6|_0 = (S4,K|_0) - g Delta K|_0. PROVED.
- **K violating the rule: irrelevant.** The response identity holds for any K, and a rule-obeying K exists anyway.
- **Response.** All 30 strict generators K|_0, F included: body response + kappa = 0 through F^6 (rate.py), where kappa is the coefficient of c c* in K, i.e. the spectator rate modulo trivial symmetries. Body alone is nonzero for exactly c c* chi^2 and c c* N (relative to leading F^0,2,4: 2, 8/3, 16/5 for N), cancelled by the rate. PROVED in general by b2 section 1(c).
- **F-rotated gauge generator.** With a neutral or spectator slice, c F.J has zero flux, since J preserves the density. The danger is an SU(2)_R doublet spectator, whose rates become 1 +- |F|. On a spectator this is c F z z* with no active ND letter, so the rule forbids it. Inside the light action, c (Fw) w* does occur in exact terms (partner of c w* wbar*) and is handled by the spectator slice.
- **Order k.** With F, not A, as variable, s is polynomial in k: sF ~ k psibar gamma, s psibar ~ k phi gamma. Undotted psibar and constant A do not enter delta_0. A k^0 leak needs a 1/k in S. At weight 6/g, external momentum does not fix any internal line: the D(-1) absorbs momentum, so each 33 line has its own d^4p. The worst case, one external F on a 33 line between two w wbar clusters, is int d^4p V/(p^2 (p+k)^2), logarithmic only if V has no momentum; DBI-type vertices do. So no 1/k or log k at this weight. **CONJECTURE-level power counting**, not a proof. Fixed-momentum poles 1/k_i^2 need DBI F^3 (weight 8, relative g) or leg corrections, as in b2 3(b).
- Literally constant F remains ambiguous (A linear in x). The statement is about k -> 0 at k != 0.

## 4. What C does not cover
Classification is at k^0 and relative weight 2 only. It does not test convergence, regions chi ~ 1, or theta,x straightening in the presence of psibar.

## 5. Claim D: the spectator
**Derivation.** At coincidence the off-diagonal a'_{alpha a}, M'_alpha have four complex bosons of charge +1: two copies of a hypermultiplet labelled by alpha. The spectator couples to (V_1 - V_s)_true = V_1,true. A second flux-free D3 couples to the same V_1,true. Our w couples to V_1 - V_3. SU(2)_L singlet bilinears have one contraction eps^{alpha beta} z_alpha zbar_beta, and delta does not see alpha. So the two complexes, sources included, are equal. PROVED given the standard U(2) leading action.

**Truncation at bilinear order.** Dropped terms are products dS/dPhi . dS/dPhi*. PROVED by inspection:
| dropped | why zero at bilinear order |
|---|---|
| x_1, x_s | s x = gamma theta + [a',c_1s], dS/dx = 0 at zeroth order (gamma x* only in dS/dtheta): product is at least quartic, or proportional to x* |
| theta | dS/dtheta = gamma x* + bilinear; s theta starts at odd undotted order |
| c_s, chi_s, lambda_s | s c_s = gamma gamma chi_s + bilinear, s lambda_s = D_s gamma with D_s bilinear; dS/d(them) bilinear: quartic |
| D_s auxiliary | F enters only through D_s-D3 strings, set to zero, so D_s,true = bilinear. No F tadpole. In variables shifted by F one would wrongly find D_s=-F |
| 1-s vector multiplet | SU(2)_L singlet; a',M' are doublets; mixing needs x_1-x_s, theta, x* or theta* |
| D_s-D3 strings w_s | s w_s is linear in (1-s vector)x w_1; a',M' cannot enter linearly (undotted index) |

**Separated D_s: the argument fails, the result is not shown either way.** x_1-x_s is an SU(2)_L vector, mixes a'.r with c_1s, chi_1s, and the strings become a long massive W multiplet with L0>0. The hypermultiplet complex no longer applies. One may simply choose D_s coincident for each x_1, since it is a probe. Separation in chi only is harmless (constant source, s c_s = gamma gamma chi_s kept).

**Item (iii).** gh(c_s* c r) = -2+1 = -1. It is a generator K that redefines c_s -> c_s + r c, not a term of S. The right statement: S contains only the *relative* rate on each string; r inserted on the s side of the circle would need D_s-D3 strings, so the rate read from z belongs wholly to our own parameter. Weight and circle arguments then apply to the map, and its conclusion holds. Same for c_3* c (wbar w): allowed as a generator, not as a term.

**D506 (rates s and s-c, s=c at k=1).** Here c acts on w at 1+(s-c)N and on z at 1+sN. Which divides? The z rate modulo trivial symmetries (kappa), not the raw one.
- We divide by our D(-1) gauge volume only. N on the D3 side of w is a compensating D3 phase. Shifting c_3 by r c changes the rate on w and nothing on z.
- The w rate is not invariant. At F=0, N T_w is the trivial symmetry c w* wbar* plus fermion and chi partners. That generator produces c N w w*, c chi^2 w w*, c lambda mu w* *and* c (Fw) w* together. So "s-c=0 on w, s on z" is allowed but requires an F row c(Fw)w* of fixed ratio. The D506 rows taken at F=0 cannot see it. This is a concrete check on those rows.
- So D506's s is a candidate kappa only after its spin-independent part is separated from a K_z contribution.
- D506's relative determinant (trace s-c) is therefore not the factor to use, in agreement with its own stated gap.

**Can two spectators disagree in the integrated answer? YES if raw rates are used; NO if the rate is taken modulo trivial symmetries.**
- The break. K_z = c_true z* zbar* has weight 6, ghost number -1, obeys the disk rule and leaves the active action alone. Its exact term is c [(chi^2 + D_t) z] z* + c lambda z* nu + .... At F=0, D_t=M. So the raw rate on z moves by a_z (2 Pf chi + triplet part), flux free, while S6 active is unchanged (triv.py). <chi^2>/leading at F^0,2,4 = 3/2, 1, 4/5 in units sqrt(2/pi), not zero. a_z depends on the c-z-z* disk vertices and has no reason to agree between D_s and a second D3. "H^0=0 in each spectator complex" does not exclude it: it is precisely an exact term. b2 section 1(c) covered only the trivial symmetry of the *active* modes, (omega dS)(arg z)=0; for the spectator's own this is false (flux at z=0).
- Sen saw the same danger: 2012.11624, end of section 6.4, excludes it in his example because the needed coupling vanishes. Here the z equation of motion contains chi^2 z, so that exit is closed.
- The repair. Define the period by raw = (1+kappa) true + trivial, i.e. bring the joint (active, spectator) action to S4 + S4,spec by a canonical map and read kappa from c c*. K_z is recognised by its fixed companions (triplet D_t rotation, lambda z* nu). kappa itself is ambiguous only by closed K, and the identity -<O0>/g + <kappa> = 0 shows <kappa> = <O0>/g for *every* K giving the same active S6. So <kappa> is fixed by the active action alone and both spectators give the same integrated answer. PROVED given C and b2's spectator identity for active K.
- Terms c c* zbar z on the active ghost are probe back-reaction and drop at bilinear order.

## 6. Exact surviving assumptions
1. Extended open-closed QME (MSV) for the light action, all D3 multiplet sources kept, gamma constant and gamma_+ = 0; pushforward over non-retained modes legitimate.
2. S in true string fields, each order g^{n-1} connected worldsheet with the right labels; integer powers of g; finite local S through relative weight 2.
3. k -> 0 limit of on-shell photons smooth at relative weight 2: no 1/k or log k (power counting only).
4. Sources transform at k^0 as an abelian vector multiplet, sF=0, up to v6 corrections (covered).
5. Leading S4 and source coupling standard, linear SU(2)xSU(2)xSU(4)xU(1).
6. Gauge volume: Sen/SWY spectator rate, field dependence included, **modulo trivial symmetries of active and spectator modes**, coincident spectator, bilinear order. This extends SWY's leading rule; it is a definition, not derived here.
7. theta,x straightening; p^8 = constant-F coefficient; term-by-term integration uniform in chi.

## 7. Comparison with d502 scripts
Same classes: 2 (free), 4 (cone), 0 with rule; spectator 0. They keep D off shell (838 and 740 cochains against my 553 and 492), so their rule is the stronger hypothesis and mine closes that gap. Responses of c*c N agree: 2, 8/3, 16/5. Differences:
- check_spectator.py flux has no cone run. Without the rule the cone has 2 classes; with it 0. Cite the rule there.
- check_two_spectators.py and README section 5 call c_s* c r(X) a possible "term": wrong ghost number, reword.
- README section 4 does not mention D3 non-linearity (covered by ext.py) nor the gamma_+ scheme conflict.
- check_two_spectators.py checks couplings numerically but not the truncation; table in section 5 supplies it.

## Failed attempts
A greedy minimal-sector search for representatives was too slow and was dropped; row reduction at gamma=0 (cls2.py) replaced it. The guess that the classes are polarisations of a quartic N=4 invariant was FALSE (cls3.py).

Run: `sh run_all.sh` (log all.log).
