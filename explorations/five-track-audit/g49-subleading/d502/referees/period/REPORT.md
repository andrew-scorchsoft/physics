# Hostile check: is the gauge period "modulo trivial symmetries" well defined, and is it the physical one?

2 January 2027. No specialist has checked this. Scope: first order in S6, gamma = 0, inert F, charge one, coincident spectator.

## Verdict
| claim | verdict |
|---|---|
| (1) <kappa> does not depend on K | PROVED, but it is the same statement as (2) |
| (2) body response + <kappa> = 0 | PROVED at first order in S6 for exact S6. By itself it is close to a tautology (section 1) |
| (3) coincident spectators agree | PROVED and nearly empty: kappa read from c c* never uses the spectator |
| (4) "this is the physical period" follows from (1)-(3) | **FALSE**: exact counterexample (section 2) |
| (4) for the real S4 | Consistent, and the only consistent choice under one extra assumption. Implied by the sources, stated by none (sections 3-5) |

Nothing here gives a nonzero correction for the real S4.

## 1. Derivation of (1)-(3)
With one ghost c and gamma = 0, ghost number -1 allows only three kinds of generator:
    u:      K = u^i X*_i                  an ordinary change of variables
    kappa:  K = kappa(X) c c*             rescales the gauge parameter
    omega:  K = (1/2) c w^{ij} X*_i X*_j  a pure trivial (equation-of-motion) symmetry
Up to one overall sign they give, for the action density O0 and the gauge vector V = T + dV,
    O0 = (u.S - g div u) + g kappa,       dV = [u,T] + kappa T + w dS - g div w.
An honest change of variables averages to zero: <u.S - g div u> = 0. The engine confirms it for every u generator, with no divergent or boundary part.
So <O0>/g = <kappa>. PROVED. Points to note:
- (1) and (2) are one identity. A closed K has O0 = 0, hence <kappa> = 0.
- kappa-type: the cancellation is pointwise. omega-type: body response and kappa are both zero.
- (3): <kappa> = <O0>/g names no spectator. It needs only that the joint action can be brought to leading form, which is the
  existing zero-class result. I did not recheck that. Separated D(-1) spectators stay open.
- The prescription says "map the theory back to S4, and give S4 the plain period". Its answer for an exact S6 is zero by construction.
  All the physics is in whether that map preserves the divided integral.
- K mixing z and w (c w* zbar*) breaks separate spectator charge, so Chan-Paton factors exclude it. If allowed it has u = kappa = 0 and changes nothing in (1),(2).
- c z z* w w* f(X) could feed back on w through a z loop, but has weight 8 or more.

## 2. Counterexample to "(1)-(3), therefore (4)" (PROVED, `toy_bv.py`, own engine)
Six neutral bosons x_i, X = sum x_i^2; w and the spectator z both of charge +1:
    S = X(|w|^2+|z|^2) + X^2/4,   K = X c c* - c w* wbar* - c z* zbar*.
Then dK = g X and **nothing else changes**. Before and after, every string including the spectator transforms by exactly delta = i eps. The group is compact with period 2 pi.
Sen's rule read literally gives Jacobian 1 for both theories, yet the integrals differ:

| first-order change | body / 2pi | kappa | sum |
|---|---|---|---|
| z held as a probe | -1.772454 | +1.772454 | 0 |
| z integrated | -1.128379 | +1.128379 | 0 |

The claimed prescription calls the two theories equal. Anyone handed the second one, with its exact rigid U(1), would compute the nonzero change.
Here V = T is also (1+X)T + trivial, so "the rate modulo trivial symmetries" is **not unique**; the prescription picks 1+X only because S was named as the reference.
So well-definedness of <kappa> does not make it physical.

Slices (`slices.py`, NUMERICAL, and by Stokes):

| generator | slice arg w | slice arg z |
|---|---|---|
| kappa | 0 | 0 |
| c w* wbar* | -<X> | 0 |
| c z* zbar* | 0 | -<X> |
| strict sum | -<X> | -<X> |

Each trivial symmetry acts only through the locus where the chosen phase is undefined. K_z acts exactly through z = 0: int d|z|^2 X exp(-X|z|^2) = 1 is the boundary
value there. Integrating z instead of treating it as a probe does not help. It only changes the spurious number (1.128 against 1.772).
"The bundle is trivial with a spectator, so no K responds" is therefore FALSE for K acting on the spectator, whichever way z is treated.

## 3. Why the real S4 escapes (PROVED by exact finite algebra, `real_uniqueness.py`)
It uses a copy of the repository's blind engine, so it is not independent of that engine's S4. The question asked is new.
The 30 gamma-free weight-six generators split as 23 u, 2 kappa (Pf chi and wbar w), 5 omega. The changes they make to the gauge law have rank 0, 2, 5, and kappa and omega together have **rank 7**.
- So V = (1+kappa)T + trivial has a unique kappa, pointwise and not just on average, both at F = 0 and at generic F. No analogue of the toy exists at this order.
- Every frame in which the instanton's own modes carry the rigid U(1) exactly has zero response. "Go to such a frame, then divide by 2 pi" is well defined.
- On the spectator the same holds for the bosonic rows: K_z gives 2 Pf chi plus the **triplet** wbar w term, while kappa can only give Pf chi and the **singlet**. These are independent by
  inspection. So kappa can be read from c z z* after subtracting Pf chi in the fixed ratio set by its triplet companion. That is a disk calculation someone could do.
- **Warning.** At F = 0, using only the purely bosonic c w w* rows, uniqueness fails (rank 2, not 3), because M.sigma w = N w. Fermion rows or F are needed.
- With D kept the companion is the triplet rotation c D z z*. An honest rigid U(1) never contains it, so seeing it is the signal that trivial symmetry is present.

## 4. What the sources say (all opened)
**Stated**
- 2012.11624 sec. 2, item 3: if theta = J theta~ "where J is some function of the fields", divide by it. This is the kappa part.
- Same paper, sec. 6.4: the same analysis with "any other physical state" of the stretched string gives the same relation (checked there for c dX).
- End of sec. 6.4: "we could add to (6.49) trivial gauge transformation proportional to the equations of motion [42]", and one could wonder whether this can change the coefficient "and modify (6.50)".
  He finds one candidate field chi, shows that the chi-xi-Phi_C coupling vanishes, and concludes "we cannot modify (6.49)". He gives **no rule for the case where the coupling is nonzero**.
- 2101.08566 below (3.13): the gauge transformation "is related by field redefinition to the rigid U(1)", and theta~ has period 2 pi.
- 2602.21281 around (2.9): relate d theta to the 2 pi-periodic angle with a spectator D_s, "at the leading order". Nothing about the next order or trivial symmetries.
- The k-instanton version 2104.15110, eqs (5)-(7), also matches only the leading infinitesimal law.

**Later subleading work.** 2210.11473 sec. 5.4 and 2606.06596 sec. 6.8 both use the raw c-xi-xi* coefficient, linear in one on-shell closed field. Neither mentions trivial symmetries.
Footnote 22 of 2606.06596 matters: spectator vertices may be chosen differently from those of the dynamical fields, and "such an action will still have the full gauge invariance ... and can be used to
determine the relation between theta and theta~ to all orders". My reading: if such a choice generates K_z (not shown), the raw rate moves while the dynamical action does not. The footnote is then true only if K_z is discounted.

**General principles.** 2405.19421 sec. 7.6: different string vertices are related by canonical transformations delta S = Delta eps + {S, eps}, and the new action "is equivalent to the original one".
hep-th/9110038 (Sen's [42]): low-energy gauge transformations "correspond to combinations of gauge transformation and the trivial symmetry in string field theory".

**Decision.** "Modulo trivial symmetries" is **implied** as the meaning of matching two gauge laws. That it also fixes the *divided integral* when the trivial part is nonzero is an **addition**.
Search: INSPIRE papers citing 2012.11624 (54) and 2101.08566 (61), by title; about twenty papers opened and text-searched. We found no one treating a nonzero trivial part. Titles can hide such a case.

## 5. Physical argument (`orbits.py`)
- exp of eps(1+kappa(X))T, with kappa invariant, closes at 2 pi/(1+kappa(X)) for **every** X, on or off shell. PROVED. So kappa-type effects need no assumption.
- On shell a trivial symmetry has no orbit. At F != 0 the vacuum has T != 0, so kappa is fixed there. PROVED.
- Off shell it does have orbits. Adding c w* wbar* makes generic orbits fail to close near 2 pi (closest miss 1.16 in |w|; exactly 2 pi on shell, NUMERICAL).
  The two components of a spectator doublet then have different rates (0.81 and 1.35 in the example). **No raw period exists**, and "the rate of z" is not the period of anything.
- So orbit length alone does not settle the off-shell average <chi^2>, which is the quantity in dispute. It shows only that raw rates are not periods.
- *For* the claim. K_z leaves the instanton's own integral and its exact U(1) untouched, and a second spectator without K_z would give no shift. A probe cannot change the group acting on what is integrated.
  For K_z alone the slice arg w shows zero effect. Likewise the slice arg z shows zero for the active c w* wbar*. If the answer must not depend on slice or vertices, both are zero.
  In the toy the same reasoning contradicts itself (the strict sum). In the real S4, by section 3, it does not.
- *Uniqueness* (PROVED given section 3). Suppose a rule (a) gives int e^{-S/g}/2pi when the instanton's own modes carry exactly the rigid U(1), and (b) is unchanged by canonical maps.
  Then it gives zero for every exact S6. In the toy no rule satisfies both (a) and (b).

## 6. What survives
**Assumption.** *The gauge-divided string field theory integral is unchanged by omega-type canonical maps, i.e. by adding trivial symmetries to the gauge law: five generators on the active modes and their spectator
counterparts such as c z* zbar*.*
The u and kappa parts need no assumption beyond Sen's Jacobian rule. This is what vertex independence of string field theory would give, but naive slice arguments do not prove it and the toy shows it is not automatic.
It disappears if an explicit calculation finds no triplet rotation companion, on w or on z: the omega part is then zero (for lone K_z or K_w) and the raw rate is kappa.

**Suggested wording.** Replace "the repair is to read the period modulo trivial symmetries" by: "For the real leading action the split into rescaling plus trivial symmetry is unique. We assume that the trivial part does not
change the divided integral, as independence of the choice of string vertices requires." Drop any suggestion that a spectator alone removes all responses.

## 7. Leaves open
1. Is the c D z z* disk coupling zero in a given choice of vertices? If so, Sen's own exit applies and K_z is absent.
2. Can the divided integral be defined with a homotopy quotient, so that omega-invariance is a theorem exactly when section 3's uniqueness holds? CONJECTURE.
3. Uniqueness at relative order g, for k > 1, with D3 sources switched on, and for separated spectators. Not tested.

Files: `toy_bv.py`, `slices.py`, `orbits.py`, `real_uniqueness.py` with logs; `real_uniqueness.py` uses the engine in `../../blind/`; the papers opened are linked by arXiv number. Each script runs in seconds.
