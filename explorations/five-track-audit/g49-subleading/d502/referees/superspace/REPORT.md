# b3: superspace route to the weight-six question, k=1, k>=2, and order g

2 January 2027. Claude, sub-agent. Nobody has refereed this and no specialist has checked it. "Trivial" means proportional to the weight-four equations of motion, i.e. removable by a redefinition.

## Answers

1. **k=1: the superspace list is empty. PROVED within that list.** It needs one correction: the list omits three weight-six functions that are supersymmetric on shell only to first order. They die at second order in the supersymmetry ghosts, and they would move the F^4 answer. So the superspace argument alone is not a proof of "no deformation"; the finite BV computation (D502) is still needed for them.
2. **k>=2: not trivial. NUMERICAL (exact structure, floating-point ranks 1e-16 against 0.3).** For one D3 the squared fundamental moment map still dies, but two classes survive: jm=Tr(q qt [v,vt]) and mm=Tr([v,vt]^2).
3. **The string switches jm on.** The disk amplitude mubar M' M' mu has constant term 2 ln 2 (times alpha') next to its massless pole. The coefficient of mm is zero.
4. **Yet this does not give a nonzero sqrt(g) correction to D4F4. CONDITIONAL.** Every superspace class is exact under one supercharge, so its integral at constant F is a boundary term. This is the localisation argument SWY already use for the leading term (their (4.18)-(4.20) and footnote 8). The proposed inference "class nontrivial, hence c_half may be nonzero for k>=2" therefore fails unless there is flux at infinity.
5. **Order g:** superspace classes again drop out. What survives is field-independent: see section 5.

## 1. Set-up

Weights: w, a', chi 1; fermions 3/2; D, F 2; supercharge 1/2. So d^4theta L needs L of weight 4 and charge +4; d^8theta K needs K of weight 2. q=w^+, v=a'^+, both charge +1 and analytic when the hyper equations hold.

`eng.py`, `calib.py`, `action.py` build the U(k) model from scratch. Closure of the algebra fixes the transformations, and invariance fixes the action uniquely up to F terms, constants and scales. In zero dimensions supercharges anticommute on gauge-invariant objects, which gives three simplifications:

* **Tr D_ab is inert.** s Tr D = Tr[chi,lambda] = 0, off shell, for every k. At k=1 D itself is inert. Checked through fourth order with fermions on. The quick argument in the task is right.
* On shell (D^-)^4 L does not depend on u, so no harmonic integral is needed. Checked.
* On shell it equals Q^{01}Q^{02}Q^{03}Q^{04} L(u)/u_0^4, so it is exact. Checked. Off shell, D^+ Y=0 for Y=(D^-)^3 L gives D^-_1 Y=(1/u^+) Q^{01} Y. The 1/u^+ singularity is integrable on the sphere, so X = Q^{01} (integral du Y/u^+).

The equation of motion is D^{++} = half the moment map (j+m), minus F^{++}, with j=q qt and m=[v,vt]. Checked as a superfield equation at exact k=2 solutions.

## 2. Every weight-six superspace candidate

| candidate | k=1, one D3 | k>=2, one D3 |
|---|---|---|
| (Tr D^{++})^2, F^{++}Tr D^{++}, (F^{++})^2 | identically zero off shell | same |
| F^{++} Tr j, F^{++} Tr m | zero (linear multiplet; its top component is a divergence, or Tr m=0) | same |
| Tr(D^{++}D^{++}) | zero | (jj+2jm+mm)/4 on shell |
| Tr(D^{++}j), Tr(D^{++}m) | zero | (jj+jm)/2, (jm+mm)/2 |
| jj=(qt q)^2=(Tr j)^2 | trivial: Tr j = 2 Tr D^{++} + const, inert. In components J_AB J^AB, and J_AB is the chi equation | **trivial**, same reason; needs one D3 |
| jm, mm | absent ([v,vt]=0) | **nontrivial and independent** |
| d^8theta wbar w | D^{++}(D^-)^4(qt q)=0 | Tr(D^{++}j) by Bossard-Ivanov-Smilga (5.4) |
| d^8theta of the adjoint-hyper singlet | free, zero | equals mm at the points tested (where jm=0) |
| d^8theta Tr chi^2 | zero: chi->lambda->D->0 ends after two steps, so chi^2 takes at most four | 3/2 mm at the same points |
| d^8theta (Tr chi)^2 | zero | zero, same reason |
| F in K | none: weight 2 leaves only F itself, a triplet | none |
| F^{+-}L^{+4} and similar | weight too high, or a total harmonic derivative | same |

Single-trace quartics for general k reduce to jj, jm, mm, because reordering v's costs a factor m. At k>=3 there are also double traces such as Tr(v v)Tr(v v), not classified here. They are not disk terms.

Source: BIS 1509.08027v3 (5.1)-(5.7), (4.17), read in text. Their case is an adjoint hyper in higher dimension; the fundamental and zero-dimensional statements are ours.

**Quantum terms.** A Delta correction at weight six is g times a weight-two function. None is supersymmetric on shell: wbar w varies into the wrong charge-conjugation combination of mu wbar and mubar w, and chi^2 into chi lambda. Superspace deformations leave the transformation rules alone, so Delta adds nothing at first order.

**What the superspace list misses (k=1).** `onshell_only.py` (repository engine) finds three classes with Q f ~ 0 that have no second-order completion. Representatives: wbar w times F.L, chi^2 F.L, chi^4 wbar w, where L is the moment map. Their responses at F^4 relative to leading, in D502 units, are 256/15, -12 and -2/5. A first-order Ward identity is therefore not enough, and any string argument must supply second-order closure.

## 3. k>=2: the test

`test_ideal.py` takes the bosonic component of each class and asks whether it is V.dS_0 for any covariant V. It lists all colour permutations and index contractions for V, on random points. If it is not, the class is nontrivial.

| k, number of D3 | trivial | nontrivial classes | distance of jm, mm from the trivial space |
|---|---|---|---|
| 1, 1 | jj | 0 | - |
| 2, 1 | jj (4e-16) | 2 | 0.30, 0.25 |
| 3, 1 | jj (5e-16) | 2 | 0.44, 0.34 |
| 2, 2 | (Tr j)^2 (5e-16) | 3 (jj too, 0.26) | 0.39, 0.29 |

Second test, for mm: its component is nonzero at exact complex solutions with noncommuting chi (values 0.028 to 1.5, residuals below 1e-13). jm vanished at all ~250 solutions found, so point evaluation cannot see it; only the ideal test does. That test rests on double-precision ranks, not a certificate over the rationals.

The harmonic off-shell formalism makes each class a consistent classical deformation with unchanged transformations, so the second-order failure of section 2 does not arise.

**Do the broken supersymmetries exclude them?** Not for jm.
* Only eight of them act on the matrix model alone: shifts of Tr M' with Tr a'. Both classes contain only traceless v, so they are invariant. The Tr lambda shift is broken by the D3 and needs the D3 gaugino, so it gives no restriction at zero background. "Sixteen shifts" is wrong here.
* mm comes from disks with only D(-1) boundary. Those have the full IKKT supersymmetry, and BIS show that no (1,1) dimension-six class exists. So its disk coefficient is zero.

**The jm coefficient.** On the disk mubar(0) M'(x) M'(1) mu(inf) the free-field exponents are x^(-1/2) (ghost -1/4, SO(6) spin -1/4) and (1-x)^(-1) (the same plus SO(4) spin -1/2). Hence, with momenta along a T-dual D5-D9 system,

    B(1/2+s, t) = 1/t + 2 ln 2 + O(s,t).

The pole is vector exchange. The constant is the current-current contact of jm. It is on-shell data, so no redefinition removes it: the coefficient is 2 ln 2 alpha' relative to the exchange. Derived here from exponents only. I did not check the overall sign against an independent calculation. Antoniadis-Benakli-Laugier hep-th/0011281 compute related dimension-six contacts, with four twisted fermions.

## 4. Why a nontrivial class still need not move D4F4

Let Z(F,e) be the integral of exp(-S_0(F)-eX). Work in the frame s lambda=D gamma with no F. There F enters only through Tr(D.F) and a constant F.F term.

* Choose the SU(2) axis along F. Then Tr(D.F) is proportional to Tr D_01=Q(Tr lambda), and X=Q(...). So Z depends on neither, up to boundary terms.
* All F dependence is the constant: Z=C exp(const F^2/g). KNOWN for the leading action, SWY (4.19). `check_gauss.py` confirms it at k=1 through F^12.
* At weight six a constant would be cubic in the triplet F. No such singlet exists.

So c_half=0 for superspace deformations at every k, **if** boundary terms vanish. That hypothesis is not proved. Scaling supports it: one instanton leaving in chi has leading tail R^-2, and a weight-six term would need an invariant function of R alone at relative weight two, whereas the allowed harmonic powers R^0 and R^-4 do not match. Several instantons separating together were not analysed. D310's counterexample (an exact deformation that changes the fourth moment) is not in conflict: there the coupling of the source changes, i.e. the constant term, which is excluded here by the absence of a cubic invariant.

What would overturn this: nonzero flux at infinity for k>=2, or a string term outside the superspace list, such as a k>=2 version of the three first-order classes. I did not run the full BV classification at k>=2.

## 5. Order g (weight eight), k=1

d^8theta K with K of weight 4 (chi^4, chi^2 wbar w, (wbar w)^2, D.D, D.F, D.L, F.L, fermion bilinears), and d^4theta L with L of weight 6 (lambda^{+4}), add nothing beyond functions of D and F, by the count below. Functions G(D,F) are closed since D is inert. At weight four the full quantum complex has H^0=4, spanned by D.D, D.F, F.F and g. PROVED modulo one prime, `w8coh.py 8`. 

**Weight eight: H^0=8 (cochains 863, 2177; ranks 681, 1488), spanned by functions of D and F. NUMERICAL over one prime with a sparse random projection.** I first guessed 10 (six quartics, g times D.D, D.F, F.F, and g^2). Two relations cut it to 8:

    (D.D)^2 = (3/2)(D.F)^2 - (1/2)(D.D)(F.F),     (D.D)(D.F) = -(3/2)(D.F)^2 + (1/2)(D.D)(F.F).

(F.F)^2, g F.F and g^2 appear in no relation. At k=1 the exactness claim, boundary terms included, passes an exact test: all seven functions with at least one D (D.D, D.F and the five quartics) integrate to zero at F^0, F^2, F^4 and F^6, while F.F and (F.F)^2 do not.

So at order g, if the extended master equation holds, Z(F)=C(g) exp(-S_const(F)/g) and only these numbers matter:

1. the (F.F)^2 constant in the disk action;
2. the one-loop F.F constant;
3. the order-g correction to C, the vacuum normalisation.

S_const is the classical action of the dissolved D(-1) relative to the separated one. The repository already has it from the BPS mass formula (D310, BPS.md): -(2 pi/g)(1-cos theta). That is nonzero at F^4. Its relative effect on the F^4 coefficient is -g/(6 pi) if theta is the source, and -g/(2 pi) if b=tan(theta/2) is. The choice of physical source is therefore part of the answer. Numbers 2 and 3 need an annulus and a two-loop calculation. So order g is not expected to vanish by this argument, and it is not computed here.

## 6. Limits

* No full BV classification for k>=2; double-trace classes for k>=3 not covered.
* Section 4 assumes vanishing boundary terms and superspace form. Neither is a theorem here.
* The 2 ln 2 amplitude has no independent check, and no literature search was made for it.
* `w8coh.py`, `onshell_only.py` and `check_gauss.py` use the repository's k=1 engine. The rest is independent of it.

## 7. Reproduce (python -B, exit status nonzero on failure)

`check_algebra.py` (10 s; needs `pts_k2.pkl` from `find_points.py`), `test_ideal.py 1 1 400 99999`, `test_ideal.py 2 1 1000 8000`, `test_ideal.py 3 1 1600 8000`, `test_ideal.py 2 2 1600 8000` (about 1 min each), `dterm.py` (4 min), `onshell_only.py`, `check_gauss.py` (1-2 min), `w8coh.py 8 60`, `w8coh.py 16 2500` (7 min; add `--relations` for the two relations). `scan_points.py` is the exploratory search for solutions with jm nonzero; it found none.
