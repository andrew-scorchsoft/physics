# Sealed derivation: tau dependence of R^2, D^2RF^2 and D^4F^4 on one D3-brane

**How blind was this? Partly.** Before starting, my inherited context had already told me:

- the conjecture that the three charged coefficients are one function, with normalisations;
- the candidate `4 pi^4 sigma_{-1}(k) Q_k`, and that it means no algebraic fluctuation factors;
- the phrase "nonlinear symmetry transfer", which hints at the method.

LSWY (1503.02077v3), which I was told to read, derives harmonic D^2RF^2 and R^2. I opened no other file in the repository and did no web search. I saw the file names of other papers in the scratch folder but did not open them. So this is an independent derivation, not a blind prediction.

**Criteria.** I should have written these down before calculating and did not; they are how I judged the result.

- *First-order equation:* no local vertex with one extra tau.
- *Second-order:* one-tau vertices exist, mixed tau-taubar ones do not.
- *No equation:* a mixed local vertex exists and nothing else fixes it.
- *Functions related:* no consistent amplitude set has one coefficient zero and another non-zero.
- *Method fails:* it also makes a known non-harmonic coefficient harmonic.

## Set-up

With `T=q^2` the transverse momentum squared and `S=(p1+p2)^2`, each basic amplitude has no free odd directions. So it is the DBI-order amplitude times one function:

- two bulk legs: `1 + f_R S T`
- one bulk, two open: `1 + f_1 T^2`
- four open: `1 + f_4 (s^2+t^2+u^2)`

These define the functions, in canonical normalisation and Einstein frame. `S` and `T` have the same units.

## 1a. One extra tau: no first-order equation

Local vertices exist in all three cases, at total odd degree 8, with conjugates for taubar: `delta^8(Q)`, `delta^8(Q)[12]^2` and `delta^8(Q)([12]^2[34]^2+perms)`.

## 1b. Tau and taubar: odd degree 16

**R^2 (p^4): no local vertex. PROVED, given polynomial dependence on bulk spinors.**

1. Put all momenta in a (2+1)-plane. Each bulk spinor becomes `(x_i,y_i)` times the identity on 8 labels. Supersymmetry becomes four copies of `Q=x.eta, Qbar=x.d/d eta` with `x.x=0`, and four copies with `y`.
2. Boost invariance gives degree 4 in `x` and 4 in `y`. Per copy the solutions are `x`, `*x`, and two-forms `w+`, `w-`. In SO(4) spinors `x = l l'`, `w+ ~ l l` and `w- ~ l' l'`. Counting degrees at p^4 forces equal numbers of `w+` and `w-` in each sector.
3. Send leg 1 soft. Little-group invariance allows only `eta_1^0` and `eta_1^8`, so the vertex becomes `c0 u^8 + c8 v^8`, with `w+- = u +- v` up to scale.
4. The unbalanced terms give `c0+c8=0` and `c0-c8=0`. Both vanish, so the mixed coefficient cannot be adjusted.

The same counting excludes p^6 and stops working at p^8, where D-terms begin.

Hence `4 y^2 d_tau d_taubar f_R = a f_R + b f_1`, with constants `a,b`. `f_4` cannot appear: each of its four open legs would have to end on a single bulk leg, and the dilaton does not mix with an open state. I take the possible p^2-order source `f_0` to be zero, from LSWY.

**D^4F^4 (p^8): linear supersymmetry gives no equation.** `Qbar^8` acting on the singlet of `(theta^2)^4` is `24([12]^2[34]^2+perms)`, which is non-zero. So `delta^8(Q) Qbar^8 (theta^8 eta^8)` is a local tau-taubar dressing. Any equation for `f_4` has to come from the broken symmetries.

**D^2RF^2 (p^6):** LSWY argue for a second-order equation. I did not check their vertex classification separately; section 2 makes it unnecessary.

## 2. The three functions are related

I use broken translations (order 0 in a soft scalar) and broken rotations (order 1). To order 1, a soft scalar is a tilted brane.

**f_4 = f_1.** Take one bulk and three open legs.

- The only odd invariant is `chi=[23]th1+[31]th2+[12]th3`. So the amplitude is the DBI one times `G(s,t,u)`.
- Locality gives `G = a(s^2+t^2+u^2) + b(s+t+u)^2`. The pole at `s+t+u=0` gives `a=f_4`.
- With leg 1 soft, covariance requires `G = f_1 t^2 + O(p_1^2)`. That forces `b=0` and `a=f_1`.

Order 0 alone gives only `a+b=f_1`. The rotation is essential.

**f_1 = f_R.** Take two bulk and one open leg.

- The whole amplitude is fixed by `A(taubar,tau,phi_i) = q_1 P(t1,t2) + q_2 P(t2,t1)`, which has no poles.
- The soft rule gives `P = f_R t2^2 + x(t1-t2)^2`.
- In the taubar, two-form, photon component, `x` produces a double pole at `t2=0`. So `x=0`.
- The remaining simple pole is the DBI residue times `f_R t1^2`. Factorisation requires `f_1 t1^2`.

So **f_R = f_1 = f_4 = f**.

**Test not used in the derivation.** The disc amplitudes give `zeta(2)/4` (times `y`) for all three, signs included.

## 3. Equation and Fourier modes

The system reduces to `y^2(d_x^2+d_y^2) f = a f`. I did not calculate `a` from factorisation. The disc term `f ~ y` requires `a=0`, so **f is harmonic**, including `f_4`.

- **k != 0:** only `exp(-2 pi|k|y)` and the growing solution. Each charge has one constant and no series in `1/y`.
- **k = 0:** `alpha y + beta`. Massless-loop logarithms can add a constant source, hence a `ln y` term. Subtraction constants may then differ between the three functions. They do not depend on tau, so they cannot affect `k != 0`.

Supersymmetry does not fix the numbers at each `k`. That needs SL(2,Z) or an instanton calculation.

## 4. Does it prove too much?

- **Mixed vertex:** the obstruction disappears at p^8, as it should.
- **Next order:** the soft rule fixes `G` in terms of `f_2` except for a free `s t u` term, so D^6F^4 is not tied to D^4RF^2. The disc agrees: the coefficients are `zeta(3)` and `zeta(3)/4`.
- **Non-zero a:** bulk R^4 and D^4RF^2 have `a=3/4`. The modes are then `sqrt(y)K_1`, with a correction `3/(16 pi|k|y)`. Nothing here sets `a` to zero without the disc input.

## 5. First step I can't justify

**The order-1 (rotation) soft theorem for the exact, non-perturbative amplitude once massless loops are removed.** LSWY quote only order 0. If order 1 failed, `b` and the soft conditions on `P` would be free, and the three functions could separate. In particular `f_4` would have no equation.

Later assumptions, in order:

1. Bulk exchange between brane vertices can be treated as a loop and removed without leaving charged local terms.
2. All p^2-order corrections vanish exactly (`f_0=0`).
3. Instanton-sector amplitudes have only the listed massless poles.
4. `a` is the same constant in every sector, fixed by the disc.

The algebra is a PROVED conditional statement. The physical claim depends on these assumptions. No one else has checked it.

`check_sealed_tau.py` tests sections 1b to 4 (about 12 seconds). Two parts are argued here rather than computed: the degree count for four copies, where the script checks one and two copies directly, and the tilted-brane rule, which the script takes as input.
