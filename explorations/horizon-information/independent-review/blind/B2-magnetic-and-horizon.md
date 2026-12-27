# Blind solve B2: magnetic law and horizon record

Solved from the question alone; no repository files or literature read. Labels: PROVED = argument below (not refereed); NUMERICAL = checked in code.

## Problem A

**Setup.** `8 pi rho = (1-(rf)')/r^2` gives, with `K = 1+b^2-alpha^2`, on the exact interval

    h = 3 - lam + K/r^2 - 4b/r,   x u = (K-2br)/r^2,   x u'/u = br/(K-2br).

Put `s = r/b`, `k = K/b^2`. Since `alpha^2+b^2<1`, `k > 2`; any `k>2` is available, with `alpha/b` as small as we like. Define

    P(x) = x u - h = int_0^x t u'(t) dt.

It is positive and strictly increasing. On an exact interval

    P = 2/s - (3-lam),   x^2 u' = 1/s.     (*)

**Which intervals occur (PROVED).** The conditions `0<u'` and `u/x` non-increasing on `(0,x_i]` give `x u/2 <= h < x u` at `x_i` (at `r_i`). Equality on the left would force `u` linear on `(0,x_i]`, contradicting `u''<0` in the exact form. So necessarily

1. `(3-lam) s_i < 2`;
2. `2(3-lam)s_i^2 - 6 s_i + k > 0`;
3. `3 s_i <= k`;
4. `s_i < 1 - alpha/b`.

They are sufficient. Write `g = ln u` against `ln x`. Choose `g'` in `(0,1]`, with prescribed germ at `x_i` and equal to 1 near `x=0`. The ratio `h/(xu)` at `x_i` then takes every value in `(1/2,1)`, by continuity. Extension above `x_f` is trivial. All conditions improve as `r` falls, so any `r_f>0` is allowed.

**A1 (PROVED).** `L < 1/(1-s_i)`. For large `k`, conditions 2 and 3 are void, so only 1 and 4 bind:

- `0 <= lam < 1`: `sup L = (3-lam)/(1-lam)`. This is 3 at `lam=0`.
- `lam >= 1`: `sup L = infinity`.

Never attained: `r_f>0`, and conditions 1 and 4 are strict. Sharp: take `alpha/b -> 0`, `s_i -> min(1, 2/(3-lam))`, `r_f -> 0`. Each single geometry also has `L < b/alpha`.

**A2 (PROVED). Unbounded for a suitable fixed law if and only if `lam > 1`.**

- On one exact piece, `h = 3-lam + Ax - B sqrt(x)`. The law fixes `A = K/Q` and `B = 4b/sqrt(Q)`, hence `k = 16A/B^2` and `s = 4/(B sqrt x)`. One freedom remains: `alpha^2 = 1-(k-1)b^2`, with `b^2` in `(1/k, 1/(k-1))`. So `alpha/b -> 0` is reachable at fixed law.
- `lam>1`: choose a law whose piece contains `s=1` strictly inside. Condition 1 allows this, and large `k` satisfies the others. Then set `s_i` just below `1-alpha/b` and let `alpha/b -> 0`, so `L -> infinity`.
- `lam<=1`: suppose `L -> infinity`. Then `s_i -> 1` along pieces of the law, so by (*) `P(x_i) -> lam-1 <= 0`. Since `P>0` increases, this forces `x_i -> 0` (and `lam=1`). But then `x_i^2 u'(x_i) -> 0`, while (*) requires `1/s_i -> 1`. Contradiction.
- At `lam=1` the supremum over laws is infinite, yet every fixed law has a finite bound. The order of quantifiers matters.
- For `lam>1` not every law is unbounded: its exact piece must reach `s=1`.

**A3 (PROVED).** Exactly, on a piece,

    L = [(1-lam+P_f)/(3-lam+P_f)] [(3-lam+P_i)/(1-lam+P_i)].

Let `x_*>0` be the first zero of `2x^2u'(x) - (3-lam) - P(x)`. It is positive because for `lam<3` this function is negative near 0. If there is no zero, the law admits no exact interval. Then `x_i >= x_*` and, when `lam < 1 + P(x_*)`,

    L < (3-lam+P(x_*)) / (1-lam+P(x_*)),

which is strictly better than A1, and finite at `lam=1`. The bound depends on the law. No uniform improvement exists, by sharpness of A1. The best value for a law is the maximum of the exact formula over its exact pieces (with `k>2`).

## Problem B

**Exact solution of the record.** Let `J = R dl/dv > 0`. The null condition `R' = (F/2) dv/dl` and the affine equation `d^2l/dv^2 = (F_r/2) dl/dv` give

    J(l) = C + (1/2) int_0^l (1-Lam R^2),
    m = (R/2)(1-Lam R^2/3) - R' J,
    dm/dl = -R'' J,   dm/dv = -R'' J^2/R.

One constant `C = J(0)` is left free by the record (equivalently the initial mass). NUMERICAL: ray traced in the reconstructed `m(v)`; agreement `5e-8` or better.

**B1 (PROVED).** Exactly those `R` with

    R(b) < Lam^(-1/2).

- Necessity: `R` increases to the final black-hole horizon `r_h(m_f)`, and `9 Lam m_f^2<1` means `r_h(m_f) < Lam^(-1/2)`.
- Sufficiency: `J>0` iff `C>0`. As `m` is non-decreasing, `m>0` iff `C < C_max = R_0(1-Lam R_0^2/3)/(2R'(0))`. So `C` in `(0,C_max)` works. `R'>0` gives `F>0`. A strong enough pulse then puts the ray exactly on `r_h(m_f)` (intermediate value in the switch-off time).
- Caveat: "strictly concave" permits isolated zeros of `R''`. At an endpoint, `-R''` must have a smooth non-negative extension past it. This is automatic if `R''<0` there.

**B2.** Set `D = (1/2) int_0^b (1-Lam R^2) dl`, `eta = 1 - sqrt(Lam) R(b)`, `rho = sqrt(Lam) R'(b) D`.

For `P>0` solve, in the `(m,R)` plane,

    dR/dm = (1 - 2m/R - Lam R^2/3)/(2P)

through the tip `(m,R) = (1/(3 sqrt Lam), 1/sqrt Lam)`. Let `P_tip` be the unique `P` whose curve passes through `(m_*, R(b))`, `m_* = (R_b/2)(1-Lam R_b^2/3) - R'(b) D`.

**Answer (PROVED):**

    inf F_peak = max{ P_tip , -R''(b) D^2 / R(b) },   never attained.

*Proof.*
- If `dm/dv <= P`, then `dR/dm >= F/(2P)`, so the ray lies on or above the constant-`P` curve. It must end on `r_h(m_f)` strictly before the tip. Hence `P > P_tip(C)`.
- Conversely, constant `P > P_tip(C)`, smoothed at both ends, works by intermediate value.
- Continuity at `b` forces `F_peak >= -R''(b)(C+D)^2/R(b)`.
- Raising `C` lowers `m(b)`. By comparison this raises `P_tip`, and it raises the second term too. So the infimum is approached as `C -> 0+`, which is excluded.

**Two-sided bound (PROVED).** Multiply the curve equation by `R` and integrate, using `R(b) <= R <= Lam^(-1/2)`:

    rho^2 < P_tip (1 - Lam R(b)^2) < (rho + eta^2/2 - eta^3/6)^2.

**Asymptotics as `eta -> 0`**, `rho` bounded below (true if `R'(b)` is, since `D` has a positive limit):

    P_tip = rho^2/(2 eta) + rho^2/4 + O(eta)
          = Lam R'(b)^2 D^2 / (2(1 - sqrt(Lam) R(b))) + Lam R'(b)^2 D^2/4 + O(eta).

- The first two terms are PROVED by the bracket. The next, `eta(rho^2/8 + 2rho/5)`, is a formal expansion; numerically it fits.
- `P_tip` diverges, so it beats the second term if `R''` stays bounded.
- `rho` and `D` are the actual values at `R(b)`. If they vary along a family, expand them too.
- If `R'(b) -> 0` as well, the leading term needs only `eta^2 << rho`. For `rho ~ eta^2`, `P_tip ~ eta^3 p`, with `p` fixed by an Airy equation: `2p psi'/psi = 1` at `z = (2p^2)^(-1/3)(1/2 + rho/eta^2)`, `psi = sqrt3 Ai(z)+Bi(z)`, prime meaning `d/d(delta)` with `z = (2p^2)^(-1/3) delta` (formal; NUMERICAL agreement about 0.4% at `eta=0.01`).
- If `R'(b) -> 0` because the limiting record has a smooth maximum, both terms in the max agree at leading order (`sqrt(Lam)|R''|D^2`), so the max must be kept.

NUMERICAL: `eta=0.01, rho=0.1`: `P_tip=0.502913`; two terms `0.5025`; three terms `0.502913`; bracket `[0.50251, 0.50301]`.

## Confidence

A1 95%, A2 93%, A3 90%, B1 93%, B2 formula 93%, B2 asymptotics 95%.
