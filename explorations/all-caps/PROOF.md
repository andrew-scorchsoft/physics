# The most compact stable star for every sound speed cap

**Status:** written by an AI. One referee, another AI agent, re-derived every step and found no fatal error and no gap. It corrected one remark and some wording. A second one read the corrections and fixed the remark again. No theorem uses it. No specialist has seen it. We make no claim of priority.

| Statement | Status |
| --- | --- |
| **Theorem A.** If hypothesis (H*) holds for a cap `s`, no star with cap `s` that isn't unstable has `C > C_*(s)`, and only the critical linear star reaches `C_*(s)` | PROVED here by hand, given (H*) |
| **Theorem B.** (H*) isn't needed when `s < s0`, for some `s0 > 0` | PROVED here, but the argument gives **no explicit `s0`** |
| **(H*)** for `0 < s <= 1` | PROVED by computer, with every rounding error bounded. Two independent programs agree ([`certificate`](certificate)) |
| **So Theorem A holds for every cap `0 < s <= 1`** | PROVED, computer-assisted |

(H*) concerns linear stars only. It is stated exactly in section 5 and in a form fit for interval arithmetic in section 6. The algebra marked `[id]` is checked by [`scripts/identities.py`](scripts/identities.py).

**Credit.** Yukie Maeda's proof for `s = 1` ([Zenodo 25660854](https://zenodo.org/records/25660854), version 6.0) already has the two main ideas used here:

- a mode equation "whose coefficients contain no derivative of the density", so the sound speed of the background drops out (Part F, equation F.5);
- a comparison of each star with the linear star that has "the same values of 2m/r and 4πr²p", followed by path lifting (Part T, section 3; Parts K and P for general stars).

At `s = 1` Maeda's result also reaches further than ours. It covers slow as well as instant conversion at density jumps (Corollaries P.1 and Z.2), and like ours it rests on a computer-assisted proof. For perturbations that follow the star's own `p(eps)`, Maeda's Theorem V, parts (a) and (c), gives the limit from the same energy test as ours and needs no extra condition, so at `s = 1` we add nothing. (An earlier version of this page said Maeda needed `dp/deps` bounded below near the centre. That's needed only where the result is stated in terms of modes, in Theorem V(b) and Corollary V.4. A cold reader of [G10](../../papers/gravity/gravity-10) caught it.) What this document adds is the argument for a general cap `s`, in a different variable that seems to need no fitted correction (section 5 proves this near the centre). We opened the record for these points but haven't checked its proof. More in [`LITERATURE.md`](LITERATURE.md).

**What Theorem A covers.** Radial perturbations that follow the star's own `p(eps)`, with instant conversion at every density jump. Nothing here covers slow conversion.

## 1. Setting

`G = c = 1`. A static ball of perfect fluid with radius `R`, mass `M`, `C = M/R`, pressure `p(eps)` and finite central values. The pressure is zero at the surface and positive inside.

- `p(eps)` is continuous and piecewise smooth, with `0 <= dp/deps <= s` where `s` is in `(0,1]`. The density may jump at finitely many pressures. It may or may not be zero at the surface.
- Radial perturbations follow the same `p(eps)`, and matter that crosses a jump converts at once.

Write `k0 = 1/s`, `x = ln r`, a prime for `d/dx`, `m(r)` for the mass inside `r`, `g_tt = -e^(2 nu)`, and

```text
v = m/r,   y = 4 pi r^2 p,   z = 4 pi r^2 eps,   w = y+z,   E = 1/(1-2v),   g = (v+y)E = nu'.
```

The softness is a measure `mu` on `x`: `d mu = (deps/dp) dx` where that's finite, plus a point mass at each density jump. The cap says `d mu >= k0 dx`. Write `d mu = k0 dx + d sigma` with `sigma >= 0`. The structure equations are

```text
v' = z - v,      y' = 2y - w g,      dz = 2z dx - w g d mu.                    (1)
```

**At a density jump** every product with `d mu` in this document means the limit of steep, smooth steps. There `v`, `y` and `g` stay fixed and `d ln w = -g d mu`, so a point mass `D` multiplies `w` by `e^(-gD)`.

Since `eps` can't increase outwards, `z <= 3v`. Since `eps - k0 p` can't increase outwards either and is `>= 0` at the surface,

```text
z >= k0 y,   and   (z - k0 y) e^(-2x)   never increases.                       (2)
```

At the centre `v`, `y`, `z` tend to 0, `z/v -> 3` and `y/v -> 3 theta_c`, where `theta_c = p_c/eps_c`. This uses only that `p` and `eps` are finite and have limits at the centre. If the central pressure is one where the density jumps, `eps_c` means the limit as `r -> 0`. The softness may be unbounded there.

A **linear star** has `eps = eps_0 + k0 p`, so `sigma = 0`. Up to scale there is one for each `theta = p_c/eps_c` in `(0,s)`. Here `eps_0 > 0`, and `dp/dr <= -eps_0 (4 pi/3) eps_0 r` makes the radius finite. The value `theta = s` means `eps_0 = 0`, `p = s eps`. That one has `p > 0` for ever and no surface.

### Better variables

```text
q = sqrt(1-2v),    a = (1+y-v)/q,    n = (v+y)/q = q g,    d tau = dx/q,
P = a^2 - 1 - 2n^2 = 2y - n^2,      N = P + z - v.
```

Then `q = a - n`, `2y = a^2 - n^2 - 1`, and `[id]`

```text
da/dtau = P,        dn/dtau = N.                                              (3)
```

Only `N` contains `z`, and nothing contains `mu`. `a` and `n` are continuous at density jumps.

**Lemma 1.** In any star, `n < 1+q`, and `q > 1/3`.

*Proof.* This is Buchdahl's argument. Let `F = e^nu` and `L = F n/r^2`. Then `dL/dtau = (F/r^2)(n^2 + N - 2qn) = (F/r^2)(z - 3v) <= 0` `[id]`. Also `dF/dr = F g/r = r L/q`. Inside the radius `r`, `m(r')/r'^3 >= m/r^3`, so `q(r')^2 <= 1 - (1-q^2) r'^2/r^2`. Hence `F(r) - F(0) >= L(r) int_0^r r' dr'/q(r') >= L(r) r^2/(1+q) = F(r) n/(1+q)`. Since `F(0) > 0`, `n < 1+q`. As `y >= 0`, `n >= v/q = (1-q^2)/(2q)`, so `1-q < 2q`. []

## 2. The zero-frequency mode and stability

### The energy

Let `xi` be the radial displacement and `zeta = r^2 e^(-nu) xi`. For motion of frequency `omega`, Chandrasekhar's equation in the form of Bardeen, Thorne and Meltzer (sources 1 and 2) is `(Pi zeta_r)_r + (Q + omega^2 K_w) zeta = 0`, with

```text
Pi = (dp/deps)(eps+p) e^(lam+3nu)/r^2,     K_w = (eps+p) e^(3 lam+nu)/r^2,
Q  = (eps+p) e^(lam+3nu) [ (nu_r)^2 + 4 nu_r/r - 8 pi p E ]/r^2,     e^(2 lam) = E,
```

and `Pi zeta_r = 0` at the surface. Put `b = (eps+p) e^(lam+3nu)/r^3`, `Gam = g^2 + (4v+2y)E`, and write `d zeta = psi d mu`, so that `psi = -r^3 e^(-nu) Delta p/(eps+p)`. The energy of a displacement, up to a positive factor, is

```text
W[zeta] = int b ( psi^2 d mu - Gam zeta^2 dx ).                               (4)
```

At a density jump `zeta` may jump. Since `d(1/b) = (g/b) d mu` there, the least energy for a given step is `g [zeta]^2/[1/b]`, reached when `b psi` is constant across the layer. That is the jump term in (4), and `[.]` is the outer value minus the inner one.

**Definitions.** A displacement is *allowed* if `xi -> 0` at the centre and `int b psi^2 d mu`, `int b Gam zeta^2 dx` and the kinetic norm `int K_w zeta^2 dr` are finite. A star is *unstable* if `W < 0` for some allowed displacement, *strictly stable* if `W > 0` for every one that isn't zero, and *marginal* if `W >= 0` with `W = 0` for some displacement that isn't zero.

Linear motion conserves kinetic energy plus `W`. `Q/K_w = e^(2nu - 2 lam)[...]` is bounded, because `nu_r/r` is. So `W` is bounded below by a multiple of the kinetic norm, and by the standard energy principle `W < 0` gives a perturbation that grows exponentially. Theorem A doesn't use this. It uses only the definition of unstable above.

### The mode

The zero-frequency mode satisfies

```text
d zeta = psi d mu,        (b psi)' = -b Gam zeta.                              (5)
```

With `X = psi/zeta` this is the mode equation of G08, `X' = -Gam + X(3-g-wE) + kX(g-X)` `[id]`, which was checked independently there. Define, with `f = e^nu/r^3`,

```text
A = (w f/q) psi,        B = f (psi - g zeta).
```

`A` is `-4 pi r^2 Delta p/q`, and `B` is, up to sign, the change of enthalpy at a fixed place. Both are **continuous at density jumps**: `b psi` is constant there and `b` is proportional to `w`, so `w psi` is constant. And `d psi = g psi d mu = g d zeta`, so `psi - g zeta` is constant. They obey `[id]`

```text
dA/dtau = (P/n - 2a) A + w (4 - P/(nq)) B,
dB/dtau = -((a+n)/n) A + (a w/(nq)) B.                                        (6)
```

**The softness has dropped out.** It affects the mode only through `z`. Also `[id]`

```text
q A - w B = w f g zeta.                                                       (7)
```

### The angle

Let `K0 = (a^2-1-2an)/(nq)`, `G = K0 B + aA/(nq)`, and write `(G,B)` in polar form,

```text
G = rho_0 sin t,     B = rho_0 cos t,     so     tan t = K = K0 + (a/(nq)) A/B.  (8)
```

From (6), `[id]`

```text
dt/dtau = Theta(a,n,N; t) = r(t)/a - (N/n) sin 2t,
r(t) = (1+2y) sin^2 t + (1-2n^2) sin t cos t + 2 cos^2 t.                     (9)
```

`t` is a continuous real-valued function, so nothing special happens where `B = 0` (`tan t` infinite). `Theta` contains `z` only through `N`, and linearly.

*Centre.* `n -> 0`, `a -> 1`, `y -> 0` and `N/n -> 2`, because `2y/n` and `(z-v)/n` tend to `2 phi` and `2(1-phi)` with `phi = 3 theta_c/(1+3 theta_c)`. So (9) tends to `dt/dtau = cos^2 t (K-1)(K-2)`. The fixed angle `K = 1`, that is `t = pi/4`, has rate `-1` and attracts. The other, `K = 2`, is the mode with `xi ~ 1/r^2`. The difference `u` of two solutions that stay near `pi/4` as `x -> -infinity` obeys `u' = c u` with `c -> -1`, so it would blow up inwards unless it's zero. Limits of solutions started at `t(x_j) = pi/4` with `x_j -> -infinity` give one. So exactly one solution has `t -> pi/4`. This is the regular mode, and we use it from now on. For it `A/(nB) -> lim w/n`, `B` can be taken positive near the centre, and then `A > 0`. By (6) `(ln|B|)' -> 0`, so `B` grows or decays slower than any power of `r`.

*Zeros of A.* `A = (nq/a) rho_0 (sin t - K0 cos t)`. So `A = 0` exactly when `t = arctan K0 + j pi` for a whole number `j`. At such a point `dA/dtau = w(4 - P/(nq))B`, and `4nq - P = 4v + 2y + n^2 > 0` `[id]`, so `A` crosses zero with the sign of `B`. Both cases (`B > 0` and `B < 0`) mean that **`t - arctan K0` crosses a multiple of `pi` only upwards.** It starts positive and below `pi`. Define

```text
T0(a,n) = pi + arctan K0(a,n)     (between pi/2 and 3 pi/2).                    (10)
```

So `A > 0` up to the first radius where `t = T0`, and `t > T0` from there on.

*Surface.* The coefficients in (6) and (9) stay bounded up to the surface, since `n >= v/q > 0`. So `t` extends continuously to it, even if the density vanishes there and `mu` is infinite. At `y = 0`, `K0 = -(2q+n)/q` `[id]`.

**Lemma 2.** *If `A = 0` at a radius inside the star, the star is unstable. So if a star isn't unstable, `t < T0` inside it and `t <= T0` at its surface.*

*Proof.* Let `x2` be the first such radius, `x2 < ln R`. By (5), `d(b psi zeta) = b(psi^2 d mu - Gam zeta^2 dx)`.

*Centre terms.* `w`, `g` and `n` are of order `r^2`. By (7), `zeta = (r^3 e^(-nu)/g)(qA/w - B)`, and `qA/w - B = o(B)`. So `zeta = o(r^(1-e))` for every `e > 0`. Also `psi = O(r^3 B)`, `b = O(r^-3)` and `Gam = O(r^2)`. So `b psi zeta -> 0` and `int b Gam zeta^2 dx` converges, and therefore so does `int b psi^2 d mu`. The energy of the mode up to `x2` is `b psi zeta` at `x2`, which is 0.

*Outside.* Keep `zeta` constant beyond `x2`, so `psi = 0`. By (7), `zeta(x2) = -B/(f g)`, which isn't zero, because `A` and `B` can't both vanish. This adds `-int b Gam zeta^2 dx < 0`, as `x2` is inside the star. So `W < 0`.

*Allowed?* Take a small radius `r1`. Replace `zeta` by `zeta - zeta(r1)` for `r > r1` and by 0 for `r < r1`. This leaves `psi` alone outside `r1`. The part of `W` inside `r1` tends to 0. Outside, `int b Gam dx <= const/r1` over `r > r1`, so the shift changes the energy by at most `const zeta(r1)^2/r1` plus a cross term that Cauchy-Schwarz bounds by its square root. Both tend to 0. So `W < 0` for a small enough `r1`, and the new displacement vanishes near the centre. If `x2` falls at a density jump, `A = 0` on both sides, so `psi = 0` there and `zeta` is continuous. Nothing changes. []

## 3. Linear stars

Fix `s`. In this section `eps_c = 1`, `rho = 4 pi r^2`, and `theta` runs over `(0,s]`.

**Smoothness.** `v/rho`, `y/rho`, `z/rho` and `t` satisfy a system `rho dU/drho = f(rho,U,theta)` with `f` analytic. Its linear part at the centre has eigenvalues `-3/2` for `v/rho`, `-1/2` for `t`, and 0 for the two components fixed by the central values. None is a positive integer. (For the last two, write `y/rho = theta + rho (...)`, which turns 0 into `-1`.) By the theorem of Briot and Bouquet the solution is analytic in `(theta, rho)` near `rho = 0`, with `v/rho = 1/3`, `y/rho = theta`, `z/rho = 1` and `t = pi/4` at `rho = 0`. Further out, smoothness is the usual dependence on parameters. The solutions extend smoothly a little beyond `y = 0`.

**Variations.** Let `d` in front of a letter (`dv`, `dy`, `da`...) in this section mean the derivative with respect to central pressure at fixed `r` and fixed `eps_0`. As `eps_0` is fixed, `dz = k0 dy`. These derivatives solve the linearised static equations with the star's own `p(eps)`. They are regular at the centre, and `(da, dy/w)` satisfies (6) `[id]`. So this pair is a multiple of the regular `(A,B)`, and `q da = dy + g dv` `[id]`. At the centre `dv`, `dy`, `da` are positive.

**The end of a linear star.** Let `x_e(theta)` be the first `x` where `y = 0` or `A = 0`. *Before the end* means `x < x_e`.

**Lemma 3.** For `0 < theta < s`, up to and including the end:

1. `dv > 0`, and `da > 0` before the end.
2. `W1 = v' dy - y' dv > 0`.
3. `M1 = v' dz - z' dv < 0`.
4. `z > v`.
5. `n^2 < 2 s z`.
6. `r(t) > 0`, for every real `t`, not only the star's own angle.

*Proof.*
1. `da > 0` before the end because `A` starts positive. At a first zero of `dv` we would have `dy = q da >= 0`. If `da > 0`, then `(dv)' = dz - dv = k0 dy > 0`, but `dv` falls to its first zero from above. If `da = 0`, then `dy = dv = 0`, so the regular solution would vanish identically.
2. `W1' = (y'_y - 1 - k0 g) W1 + 2(z - k0 y) q da` `[id]`, where `y'_y` is the derivative of `y'` in `y`. Near the centre `W1 = (const) r^4` with a positive constant: for `4 pi eps_0 = 1` and central pressure variable `y/r^2 = P_c`, `v = (1+k0 P_c) r^2/3` gives `W1 = (2/3) r^4`. The source is non-negative.
3. `M1' = (z'_z - 1) M1 - k0 (g + wE) W1` `[id]`, with `z'_z - 1 = 1 - k0 g`. `M1 = O(r^4)`, so `M1 exp(-int (1 - k0 g))` tends to 0 at the centre, and it falls strictly because `W1 > 0`.
4. Near the centre `z = 3v`. At a first point with `z = v`, `v' = 0` and `M1 = -z' dv < 0`, so `z' > 0`. But then `(z-v)' = z' > 0`, though `z - v` falls to its first zero from above.
5. `0 <= (z-v) q da = v'(dy + g dv)`, and part 3 says `k0 v' dy < z' dv`. So `s z' + g(z-v) > 0`. With `s z' = 2sz - wg` this is `2sz > g(v+y) = n^2`.
6. `r` is positive definite if `(1-2n^2)^2 < 8(1+2y) = 8q(q+2n)`. If `n^2 <= 1/2`, the left side is at most 1 and the right side at least 8. Otherwise let `h1(n) = (2n^2-1)^2 - 8q(q+2n)` at fixed `q`. It is convex for `n^2 >= 1/2` and negative at `n^2 = 1/2`, so it's enough that it's negative at an upper bound for `n`. By part 5, `n^2 < 2sz <= 6v = 3(1-q^2)`, and `n < 1+q`, `q > 1/3` by Lemma 1.
   - `1/3 < q <= 1/2`, at `n = 1+q`: `h1 = 4q^4 + 16q^3 - 4q^2 - 8q + 1`. It is convex there, `-1.47` at `1/3` and `-1.75` at `1/2`.
   - `1/2 <= q <= sqrt(5/6)`, at `n^2 = 3(1-q^2)`: `(2n^2-1)^2 = (5-6q^2)^2 <= 12.25`. And `q^2(1-q^2)` is at least its value `5/36` at the right end, so `8q^2 + 16qn >= 2 + 16 sqrt(15/36) > 12.32`.
   - `q > sqrt(5/6)`: then `n^2 < 1/2`. []

**Lemma 4 (`theta = s`).** *The star `p = s eps` reaches `A = 0` at a finite radius, where `y > 0`. Before that, `z > v` and part 6 of Lemma 3 holds.*

*Proof.* Here `z = k0 y` and (1) is autonomous, so the `x`-derivatives `(v', y')` solve the linearised equations with `dz = k0 dy`. They are regular at the centre, so they are a positive multiple of the regular mode there: `dv = v'`, `dy = y'`. Part 1 of Lemma 3 applies unchanged, so `z - v = v' > 0` as long as `A > 0`. Part 5 holds because `0 < q da = y' + g v'` is the same inequality `2sz > n^2`. So part 6 holds too. If `A` never vanished, `v` would rise for ever, bounded by `4/9`, so `z - v` would be integrable. It has a bounded derivative, so `z - v -> 0`, and the state would tend to a fixed point with `z = v > 0`. There is only one, `v = 2s/(s^2+6s+1)`, and the discriminant of its eigenvalues is `(s^2-42s-7)/(1+s)^2 < 0` on `(0,1]` `[id]`. It's a focus with rate `-(1+3s)/(2(1+s))`, so the approach spirals and `z - v` changes sign. Contradiction. []

**Consequences.** `x_e(theta)` is finite on `(0,s]`, and bounded above, because: the crossing `t = T0` is transversal, so by continuity it happens near the same place for `theta` near `s`; `x_e` is locally bounded on `(0,s)`; and the radius tends to 0 as `theta -> 0`.

**The end function.** For `0 < theta < s` let `x_R(theta)` be the radius where `y = 0`, continue (9) up to it, and put `F(theta) = t - T0` there. `F` is smooth. Since `t` crosses `T0` only upwards, `F <= 0` exactly when `A > 0` all the way inside. We then write `C(theta) = v` at the surface.

- *`F < 0` for small `theta`.* As `theta -> 0` the surface sits at `rho -> 0`, so `t -> pi/4` there, while `T0 > pi/2`.
- *`F > 0` for `theta` near `s`*, by Lemma 4 and continuity.
- *Where `F <= 0`, `dC/dtheta > 0`.* The surface moves by `-dy/y'`, so `C` changes by `dv - v' dy/y' = W1/(wg) > 0`, with `y' = -wg`.

Let `theta_*` be the smallest zero of `F`, and `C_*(s) = C(theta_*)`. This is the *critical linear star*.

**Lemma 5.** *Linear stars with `F < 0` are strictly stable. If `F = 0` the star is marginal.*

*Proof.* Let `zeta_0`, `psi_0` be the mode. By (7) and part 1 of Lemma 3 it can be taken with `zeta_0 > 0`, since `dv` is a positive multiple of `w f zeta`. For an allowed `zeta` put `h2 = zeta/zeta_0`. Then

```text
W[zeta] = int b zeta_0^2 (h2')^2/k0 dx + (b psi_0/zeta_0) zeta^2 at R - the same at the centre.
```

`psi_0/zeta_0 -> 3s` at the centre. There `|zeta| <= int |zeta'| <= (int b zeta'^2 dx)^(1/2) (int dx/b)^(1/2) = o(r^(3/2))`, because `xi -> 0` makes `zeta -> 0`, and `b` is of order `r^-3`. So `b zeta^2 -> 0`. At `R`, `psi_0` has the sign of `A`. If `A > 0` there, `W = 0` forces `h2` constant and then `zeta(R) = 0`, so `zeta = 0`. If `A = 0` there, `W >= 0` and `W[zeta_0] = 0`. []

## 4. The field of linear stars

One linear star isn't enough to compare with. The whole family is. Let

```text
S = { (theta, x) : 0 < theta < s,  x < x_e(theta) },
```

an open set, and send each point to the pair `(v,y)` found in that star at that radius. The Jacobian is `-W1`, up to a positive factor from the choice of parameter. By Lemma 3 it never vanishes. So **near every point of `S`, `(v,y)` are local coordinates.** So are `(a,q)` and `(a,n)`, since `da ^ dq = (dv ^ dy)/q^2`. We don't need the map to be one-to-one. On `S` we have the smooth functions `Z` (the linear star's own `z`) and `t_L` (its angle). Two kinds of derivative appear:

```text
d_a : along a, at fixed q  (that is, fixed v);        d_n : along n, at fixed a.
```

`d_a` acting on a function of `(a,n)` is the sum of its two partial derivatives, because `n = a - q`. Along a linear star `d/dtau = P d_a + (Z-v) d_n`.

**Near the centre.** `(theta, rho) -> (v, y/v)` is analytic at `rho = 0` with `v = rho/3 + O(rho^2)` and `y/v = 3 theta + O(rho)`, so it's invertible there. As `theta` stays in a compact part of `(0,s]`, moving at fixed `v` or fixed `y` by a small amount `e` changes `theta` by `O(e/rho)` and `rho` by `O(e)`. As `Z - 3v = rho^2 (smooth)`,

```text
Z_v -> 3,    Z_y -> 0,    t_L -> pi/4      as rho -> 0.                         (11)
```

**Every star lifts to `S`.** Take any star of section 1, not linear. If `theta_c = s`, (2) gives `z = k0 y` throughout, so `p = s eps` and there is no surface. So `theta_c < s`. Its path `(v(x), y(x))` has `v -> 0`, `y/v -> 3 theta_c`, so near the centre it lifts to a unique path in `S` with `theta -> theta_c`, `rho -> 0`. Because `(v,y)` are local coordinates, the lift continues uniquely until it leaves every compact part of `S`. Let `x0 <= ln R` be the end of the lift. `Z`, `t_L`, `a`, `n` are now functions of `x` along the star. The linear star's own radius at the matching point is generally different from the star's, and `S` uses the linear star's.

**Lemma 6.** *`Delta = Z - z >= 0` for `x < x0`.*

*Proof.* Compare (1) with the same equations along the linear star through the same `(v,y)`:

```text
d Delta = c Delta dx + w g d sigma,       c = 2 - k0 g - Z_v + g Z_y.          (12)
```

`c` is bounded on `(-infinity, x1]` for `x1 < x0`, and `c -> -1` at the centre by (11). `Delta` tends to 0 there, so it's bounded. As `sigma >= 0`, `Delta(x) >= Delta(x') exp(int_{x'}^x c)`. Let `x' -> -infinity`: the right side tends to 0. A density jump raises `Delta`. []

**Lemma 7.** *Let `u = t - t_L`, the star's angle minus the linear star's angle at the same `(a,n)`. Then for `x < x0`*

```text
du/dtau = c1 u + (Delta/n^2) H1,       H1 = n^2 d_n t_L + n sin 2 t_L,          (13)
```

*with `c1` bounded and `c1 -> -1` at the centre. So if `H1 >= 0` along the path, `u >= 0`.*

*Proof.* Let `N_L = P + Z - v`, so `N_L - N = Delta`. Along the star `dt_L/dtau` is the linear star's rate `Theta(a,n,N_L;t_L)` minus `Delta d_n t_L`. So

```text
du/dtau = [Theta(a,n,N;t) - Theta(a,n,N;t_L)] + [Theta(a,n,N;t_L) - Theta(a,n,N_L;t_L)] + Delta d_n t_L.
```

The first bracket is `c1 u`, where `c1` is an average of `dTheta/dt` at angles between `t_L` and `t`. The second is `(Delta/n) sin 2t_L` by (9). At the centre `t` and `t_L` both tend to `pi/4` and `N/n -> 2`, so `c1 -> sin 2t + cos 2t - 2 sin 2t - 4 cos 2t = -1` at `t = pi/4`. For the last claim, `u(x) >= u(x') exp(int_{x'}^x c1 dtau)`, `u` is bounded, and `x' -> -infinity`. []

Everything here is in terms of angles, so the pole of `tan t` plays no part.

**Lemma 8 (how a lift ends).** *Suppose `u >= 0` for `x < x0`. Then either `t >= T0` at `x0` and `x0 < ln R`, so the star is unstable, or `x0 = ln R` and `(v,y)` at the surface is the end point of a linear star `theta_1` in `(0,s)`: `C = C(theta_1)`, with `F(theta_1) <= t - T0` at the star's own surface.*

*Proof.* Pick `x_i -> x0` with labels `theta_i -> theta_1` in `[0,s]`. The linear radii are bounded above (section 3), and can't tend to 0 because `v(x0) > 0`, so take them convergent too. By continuity `(v,y)(x0)` is the point of the linear star `theta_1` at the limit radius, with `y >= 0` and `A >= 0` there.

- *`theta_1 = 0`* is impossible: these stars have `v <= C(theta_i) -> 0` (`v` rises along them, by part 4 of Lemma 3).
- *`theta_1 = s`* is impossible. `Z - k0 y = (1 - k0 theta_i) rho -> 0`, so (2) and Lemma 6 give `z = k0 y` at `x0`. If `x0 < ln R`, (2) keeps `z = k0 y` outside `x0`, so `p = s eps` there and the pressure never reaches zero. If `x0 = ln R`, `y = 0`, but `y > 0` at every finite radius of the star `theta = s`.
- *So `0 < theta_1 < s`.* If `y > 0` and `A > 0` at the limit point, it lies in `S`. Zeros of `y` and `A` are crossings, so `x_e(theta_i) -> x_e(theta_1)`. The limit radius is then at most `x_e(theta_1)`, and it isn't `x_e(theta_1)` itself, where `y` or `A` vanishes. Then `(v,y)` are coordinates near it, and the lift would pass through it and go on. So `y = 0` or `A = 0` there.
- *If `y > 0`*, then `A = 0`, so `t_L -> T0`, and `u >= 0` gives `t >= T0` at `x0`. Since `y > 0`, `x0 < ln R`. By Lemma 2 the star is unstable.
- *If `y = 0`*, `x0 = ln R`. Then `t_L -> T0 + F(theta_1)` and `F(theta_1) <= 0`, since `A >= 0` up to the end. And `u >= 0` gives `F(theta_1) <= t - T0`. []

## 5. The hypothesis, and Theorem A

On `S` define

```text
c = a ( n d_a t_L + sin 2 t_L ) / r(t_L),         h = 1 - c P/n.               (14)
```

Both are finite everywhere on `S`, by part 6 of Lemma 3. (In terms of `m = n^2 tan t_L`, which is convenient but has a pole, `c = n (d_a m)/R1` with `R1 = dm/dtau`.) Applying `d/dtau = P d_a + (Z-v) d_n` to `t_L` and using (9),

```text
P (n^2 d_a t_L + n sin 2t_L) + (Z-v) H1 = n^2 r/a,    so    H1 = n^2 r h / (a (Z-v)).     (15)
```

So `H1` and `h` have the same sign.

> **Hypothesis (H\*) for the cap `s`.** At every point of `S`: `h > 0`, and also `c >= 0` wherever `P <= 0`.

Where `P <= 0`, `c >= 0` implies `h >= 1`. So (H\*) says: `c P/n < 1` where `P > 0`, and `c >= 0` where `P <= 0`. It's enough for Theorem A but more than it needs: `c >= 0` is used only in Lemma 9, as a limit at the surface of stars with `F = 0`.

**Lemma 9.** *Under (H\*), `F` has exactly one zero, `theta_*`. So `F < 0` exactly on `(0, theta_*)`, `C(theta)` rises strictly on `(0, theta_*]`, and linear stars lose stability once.*

*Proof.* Section 3 gives at least one zero. We show that `dF/dtheta > 0` at each zero, so there can't be two. (Between two neighbouring zeros a smooth function that rises through both would have to fall through a third.)

At a zero, `t = T0` with `tan t = K0` finite, so we may use `m = n^2 tan t`. `t - T0` has the sign of `m - m0`, where `m0 = n^2 K0`. Follow the surface point as `theta` rises. It stays on `y = 0`, where `v` rises by section 3. There `a = sqrt(1+n^2)` and `n = v/q`, so `dn > 0`, `da > 0`, `dq < 0`. In coordinates `(a,q)` the slope of `m_L` in `q` at fixed `a` is `-d_n m_L`. So

```text
dm_L = (d_a m_L) da + (d_n m_L) |dq|.
```

By continuity (H\*) gives `d_a m_L >= 0` here, since `P = -n^2 < 0`, and `d_n m_L >= 0`. On `y = 0`, `m0 = -n^2 (2 + n/q)`, which falls strictly as `n` rises and `q` falls. So `d(m_L - m0) > 0`. The functions are smooth at such a point, because linear stars extend smoothly beyond `y = 0` and `A = 0`. This also covers stars that end with `A = 0` at `y > 0`: for them `F > 0`, so they are not zeros of `F` and need no separate argument. []

**Theorem A.** *Let `0 < s <= 1` and assume (H\*) for `s`. If a star of section 1 isn't unstable, then `C <= C_*(s)`. Equality holds only for the critical linear star. So every strictly stable star has `C < C_*(s)`, and no smaller limit works.*

*Proof.* If the star is linear and not unstable, `F <= 0` by Lemma 2, and Lemma 9 gives the claim. Otherwise lift it to `S`. By (15) and Lemma 7, `u >= 0` for `x < x0`. The star isn't unstable, so by Lemma 8 it ends at the end point of some `theta_1`, and `F(theta_1) <= t(R) - T0 <= 0`, using Lemma 2. By Lemma 9, `theta_1 <= theta_*` and `C = C(theta_1) <= C_*(s)`.

*Equality.* If `C = C_*(s)`, then `theta_1 = theta_*`, so `0 = F(theta_*) <= t(R) - T0 <= 0`. Hence `u -> 0` at the surface. By (13), `u(R) >= u(x) exp(int_x^R c1 dtau) >= 0`, and `c1` stays bounded up to the surface, so `u = 0` at every `x`. Then (13) gives `Delta H1 = 0`. In `S`, `H1 > 0` by (H\*), so `Delta = 0` at almost every `x`. A jump could only raise `Delta`, so `Delta = 0` throughout. By (12) `sigma = 0`, so the star is linear, and it's the one with `F = 0`. By Lemma 5 it is marginal, so strictly stable stars have `C < C_*(s)`.

*Sharp.* Linear stars with `theta < theta_*` are strictly stable by Lemma 5, and `C(theta) -> C_*(s)`. []

**If only `h > 0` is known**, the same proof without Lemma 9 gives `C <= sup { C(theta) : F(theta) <= 0 }`.

### Remark: why no correction is needed near the centre

The comparison needs one sign: how the linear star's angle and the star's own angle separate when `Delta > 0`. In terms of `m = n^2 tan t` that sign is the sign of `h = d_n m_L (Z-v)/R1`, by (14) and (15). Near the centre, with `rho = 4 pi r^2 eps_c` and `theta = p_c/eps_c`,

```text
n = (1/3 + theta) rho + ...,   Z - v = (2/3) rho + ...,   tan t_L = 1 + O(rho),
d_n m_L = 2n (1 + O(rho)),     R1 = 4 n^2 (1 + O(rho)),
so   h -> 2n (2/3) rho / (4 n^2) = 1/(1+3 theta) > 0.        [id]
```

The derivative of `t_L` doesn't affect the limit, because `d_n = q d_v - n d_y` and `t_L` is smooth in `(theta, rho)`, so `n^2 d_n t_L = O(rho^2)` while `n sin 2t_L` is of order `rho`. So for each `theta` in `(0,s]` the plain comparison has the right sign near the centre, at leading order and for every cap. For each `theta`, this part of (H\*) is PROVED. It says nothing about points further out, or about how far "near" reaches as `theta -> 0`.

**Maeda's variable behaves differently.** Maeda uses `-4 pi r^2 Delta p/(xi/r)`, with `xi` the displacement, which is `b = w psi/zeta` in our notation (in this remark only, `b` means this). If the perturbation has softness `kp` and the background any softness, `[id]`

```text
b' = -w Gam + b (5 - 2g - wE) - kp b^2/w.
```

The background's softness has gone, but `kp` hasn't. Maeda's reference problem fixes it at 1. The matching choice for a cap `s` is `kp = k0`. Let `D = b - b_L`, with the linear star's `b_L` at the same `(v,y)`. As in Lemma 7, `D' = (...) D - Delta S_b + O(Delta^2/w)`, and showing `D <= 0` this way needs `S_b >= 0`. But

```text
S_b = db'/dz - (d/dv - g d/dy) b_L = 9s - 9s - (2/15)(1 + 15s - 9(1-s) theta) rho + ...        [id]
```

The leading terms cancel, and what's left is negative for every `theta <= s`. So `S_b` has the wrong sign near the centre, for every cap.

That doesn't settle the sign of `D` for every star. If the softness is bounded near the centre, `Delta` is of order `rho^2` there, so `Delta S_b` and `Delta^2/w` are both of order `rho^3`. Near the centre `D <= 0` fails for stars slightly softer than the linear one, and the quadratic term restores it for much softer ones. At `s = 1` and `theta = 0.3`, `D` near the centre is positive for softness 1.5 and 2, and negative for 4, 8 and 20 (NUMERICAL, [the referee's own code](reviews/referee-4/dsign.py); [`scripts/slow_variable.py`](scripts/slow_variable.py) shows the change of sign between 1.5 and 3). Further out the sign can change: for softness 1.5 and 2, `D` turns negative before the surface. An earlier version of this remark dropped the quadratic term.

At `s = 1`, `-S_b = (32/15) rho = (16/5)(2m/r)`, which matches the value Maeda reports before adding the correction `H` (Part T, equation T.6 and the note after Corollary T.6).

**Which stars each variable suits.** `w psi`, and so `b`, is continuous at a jump if matter there converts slowly, because then `Delta p` and `xi` are both continuous. Our `m` is built from `psi - g zeta`, which is continuous if matter converts at once (section 2), and its equation is free of the softness only when the perturbation follows the star's own `p(eps)`. That's why Theorem A is stated only for instant conversion with perturbations that follow `p(eps)`.

**What this says about marginal stars.** By definition a marginal star isn't unstable, so Theorem A covers it: it has `C <= C_*(s)`, with equality only for the critical linear star. We don't show that a star with `A = 0` exactly at its surface is marginal in general. We don't need it.

## 6. The hypothesis in a form for interval arithmetic

`c` obeys a linear equation, coupled to one more quantity, `Om = -n (d_a Z)/(Z-v)`. It's positive: `d_a Z = q M1/W1 < 0`. In this section `t` is `t_L` and `z` is `Z`. Put

```text
r_n = (4 cos^2 t - 4n^2 sin t cos t - 2a^2 sin^2 t)/r,
r_a = (n/a) ((a^2+n^2) sin^2 t - (1-2n^2) sin t cos t - 2 cos^2 t)/r.
```

These are `n/R1` times the partial derivatives of `R1(a,n,m)` in `n` and in `a`. Then

```text
dOm/dtau = k0 n (nq + w)/(z-v) + Om [ 3q - k0 n - 2a + 4n + N/n - 2q z'/(z-v) ] - (P/n) Om^2,
dc/dtau  = h (r_n + r_a + Om) - c [ 2a - 4n - N/n + ((z-v)/n) r_n ].             (16)
```

*Derivation.* `d_a` and `d_n` commute, as they are the coordinate derivatives in `(a,q)`, up to a sign. Apply `d_a` to the two identities `P d_a Z + (Z-v) d_n Z = q z'` and `P d_a m + (Z-v) d_n m = R1`. Use `d_a P = 2a - 4n`, `d_a v = 0`, `d_a y = q`, `d_a g = 1/q`. Eliminate `d_n Z` and `d_n m` with the identities themselves. Then divide by `Z - v` and `R1` `[id]`. [`scripts/crosscheck.py`](scripts/crosscheck.py) compares the solutions with a separate calculation from variations; they agree to about 1 part in a million.

**Scaled variables.** Let `theta = s th`, `rho_s = 4 pi eps_c r^2/s`, and

```text
v = s rho_s V,    y = s^2 rho_s Y,    z = s rho_s Zs,    Zs = 1 - th + Y,    nn = (V + sY)/q.
```

The state is `(V, Y, t, Om, c)` and everything below is regular on `0 <= s <= 1`, `0 <= th <= 1`, `rho_s >= 0`:

```text
n = s rho_s nn,   a = q+n,   q = sqrt(1 - 2 s rho_s V),   P/n = s(2Y - rho_s nn^2)/nn,   (z-v)/n = (Zs-V)/nn,
k0 n = rho_s nn,   N/n = P/n + (z-v)/n,   k0 n(nq+w)/(z-v) = rho_s nn (nn q + Zs + sY)/(Zs-V),
z'/(z-v) = (2 Zs - rho_s nn (Zs+sY)/q)/(Zs-V),
V' = Zs - 3V,      Y' = -rho_s nn (Zs+sY)/q,      ' = 2 rho_s d/d rho_s = (1/q) d/dtau,
K0 = 2sY/(nn q) + (n-2a)/q.
```

**What has to be shown.** For every `s` in `(0,1]` and `th` in `(0,1)`, along the solution that starts at the centre, for `rho_s > 0` up to the first point where `Y = 0` or `t = pi + arctan K0`:

```text
(I1)  c P/n < 1   where P > 0;          (I2)  c >= 0   where P <= 0.
```

A single condition that implies both is `c >= 0` and `c P/n < 1` everywhere.

**The edges.**

| Edge | What happens there |
| --- | --- |
| `rho_s -> 0` (centre) | Fixed point `V = 1/3`, `Y = th`, `t = pi/4`, `Om = 0`, `c = 1/2`. Rates in `x`: `-3, 0, -1, -3, -1`, so it attracts, with `Y` a parameter. A box that the flow enters is enough. There `h = 1/(1+3s th) >= 1/4`, so nothing is tight |
| `s -> 0` | Regular. At `s = 0`, `P/n = 0`, so (I1) is trivial, and the sign of `P` is that of `2Y - rho_s V^2` |
| `th -> 0` | The star ends at small `rho_s`, so it's covered by the box at the centre |
| `th -> 1` | Regular. The run ends with `t = T0` at finite `rho_s` (Lemma 4) |
| The end | `Y` and `t - T0` cross zero transversally. Run until an enclosure is past one of them. `Zs - V` is positive there (Lemma 3), and has to be enclosed away from 0 |
| Pole of `tan t` | Never appears. `r_n`, `r_a` and `r` are regular in `t`, and `r > 0` |

*Why `c -> 1/2`, `Om -> 0`.* Near the centre `t = pi/4 + rho (smooth)`. At fixed `v`, `da` is of order `rho dtheta` and `dt` is of order `rho dtheta`, so `d_a t_L` is bounded and `n d_a t_L -> 0`. As `r -> 2` and `sin 2t -> 1`, (14) gives `c -> 1/2`. Likewise `d_a Z = O(rho)`. The equations for `c` and `Om` have rates `-1` and `-3` there, so these are their only bounded solutions.

**An alternative to (I1) that needs only `(V,Y,t)`.** Let `beta = a^2 - 1 = 2y + n^2`, `K = tan t` and

```text
T1 = 2 beta + 2n^2 (1-beta) K - K^2 (a^2 beta - 4a^2 n^2 + 2n^4).
```

**Lemma 10.** *If `T1 cos^2 t > 0` wherever `P > 0`, then (I1) holds.*

*Proof.* From (16), `[id]`

```text
dh/dtau = -h (P/n)(r_n + r_a + Om) + (1-h) (z-v) 2n T1/(a P R1),
```

and `T1/R1` is regular at the pole. At `P = 0`, `dP/dtau = -4n(z-v) < 0`, so `P` is positive from the centre to some point and negative after it. Near the centre `h` is near `1/(1+3 theta) > 0`. At a first zero of `h` with `P > 0` we would have `dh/dtau > 0`, though `h` falls to its first zero from above. []

## 7. Theorem B: small caps

**Theorem B.** *There is an `s0 > 0` such that the conclusion of Theorem A holds for every `s < s0`, without assuming (H\*). The argument gives no explicit value for `s0`.*

*Proof.* Work in the scaled variables.

*At `s = 0`* the equations are those of a gas at one temperature. With `V1 = rho_s V` and `u1 = Zs/V`, `V1' = V1(u1-1)` and `u1' = u1(3-V1-u1)`. They don't involve `th`, except that `Y = Zs - 1 + th`. The mode is `K = (2u1 - 4 + V1)/(2 - V1)` `[id]`, which starts at 1, and `K0 = -2`. So `t = T0` first where `2 u1 = V1`. Lemma 0 of [the proof for gas clouds](../critical-cloud/PROOF.md) says that this happens at a finite point, `V1 = v* = 2.4345...`, that `u1 > 1` up to and at it, and that `2u1 - V1` falls strictly there. So choose `rho_1` a little beyond it, with `Zs - V` positive on `0 <= rho_s <= rho_1` and `t > T0` at `rho_1`.

*Bounds.* On `0 <= rho_s <= rho_1`, `0 <= th <= 1`, `s = 0`, the equations (16) for `Om` and then `c` are linear (as `P/n = 0`) with bounded coefficients, since `r = K^2 + K + 2` up to the factor `cos^2 t`, which is positive definite. By Briot and Bouquet at the centre and continuous dependence outside it, for `s <= s1` the solution `(V,Y,t,Om,c)` exists up to `rho_1` for every `th` in `[0,1]`, is bounded by a constant independent of `s` and `th`, and has `t > T0` at `rho_1`. (Where a star's surface comes first, the equations are just continued to `Y < 0`.) So every end lies before `rho_1`. There `|P/n| <= const s`, so `|c P/n| < 1` for `s` small. That is `h > 0`.

*One zero of `F`.* Lemma 9 used `d_a m_L >= 0` at the surface. Here we don't know the sign of `c`, but it isn't needed. On `y = 0`, `da = (n/a) dn`, `d_a m_L = c R1/n`, and `R1 = n^2 r/(a cos^2 t)` is at most `const n^2`, as `tan t = K0` is near `-2`. So `|(d_a m_L) da| <= const n^2 dn`, while `-dm0 >= 4n dn`. As `n = O(s)`, the second wins for small `s`. So `d(m_L - m0) > 0` at each zero, as in Lemma 9.

The proof of Theorem A uses only `h > 0` and the conclusion of Lemma 9. []

## 8. Numerical evidence for (H\*)

The proof of (H\*) is in [`certificate`](certificate). This section came first and shows how much room there is.

**NUMERICAL.** Ordinary double precision, not a proof. [`scripts/hypotheses.py`](scripts/hypotheses.py) solves the scaled system for 54 values of `th` at each cap:

| `s` | smallest `h` | `1/(1+3s)` | smallest `c` | smallest `c` where `P <= 0` | smallest `(z-v)/v` |
| --- | --- | --- | --- | --- | --- |
| 0 | 1 | 1 | 0.5000 | 0.5001 | 0.217 |
| 0.0001 | 0.999700 | 0.999700 | 0.5000 | 0.5001 | 0.217 |
| 0.01 | 0.970874 | 0.970874 | 0.5000 | 0.5001 | 0.225 |
| 0.1 | 0.769231 | 0.769231 | 0.5000 | 0.5002 | 0.280 |
| 1/3 | 0.500000 | 0.500000 | 0.5000 | 0.5003 | 0.357 |
| 0.6 | 0.357143 | 0.357143 | 0.5000 | 0.5004 | 0.392 |
| 1 | 0.250001 | 0.250000 | 0.5000 | 0.5005 | 0.408 |

- The worst value of each is at the centre, where it's known exactly. So the numbers suggest `c >= 1/2` and `h >= 1/(1+3s)` everywhere. That is a CONJECTURE. The certificate proves only the signs that (H\*) needs.
- `T1`, divided by `(beta+n^2)(1+K^2)`, stays above 0.31 where `P > 0`.
- [`scripts/layered.py`](scripts/layered.py) tested Lemmas 6 and 7 directly on random layered stars with density jumps: 300 stars and 1,500 points at each of `s = 0.01, 0.1, 1/3, 0.6, 1`. Neither `Delta >= 0` nor `u >= 0` failed by more than 1e-9.
- The critical linear stars give `C_* = 0.27073365` at `s = 1/3` and `0.35404249` at `s = 1`, as in G08.

## 9. Why simpler comparisons fail

- **The linear star with the same central ratio** isn't an upper bound. At `s = 1/3` take `p_c = 1`, softness 3, 7.34077, 3 in the layers split at `p = 0.84533` and `0.93265` (from the surface inwards), a density jump of 2.18597 at `p = 0.84533`, and surface density 2.87775. No zero of `A` was found inside, and `C = 0.20503`. The linear star with the same `p_c/eps_c` has `C = 0.16820`.
- **The critical linear star alone** doesn't work either. At `s = 1/3` and `v` near 0.12, linear stars with `theta/s = 0.3`, `0.5` and `0.792` have `K = 1.73`, `1.79` and `1.92`. A star can be behind the critical one at the same `v`.

## 10. What this doesn't cover

Slow conversion at a density jump, perturbations stiffer than the background, rotation, magnetic fields, elastic or anisotropic matter, an outside pressure, and non-radial perturbations (these can only make fewer stars stable, so the upper limit survives them).

## Sources

1. S. Chandrasekhar, Astrophys. J. 140, 417 (1964), for the pulsation equation and its variational form.
2. J. M. Bardeen, K. S. Thorne and D. W. Meltzer, Astrophys. J. 145, 505 (1966), for the form used in section 2.
3. Y. Maeda, *Radial stability of relativistic stars with sound speed at most the speed of light: the compactness bound GM/(c²R) ≤ 0.35404… under the stability condition of the reference formulation*, version 6.0, [Zenodo 25660854](https://zenodo.org/records/25660854). Opened for the points credited above. Not refereed, and we haven't checked its proof.
4. G08, [How compact can a star be if sound is slow?](../../papers/gravity/gravity-08), Section 1, for the mode equation.

5. K. D. Kokkotas and J. Ruoff, [gr-qc/0011093](https://arxiv.org/abs/gr-qc/0011093). The referee opened it and matched the pulsation equation, its kinetic weight and the surface condition with section 2.

Sources 1 and 2 are cited through G08. We didn't open them for this document.
