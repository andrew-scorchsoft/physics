# Proof: the critical isothermal cloud is the most compact one that isn't unstable

**Status:** written by an AI, no specialist has checked it. See the [README](README.md) for how it was checked and what was already known.

## Setting

Newtonian gravity. A static ball of fluid with radius `R`, mass `M`, pressure `P(rho)` and finite central density. The pressure outside is constant, `P_ext >= 0`.

- `P(rho)` is continuous and piecewise smooth, with `0 <= dP/drho <= s^2`, and the density may jump at finitely many pressures.
- Radial perturbations follow the same `P(rho)`, and matter that crosses a jump converts at once.

**Stability.** Let `W` be the second variation of the energy plus `P_ext` times the volume, written out in (5). A displacement is *allowed* if `xi -> 0` at the centre and both `W` and its kinetic norm are finite. A cloud is *unstable* if `W < 0` for some allowed radial displacement, *strictly stable* if `W > 0` for every one that isn't zero, and *marginal* if `W >= 0` and `W = 0` for some displacement that isn't zero. The kinetic norm is `int rho xi^2 dV`. If `W < 0` the cloud really does run away. Take `W` as the actual second derivative of the energy, which is (5) times a positive constant. Linear motion conserves the kinetic energy plus `W/2`. Because `4Gm/r^3 <= (16 pi/3) G rho_c`, `W` is at least `-(16 pi/3) G rho_c` times the kinetic norm. So the energy principle gives a perturbation that grows exponentially.

Density can't increase outwards. Let `m(r)` be the mass inside `r`, `x = ln r`, a prime be `d/dx`, and

```text
v = G m/(r s^2)      u = 4 pi r^3 rho/m      f = xi/r   (xi = radial displacement)
```

Write the softness as a measure `mu` on `x`, defined by `v d mu = -d ln rho`. Where `dP/drho > 0` this is `d mu = (s^2/(dP/drho)) dx`, and each density jump gives a point mass. Since `dP = -s^2 rho v dx`, the cap says `d mu >= dx`. Hydrostatic balance and the definition of mass give

```text
v' = v(u-1),      du = u(3-u) dx - u v d mu,      dm = m u dx.                 (1)
```

**At a density jump** every product with `d mu` in this document means the limit of steep, smooth steps. So a point mass `D` lowers `ln rho` and `ln u` by `v D`, with `v` and `m` continuous. The changes in the mode variables are given after (3).

At the centre `u -> 3` and `v -> 0`, and `0 < u <= 3` everywhere inside the cloud.

**The isothermal curve.** With `mu = x` and a regular centre, (1) is one curve `u = U(v)`, whatever the central density. It's the Bonnor-Ebert family, and

```text
v' = v(U-1),      U' = U(3-v-U).                                               (2)
```

**Lemma 0.** The curve starts at `(v,u) = (0,3)`. `v` rises and `U` falls until `U = 1` at some `v_max > 2`. Before that, `2U = v` at exactly one point `v*`, and `2 < v* < v_max`.

*Proof.* Near the centre `U = 3 - 3v/5 + ...`, so `U + v > 3`. Where `U + v = 3` and `U > 1`, `(U+v)' = v(U-1) > 0`, so `z = U + v - 3` stays positive as long as `U > 1`. Then `v' > 0` and `U' < 0`. `v` stays bounded, because a large `v` makes `U'/U` very negative and brings `U` down to 1. If `U` stayed above 1 for ever, the curve would converge to a fixed point with `v > 0` and `u >= 1`. The only one is `(2,1)`. It's a focus (`L^2 + L + 2 = 0`), so nothing reaches it monotonically. So `U` reaches 1. Since `z' = v(U-1) - U z`, `z` times `exp(int U)` rises, so `z > 0` still holds there and `v = v_max > 2`. Now `2U - v` falls strictly from 6 to `2 - v_max < 0`, so it vanishes once, at `v*`. There `3v*/2 = U + v > 3`, so `v* > 2`. []

Numerically `v* = 2.434503` with `U(v*) = 1.217252`, and `v_max = 2.517551`. The proof doesn't use these digits.

## Theorem 1

**If a cloud in this setting isn't unstable to radial perturbations, then `GM/(R s^2) <= v*`. Equality holds only for the critical isothermal cloud, with `dP/drho = s^2` at every density inside it. So every strictly stable cloud has `GM/(R s^2) < v*`, and no smaller limit works.**

### Step 1. Every cloud lies on or below the isothermal curve

**Lemma 1.** `u <= U(v)` at every radius up to the first where `v = v*`.

*Proof.* Put `d = (U-u)/(U-1)`, where `U = U(v(x))`. Since `v' = v(u-1)`, (2) gives `d/dx U(v(x)) = (1-d) U(3-v-U)`. Using `d mu >= dx`,

```text
d(u - U) <= [ (3-v-u-U)(u-U) + d U(3-v-U) ] dx = c (u-U) dx,
c = 3 - v - u - U - U(3-v-U)/(U-1).
```

`U > 1` stays away from 1 for `v <= v*`, so `c` is bounded. At the centre `c -> -3`, because `3-v-U -> 0`. So `(u-U)(x) <= (u-U)(x0) exp(int_{x0}^x c)`, which tends to 0 as `x0 -> -infinity`. []

So `d >= 0`, with `d = 0` only on the isothermal curve.

### Step 2. The equation of state drops out of the zero-frequency mode

The mode with zero frequency satisfies

```text
df = p d mu - 3f dx,      dp = -4vf dx + v p d mu,      p = -(Lagrangian pressure change)/(s^2 rho).
```

With `n = u p` and `q = v f - p` it becomes

```text
q' = u q + n,      n' = -4u q - (1+u) n.                                       (3)
```

*Derivation.* The first equation is `Delta rho = -rho (f' + 3f)` with `Delta P = (dP/drho) Delta rho`. The static perturbed force balance is `d(Delta P)/dr = -4 (dP/dr) xi/r`, which reads `(rho p)' = -4v rho f`. Since `d ln rho = -v d mu`, that's the second equation. Since `u` is proportional to `r^3 rho/m`, it also reads `n' = (3-u) n - 4uvf`, and `vf = q + p` turns this into the equation for `n`. Finally `dq = v(u-1) f dx + v df - dp`. The `d mu` terms cancel and leave `q' = uvf = uq + n`. (`scripts/verify.py` checks this with algebra software.) `s^2 q` is the change in enthalpy at a fixed place. []

*Jumps.* `n` is `r^3/m` times `rho p`, so it's continuous because `Delta P` is. And `r q/v = xi - Delta P/(dP/dr)` is the displacement of the interface itself, so `q` is continuous too. Those are the usual conditions for instant conversion. With `[.]` for the outer value minus the inner one, `[p] = n[1/u]` and `[f] = n[1/u]/v`, and the jump adds `m n^2 [1/u]/v` to (5). For a general displacement the added term is `m v [f]^2/[1/u]`, which is the same thing when `n` is continuous.

(3) contains `u` but not `mu`. That's the point of the whole proof: **softness affects the mode only through the density profile.**

Write `(q, n) = rho_0 (cos t, sin t)` with `t` continuous. Then

```text
t' = -K(u,t),      K(u,t) = sin^2 t + (1+2u) sin t cos t + 4u cos^2 t.         (4)
```

At the centre `u = 3` and `K = (sin t + 3 cos t)(sin t + 4 cos t)`. The regular mode has `n = -3q`, so `t -> t0 = -arctan 3`. (`n = -4q` is the singular mode `xi ~ 1/r^2`.) At `t0` the linearised rate is `-1`, so solutions close to `t0` are attracted to it, and exactly one stays near it as `x -> -infinity`. The difference of two such solutions obeys `w' = a w` with `a -> -1`, so it would blow up inwards unless it's zero. This needs only `u -> 3`, because (3) then tends to a constant matrix with eigenvalues 0 and -1. The softness may be unbounded at the centre.

### Step 3. If `n` vanishes before the surface, the cloud is unstable

The second variation of energy plus `P_ext` times volume is, up to a positive factor,

```text
W[f] = int m u [ p^2 d mu - 4 v f^2 dx ].                                      (5)
```

For the zero mode, (3) gives `d(m n f) = m u [p^2 d mu - 4 v f^2 dx]`. Near the centre `m n f = r q^2 (n/q)(1 + n/(uq))` in units with `G = s = 1`. It tends to 0 because `q` grows or decays slower than any power of `r`. So up to a point `x2` with `n = 0`, `W = 0`. Beyond `x2` use the displacement `f ~ r^-3`, which leaves every density unchanged (`p = 0`). It adds `-4 int m u v f^2 dx`. This is strictly negative if `x2` is inside the cloud, because `f(x2) = q/v` is not zero. So `W < 0`.

*Is this displacement allowed?* If the softness is unbounded at the centre, `f` may blow up there. Then replace it by `f - f(e)(e/r)^3` for `r > e` and by 0 for `r < e`. This leaves `p` alone outside `e` and vanishes near the centre. Since `m v f^2 = r (vf)^2` and `vf = q(1 + n/(uq)) = o(q)`, the part of `W` inside `e` tends to 0 with `e`. Outside, `m v <= C r^5`, so the square of the added tail contributes at most `C e^5 f(e)^2`, which is of order `e (vf)^2` at `e` and also tends to 0. Cauchy-Schwarz handles the cross term. So `W < 0` survives for a regular displacement, and the cloud is unstable. []

If `n` vanishes exactly at a jump, `p = 0` on both sides, `f` is continuous there and nothing changes.

`n` starts non-zero with `t0` in `(-pi, 0)`. Where `sin t = 0`, `K = 4u > 0`, so `t` can leave `(-pi,0)` only downwards, through `-pi`.

### Step 4. The comparison

On the isothermal curve the mode is known exactly. All isothermal clouds are rescalings of one another, and differentiating along the family gives `f = 1 - 1/U`, so

```text
n/q = Y(v) = (2U - v)/(v - 2).
```

This is `-3` at `v = 0`. It is negative for `v < 2`, passes through infinity at `v = 2`, and is positive until it reaches 0 at `v*`. Let `T(v)` be the matching angle. So `T(0) = t0`, `T(v*) = -pi` and `T` is in `(-pi, 0)` in between.

Now take any cloud, up to the first radius where `v = v*`. Compare its angle `t(x)` with `T(v(x))`, **the isothermal angle at the same `v`**. Along the cloud `v` moves at `(u-1)/(U-1) = 1 - d` times the isothermal rate, so `T' = -(1-d) K(U,T)`. Let `w = t - T`. `K` is affine in `u`, and `u - (1-d)U = d`. So

```text
K(u,T) - (1-d) K(U,T) = d (sin^2 T + sin T cos T) + d (2 sin T cos T + 4 cos^2 T)
                      = d (sin^2 T + 3 sin T cos T + 4 cos^2 T) = d S(T),

w' = -[K(u,t) - K(u,T)] - d S(T) = a(x) w - d S(T),                            (6)
```

with `a` bounded and `a -> -1` at the centre. The quadratic form `S` is positive: `Y^2 + 3Y + 4` has discriminant `9 - 16 = -7`. Since `w` is bounded and `int a` diverges to `-infinity` at the centre,

```text
w(x) = - int_{-infinity}^x d(y) S(T) exp( int_y^x a ) dy  <=  0.               (7)
```

Equality needs `d = 0` all the way in, which means the cloud is isothermal inside that radius.

### Step 5. Conclusion

Suppose `v(R) > v*`. By continuity `v = v*` first at some radius inside `R`. There `t <= T(v*) = -pi`, so `n` has vanished inside the cloud, and Step 3 says it's unstable.

Suppose `v(R) = v*`. If `v = v*` first happens inside, or if `t < -pi` at `R`, then `n` vanished inside and the cloud is unstable. Otherwise `t = -pi` exactly at `R`, and (7) makes the cloud isothermal.

The limit can't be lowered. Take an isothermal cloud cut off before `v` first reaches `v*`, and let `f0 = (1 - 1/U)`, `n0 = 2U - v` be its mode up to a constant. Both are positive inside it. (Cut off much further out, isothermal clouds spiral back below `v*`, but those are unstable.) For any allowed displacement `g`, completing the square gives

```text
W[g] = int m u f0^2 ((g/f0)')^2 dx  +  m g^2 n0/f0 at R,
```

which is positive unless `g = 0`. The boundary term at the centre vanishes: with `y = r^3 g`, a finite `W` makes `int r^-3 y'^2 dx` finite, and `y -> 0` there because `xi -> 0`. Cauchy-Schwarz then gives `y = o(r^(3/2))`, so `m g^2 -> 0`. So these clouds are strictly stable, and `v(R)` can be as close to `v*` as you like. At `v(R) = v*` itself `n0 = 0`, so `W >= 0` and `W[f0] = 0`: the critical cloud is marginal, which is why strictly stable clouds have `v(R) < v*`. That isothermal clouds are stable up to this point is Bonnor's and Ebert's classical result. []

Nothing here assumed that `v` rises steadily. If a dense core makes `v` fall and rise again, `1 - d` is negative for a while, and (6) still holds.

## Theorem 2 (no stability assumed)

**Mostly known already.** For smooth matter the first part follows from a theorem by Cabrera Iglesias, and the second part follows quickly from the same curve. See [LITERATURE.md](LITERATURE.md).

**Every cloud in this setting has `GM/(R s^2) <= v_max`. Its mass also obeys**

```text
M <= (v*^3 U(v*) / 4 pi)^(1/2)  s^3 / (G^(3/2) rho_R^(1/2))  =  1.18223 s^3 / (G^3 rho_R)^(1/2),
```

**where `rho_R > 0` is the density just inside the surface. If `P_ext > 0` and `P(rho)` obeys the cap all the way down to zero pressure, then also `M <= 1.18223 s^4/(G^3 P_ext)^(1/2)`. So the Bonnor-Ebert mass is the largest for any such matter, not only for isothermal gas.**

*Proof.* Let `D` be the set `v <= v_max, u <= U(v)`. Suppose the cloud leaves `D`, and let `x1` be the supremum of the radii up to which it stays in `D`. If `v(x1) < v_max`, the inequality in Lemma 1 holds near `x1` with bounded `c`, so `u <= U` just after `x1`, a contradiction. If `v(x1) = v_max`, then `u(x1) <= 1`. If `u < 1`, `v` falls. If `u = 1`, then `du <= (2 - v_max) dx < 0`, so `u < 1` and `v` falls just after. Either way `u < 1 < U(v)` and `v < v_max` just after `x1`, which contradicts the choice of `x1`. That's the first claim.

By definition `4 pi G^3 M^2 rho_R / s^6 = v^3 u` at the surface, and `v^3 u <= v^3 U(v)`. Along the isothermal curve `(v^3 U)' = v^3 U (2U - v)`, so the largest value is at `v*`. That's the second claim. For the third, `rho >= P/s^2` when the cap holds down to `P = 0`, so `rho_R >= P_ext/s^2`. []

## What this doesn't cover

Non-radial perturbations (they can only make fewer clouds stable, so the upper limit survives), rotation, magnetic fields, turbulence, non-spherical clouds, slow conversion at a density jump, and perturbations stiffer than the background.
