# The compactness limit when pressure never passes a third of energy density

**Status: PROVED, computer-assisted, for `s = 1` and `p <= eps/3`. It rests on R72.**

> A perfect-fluid star with `0 <= dp/deps <= 1`, `p <= eps/3` everywhere and fast phase changes, that isn't unstable to radial motion, has `GM/(c²R) < 0.312583`. A strictly stable star with `0.3125826` exists. Condition (H) was certified by two independent programs. No specialist has checked it.

Both programs prove `< 0.31259`. Only the second proves `< 0.312583`, and the star at 0.3125826.

**Checked by:** a [first referee](REFEREE.md), who found the repairs below and certified (H), and a [second](REFEREE-2.md), who audited that program and wrote another. Their repairs are now in the text. Nobody has reread the merged version.

**Earlier work.** Bondi's 1964 abstract gives `m/r < 0.319` for density at least three times the pressure and never rising outwards. We add a limit on sound and stability, which lowers it by 2% to 3%.

This page uses the notation, equations and lemmas of [`explorations/all-caps/PROOF.md`](../../all-caps/PROOF.md), called AC here. That's R72. Like R72, it covers perturbations that follow the star's own `p(eps)`, with instant conversion at density jumps, and no spin.

## The theorem

Fix `0 < x < s <= 1`. Take a star as in AC section 1, with `0 <= dp/deps <= s` and `p <= x eps` everywhere. The candidate matter is

```text
p = s(eps - 1)  for p <= p1 = 1/(1/x - 1/s),     p = x eps  for p >= p1.
```

Label its stars by central pressure `lam`. Let `F(lam) = t - T0` at `y = 0`, as in AC section 3, carrying AC equation (9) on to `y = 0` even if `A` has already vanished.

**Theorem (given H).** If the star isn't unstable, `C <= sup { C(lam) : F(lam) <= 0 }`.

**Condition (H).** For some `x0 > x` and every `x'` in `(x, x0)`: on the outer layers (`p < p1`) of every candidate star made with `x'`, before `A = 0`, `H1 = n^2 d_n t_L + n sin 2 t_L >= 0`.

**What the programs prove** at `s = 1`, `x = 1/3`:

- (H) for every candidate with `lam > p1`, for all `1/x'` in `[2.999999, 3]` ([`bounded.py`](referee-code/bounded.py)) and in `[3 - 2^-20, 3]` ([`direct.cpp`](referee-code-2/direct.cpp)). For `lam <= p1` the whole star is linear, and R72's certificate covers it.
- Every candidate has `C < 0.312583` or `F > 0` (`direct.cpp`). `bounded.py` proves the same with 0.31259.

## Proof

**1. The field of candidate stars.** Let `S'` be the set of points in outer layers before the end (`y = 0` or `A = 0`). Send each point to its `(v,y)`. Let `d` be the derivative in `lam` at fixed radius.

- In the core the matter has no scale, so `(dv,dy)` is a positive multiple of `(v',y')` and `W1 = v'dy - y'dv = 0`.
- Density is continuous at the corner (`p = p1`), so `W1` starts at 0 outside it. In the outer layer AC gives `W1' = (...)W1 + 2(z - k0 y) q da`, with `k0 = 1/s`. Here `z - k0 y = 4 pi r^2 > 0`, and `da > 0` before the end. (AC Lemma 3, part 1. Its proof only uses `dz = k dy` with `k > 0`.)

So `W1 > 0` on `S'`, and `(v,y)` are local coordinates there. The family is only finitely smooth at `lam = p1`, where the core first appears. A small core changes `t` by order `(lam - p1)^(3/2)`, so the first derivatives used here are still continuous.

**2. The core curve.** All cores trace one curve `Gam`, `y = Y(v)`. On it, before `A = 0`, `v' = z - v > 0`. Since `(dv,dy)` is a positive multiple of `(v',y')`, `q da = dy + g dv` is the same multiple of

```text
y' + g v' = 2y - (y+z)g + g(z-v) = 2y - n^2 = P.
```

As `da > 0`, `P > 0`.

**3. The star stays below the core curve.** Use candidates with `x' > x`. Near the centre the star has `y/v -> 3 p_c/eps_c <= 3x < 3x'`, so it starts strictly below `Gam`. At a first touch, `(y - Y(v))' >= 0`. But `z >= y/x > y/x'`, on both sides if the density jumps there, and

```text
(y - Y(v))' = -(g + Y'(v)) (z - y/x'),     g + Y' = P/v'_Gam > 0,
```

so it's negative. Contradiction. So the star never touches `Gam` before the point where the core itself has `A = 0`.

**4. The lift.** As in AC section 4, the star's path lifts to `S'` from the centre, where the candidates are linear stars. The outer layers have softness exactly `k0`, so AC Lemma 6 and its equation (12) hold unchanged: `Delta = Z - z >= 0`. AC Lemma 7 then gives `u = t - t_L >= 0`, by (H). Its bounds are needed only up to each point before the end of the lift, so it does no harm that `W1 -> 0` near `Gam`.

**5. How the lift ends.** Follow AC Lemma 8. Let the lift end at `x_end` (AC's `x0`), and take labels `lam_i -> lam_1` along points tending to it. Let `lam_max` be the label whose corner sits where the core has `A = 0`. There are two new ways out.

- *Onto `Gam`, before its end.* Next to such a corner the outer layers lie strictly below the core curve, since `z - y/x'` grows from 0 there. So a lift that ended on the curve would reach it from points below it. But at such a point `(y - Y(v))' < 0` by step 3, so just before it the star is above the curve. Contradiction. This also covers a star that passes round the far end of the curve and comes back.
- *`lam_i -> lam_max`.* `A` crosses zero transversally, so the corner and the end of the outer layer close up on the same point. The limit point is the end of `Gam`, where `y > 0` and `t_L = T0`. Since `u >= 0` up to the end, `t >= T0` there, inside the star. AC Lemma 2 makes it unstable.

Otherwise, as in AC, either `t >= T0` inside the star, which is then unstable, or the star ends at the end point of a candidate `lam_1` with `F(lam_1) <= t - T0 <= 0`. Then `C = C(lam_1)`.

**6. Let `x'` fall to `x`.** The labels with `F <= 0` stay in a bounded range, candidates depend continuously on `x'`, and `F <= 0` is a closed condition. `t` crosses `T0` only upwards, so `F > 0` at `lam_max` when (9) is carried on to `y = 0`. So the limiting label isn't `lam_max`. []

Nothing here follows a sequence of stars, so second families need no separate treatment.

## How sharp is it?

For a candidate, put `h2 = zeta/zeta_0`, where `zeta_0 > 0` is the mode. Then, as in AC Lemma 5 with `d mu` in place of `k0 dx`,

```text
W[zeta] = int b zeta_0^2 (d h2/d mu)^2 d mu + [b (psi_0/zeta_0) zeta^2].
```

So a candidate with `F < 0` is strictly stable, and one with `F = 0` is marginal. `direct.cpp` certifies a candidate with `A > 0` from centre to surface and `C` in `[0.31258264, 0.31258267]`. So no limit below 0.3125826 can hold: PROVED.

**Not proved:** that strictly stable stars come as close as you like to the exact supremum. That needs `F` to change sign only once along the candidates, as AC Lemma 9 shows for linear stars. It does in our scan (NUMERICAL), at `lam = 1.8864 p1`, where `C = 0.3125827`.

## How (H) is certified

Just outside the corner `H1` is exactly zero, so sampling can't settle the sign there. Each program first cancels the zero by hand, then bounds what's left.

- **First program.** Uses AC's `c` and `h`, a lower bound for `c`, and ball arithmetic. See [REFEREE.md](REFEREE.md), section 3.
- **Second program.** Computes `H1` from the derivative of the family, in other variables, with directed rounding. See [REFEREE-2.md](REFEREE-2.md), section 3.

Our own check was ordinary numerics ([`scripts/hyp.py`](scripts/hyp.py)). `H1/(n delta)`, with `delta` the distance in `ln r` beyond the corner (capped at 1), came out at 0.4995 or more. At the corner it tends to 1/2 as the core shrinks, and is larger otherwise.

A free search over seven-layer matter with jumps, from three random starts, gave 0.312581 to 0.312583 ([`scripts/trace.py`](scripts/trace.py)). The first referee's nine searches found nothing higher.

## Other values (NUMERICAL)

For these, (H) has only been checked with ordinary numerics or not at all, except at `x = 0.3`, where the first program certifies it.

| p/eps never above (sound² ≤ 1) | 0.10 | 0.15 | 0.20 | 0.25 | 0.30 | 1/3 | 0.40 | 0.50 | 0.60 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Greatest compactness | 0.1853 | 0.2308 | 0.2626 | 0.2858 | 0.3032 | 0.3126 | 0.3272 | 0.3420 | 0.3509 |

| sound² ≤ (with p ≤ eps/3) | 0.45 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 | 1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Greatest compactness | 0.2966 | 0.3011 | 0.3060 | 0.3087 | 0.3105 | 0.3117 | 0.3126 |

Below about 0.43 the extra condition does nothing, because the stiffest star goes unstable before `p` reaches `eps/3`.

## What this leaves open

- Does `F` change sign only once along the candidates? A proof would make the limit exactly sharp.
- Can (H) be proved by hand, for every pair `(s, x)`? [REFEREE-2.md](REFEREE-2.md) gives regular equations to start from.
- What is the limit for slow phase changes?
