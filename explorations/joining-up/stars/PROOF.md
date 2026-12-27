# The compactness limit when p never passes x times eps

**Status: CONDITIONAL.** The argument below is by hand and reduces the limit to one sign, condition (H). (H) is NUMERICAL here. No one has refereed this page. It uses the notation, equations and lemmas of [`explorations/all-caps/PROOF.md`](../../all-caps/PROOF.md) (called AC), which is R72.

## Claim

Fix `0 < x < s <= 1`. Take a star as in AC section 1, with `0 <= dp/deps <= s`, instant conversion at density jumps, and also `p <= x eps` everywhere. The candidate matter is

```text
p = s(eps - 1)  for p <= p1 = 1/(1/x - 1/s),     p = x eps  for p >= p1.
```

Label its stars by central pressure `lam`. Let `F(lam) = t - T0` at the surface, as in AC section 3.

**Theorem (given H).** If the star isn't unstable, `C <= sup { C(lam) : F(lam) <= 0 }`.

For `s = 1`, `x = 1/3` the right side is `C = 0.312583` at `lam = 1.8864 p1`, where `F` changes sign (NUMERICAL, two codes). It is reached in the limit by strictly stable stars, so no smaller number works.

**Condition (H).** For some `x0 > x` and every `x'` in `(x, x0)`: on the outer layers (`p < p1`) of every candidate star made with `x'`, before `A = 0`, `H1 = n^2 d_n t_L + n sin 2 t_L >= 0`.

For `lam <= p1` the whole star is linear, and this is part of what the R72 certificate proved. Only the outer layers of stars with a `p = x' eps` core are new.

## Proof

**1. The field of candidate stars.** Let `S'` be the set of points in outer layers before the end (`y = 0` or `A = 0`). Send each point to its `(v,y)`. Let `d` be the derivative in `lam` at fixed radius.

- In the core the matter has no scale, so `(dv,dy)` is a positive multiple of `(v',y')` and `W1 = v'dy - y'dv = 0`.
- In the outer layer AC gives `W1' = (...)W1 + 2(z - k0 y) q da`, with `k0 = 1/s`. Here `z - k0 y = 4 pi r^2 > 0`, and `da > 0` before the end (AC Lemma 3, part 1, whose proof only uses `dz = k dy` with `k > 0`).

So `W1 > 0` on `S'`, and `(v,y)` are local coordinates there.

**2. The core curve.** All cores trace one curve `Gam`, `y = Y(v)`. On it, before `A = 0`: `v' = z - v > 0`, and `q da` is a positive multiple of `y' + g v' = q^2 da/dx = q P`, so `P > 0`.

**3. The star stays below the core curve.** Use candidates with `x' > x`. Near the centre the star has `y/v -> 3 p_c/eps_c <= 3x < 3x'`, so it starts strictly below `Gam`. At a first touch, `(y - Y(v))' >= 0`. But `z >= y/x > y/x'`, and

```text
(y - Y(v))' = -(g + Y'(v)) (z - y/x'),     g + Y' = q P / v'_Gam > 0,
```

so it's negative. Contradiction. So the star never touches `Gam` before the point where the core itself has `A = 0`.

**4. The lift.** As in AC section 4, the star's path lifts to `S'` from the centre, where the candidates are linear stars. Locally the outer layers have softness exactly `k0`, so AC Lemma 6 and its equation (12) hold unchanged: `Delta = Z - z >= 0`. AC Lemma 7 then gives `u = t - t_L >= 0`, by (H).

**5. How the lift ends.** As in AC Lemma 8. The one new way out would be through `Gam`, and step 3 closes it. So either `A = 0` is reached and `t >= T0` inside the star, which is then unstable (AC Lemma 2), or the star ends at the end point of a candidate `lam_1` with `F(lam_1) <= t - T0 <= 0`. Then `C = C(lam_1)`.

**6. Let `x'` fall to `x`.** Candidates depend continuously on `x'`. []

**What to attack first.** Step 5, for lifts that run close to `Gam`, where the coordinates degenerate (`W1 -> 0`). Step 3 keeps each star off `Gam` for each fixed `x' > x`, and nothing here needs a bound that is uniform in `x'`.

## The numbers behind (H)

Just outside the corner `H1` is exactly zero, because there `d_n t_L = -sin 2t_L / n`. So "positive" isn't enough: we need the rate. With `delta` the distance in `ln r` beyond the corner (capped at 1), [`scripts/hyp.py`](scripts/hyp.py) finds

| s | x' | Least `H1/(n delta)`, all candidates and depths |
| ---: | ---: | ---: |
| 1 | 1/3 | 0.4998 |
| 1 | 0.34 | 0.4998 |
| 0.8, 0.6, 0.5 | 1/3 | 0.4995 or more |
| 1 | 0.2, 0.45 | 0.4997 or more |

It looks like exactly 1/2 at the corner, to leading order. That should make a certified version much easier than R72's. `F` changes sign once in the scan.

A free search over seven-layer matter with jumps, from three random starts, gave 0.312581, 0.312583 and 0.312583 ([`scripts/trace.py`](scripts/trace.py)).

## Other values (NUMERICAL)

| p/eps never above (sound² ≤ 1) | 0.10 | 0.15 | 0.20 | 0.25 | 0.30 | 1/3 | 0.40 | 0.50 | 0.60 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Greatest compactness | 0.1853 | 0.2308 | 0.2626 | 0.2858 | 0.3032 | 0.3126 | 0.3272 | 0.3420 | 0.3509 |

| sound² ≤ (with p ≤ eps/3) | 0.45 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 | 1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Greatest compactness | 0.2966 | 0.3011 | 0.3060 | 0.3087 | 0.3105 | 0.3117 | 0.3126 |

Below about 0.43 the extra condition does nothing, because the stiffest star goes unstable before `p` reaches `eps/3`.
