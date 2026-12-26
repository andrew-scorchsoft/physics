# The blind solver's proof

An agent was asked only the question. It wasn't told our answer, and it was told not to read this repo or search the web. This is its argument, lightly shortened. Nobody has refereed it separately.

Units with `s = 1`. `x = Gm/(r s^2)`, `y = 4 pi G r^2 rho/s^2`, and a prime is `d/d ln r`. In the notation of [PROOF.md](../PROOF.md), `x` is `v` and `y` is `uv`.

1. **Structure.** `x' = y - x`, `y' = y(2 - K)` with `K = s^2 x drho/dP >= x`. Density jumps are downward steps in `y`.
2. **Stability.** Let `w = r^2 xi` and `p = -(Lagrangian pressure change)`. The zero-frequency mode has `dw/dm = (drho/dP) p/(4 pi rho^2)` and `dp/dm = -m w/(pi r^7)`, with `p` continuous at a jump. If `p` stays positive up to and including the surface, completing the square shows the cloud is stable. If `p` vanishes inside, freeze `w` beyond that point: the energy change is negative, so it's unstable.
3. **Key variable.** With `zeta = w/r^3`, `q = p r/(zeta rho m)` and `z = (1 - 1/q)/y`, the equations give `z' = 2z - 4yz^2 - (1 - yz)/x`. `K` has dropped out. Instability is `z -> -infinity`. On the isothermal curve `Z0 = (2 - x)/(2y - x^2)`.
4. **Comparison curve.** Let `Y(x)` be the isothermal curve until `Y = x` at `x_m = 2.517551`. Every cloud has `y <= Y(x)` while `y > x`, and `x` can't rise when `y <= x`. So `x <= x_m` always.
5. **Stable limit.** Suppose `x` passes 2, and take the last upward crossing.
   - Up to there, `delta = z - Z0` obeys `delta' <= delta [2 - 4y(z + Z0) + y/x]`, because softening only raises `Z0` when `x < 2`. It starts at or below zero, so `z <= 0` at `x = 2`.
   - Beyond it `x` rises, so use `x` as the clock: `dz/dx = F/(y - x)`, whose derivative in `y` is `(4x^2 z^2 - 3xz + 1)/(x (y - x)^2)`. That's always positive, because the discriminant in `xz` is `9 - 16 < 0`.
   - With `y <= Y(x)`, comparison gives `z <= (2 - x)/(2Y - x^2)`, which goes to `-infinity` where `2Y = x^2`, at `x = 2.434503`. So `p` vanishes at or before that point.

**How it differs from ours.** It uses different variables and splits the cloud at `x = 2`. Ours uses one angle all the way from the centre and doesn't need the split. The deciding quadratic is the same one: `4X^2 - 3X + 1` becomes `Y^2 + 3Y + 4` with `Y = -1/X`.

**Slow phase changes.** Its searches also found no stable cloud above 2.434503 when matter converts slowly at a jump. Its proof doesn't cover that case. That suggested our [Theorem 3](../STRONGER.md), which does.
