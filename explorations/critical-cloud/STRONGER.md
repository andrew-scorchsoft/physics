# The same limit when the gas doesn't follow one pressure curve

**Status:** written by an AI. Computer-assisted: two inequalities in one variable are checked with interval arithmetic by [`scripts/certify.py`](scripts/certify.py). A referee, another AI agent, re-derived it and rebuilt the computer step with different software. It found no fatal error and three small gaps, all filled. A second one checked those repairs and corrected one more step, in the equality case, and a third confirmed that step. No specialist has checked it.

[PROOF.md](PROOF.md) assumes the gas always follows one curve `P(rho)`, and that matter crossing a density jump converts at once. This page drops both assumptions. The cap `s` now has to bound two things: how the static cloud is built, and how each piece of it responds to a squeeze. It uses the notation and Lemmas 0 and 1 of that page.

## Theorem 3

Take a static ball of gas in Newtonian gravity with finite central density and constant outside pressure. Suppose that

- **how it's built:** `P(r1) - P(r2) <= s^2 (rho(r1) - rho(r2))` for any radii `r1 < r2` in the static cloud, with density jumps allowed;
- **how it responds:** each piece of gas resists squeezing with a squared sound speed `0 < c_ad^2 <= s^2`. It can be different at every radius and needn't equal the static slope `dP/drho`. At a density jump, matter converts at once or not at all.

**If the ball isn't unstable to radial perturbations, then `GM/(R s^2) <= v* = 2.4345...`. Equality needs the static cloud to be the critical isothermal one, meaning `dP/drho = s^2` at every density inside it.**

*Unstable* means that the second variation `W` below is negative for some allowed radial displacement. *Allowed* means `xi -> 0` at the centre with `W` and its kinetic norm finite, and `xi` continuous at a jump where matter doesn't convert. Where it converts at once, `xi` may jump, and `W` gains a term proportional to the square of that jump. If the matter always converts at the same pressure, it's the point-mass part of (5) in PROOF.md. The proof only uses displacements that don't jump, for which the term is zero.

So at a fixed `s`, it doesn't matter whether the layers have the same composition, or how the response compares with the static slope.

**Take care with what `s` is.** Gas that can't shed heat responds with `c_ad^2 = gamma c_T^2`, where `c_T` is the local isothermal sound speed. So `s^2` must be at least the largest `gamma c_T^2` in the cloud, and it must also cap how the cloud is built. If all the gas has one temperature and one composition, so that `c_T` and `gamma` are the same everywhere, `s^2 = gamma c_T^2` does both, and the bound becomes `GM/(R c_T^2) <= gamma v*`. That's true but no use if `gamma > 1`: the static cloud is isothermal, so Theorem 2 already holds it to `GM/(R c_T^2) <= 2.5176`. If the temperature varies, the bound can fail when `c_T^2` is an average over the cloud. A ball of constant density with no outside pressure has `GM/(R <c_T^2>) = 5`.

**The condition on the static cloud is needed.** Take gas at one temperature that sheds heat at once, with an outer layer whose particles are heavier. It responds with `c_ad^2 <= s^2` everywhere, but density jumps up at the layer. It passes our radial test up to `GM/(R s^2) = 2.48`, `2.58` and `2.72` for particles 1.2, 2 and 50 times as heavy ([layers.py](scripts/layers.py)). It would tend to overturn. A cold reader of the paper found this.

## Proof

**The least favourable case.** For a radial displacement `xi = r f(x)` that is continuous, the second variation of the energy plus `P_ext` times the volume is, up to a positive factor,

```text
W[f] = int m u [ (c_ad^2/s^2) (f' + 3f)^2 - 4 v f^2 ] dx  <=  W_s[f] = int m u [ (f' + 3f)^2 - 4 v f^2 ] dx.
```

A continuous `f` has no jump, so the jump term is zero. It's an allowed trial displacement for fast and slow conversion alike. So it's enough to find a continuous `f` with `W_s[f] < 0` whenever `v(R) > v*`.

**The mode.** Let `X = (f' + 3f)/f` for the regular zero-frequency solution of `W_s`. Define the softness of the static cloud by `v d mu = -d ln rho`, with a jump read as the limit of steep, smooth steps, as in PROOF.md. The first condition and hydrostatic balance give `d mu >= dx`, and

```text
dX = (-4v + 3X - X^2) dx + v X d mu,      du = u(3-u) dx - u v d mu.
```

The softness cancels from the product `B = u X`:

```text
B' = N(B,u,v) = B(6-u) - 4uv - B^2/u.                                          (8)
```

`B` is continuous at a jump, and `B -> 9` at the centre, where the rate of (8) is -3. If `B` vanishes at a radius inside the cloud, use `f` up to there and `f ~ r^-3` beyond, as in Step 3. That gives `W_s < 0`. `B` can only cross zero downwards, since `N = -4uv` there. Here `X -> 3`, so `f` changes slower than any power of `r` near the centre and is an allowed displacement.

**The barrier.** On the isothermal curve `X = (2U-v)/(U-1)`, so `B = B_0(v) = U(2U-v)/(U-1)`. By Lemma 1 a cloud has `w = U(v) - u >= 0`. For a function `c(v)`, let

```text
beta(v,u) = B_0(v) + c(v) (U(v) - u).
```

The claim is `B <= beta(v,u)` until `B` vanishes or `v = v*`, whichever comes first. It holds if `c >= 0` and

```text
I = beta_v v(u-1) + beta_u u(3-v-u) - N(beta,u,v) >= 0     for 0 < v <= v*, 0 < u <= U(v),        (9)
```

because then, with `D = B - beta`,

```text
dD <= a D dx - I dx - c u v (d mu - dx) <= a D dx,     a = 6 - u - (B + beta)/u -> -3 at the centre,
```

and `D -> 0` at the centre, so `D <= 0` as in Lemma 1. Until `B` vanishes, `B >= 0`, and `beta >= 0` because `B_0`, `c` and `w` are. So `a <= 6`, and `a` is bounded on any stretch where `u` stays away from 0, which is all this step needs. (Extra softness lowers `u` and so raises `beta`. That's why `c >= 0` is needed.)

**Splitting (9).** An exact expansion gives

```text
I/w = L0(v) + w [ (c + B_0/U)^2/(U - w) - v c'(v) ],
L0  = -v B_0' - v c U' + v c' (U-1) - c(3+v+U) - B_0 - 4v + (B_0/U)^2 + 2c B_0/U,
```

where a prime on `B_0`, `U` and `c` is `d/dv` along the isothermal curve. So (9) follows from two inequalities in `v` alone:

```text
(i)  L0(v)/v > 0        (ii)  (c + B_0/U)^2/U > v c'(v).
```

Now choose

```text
c(v) = (2U(v) - v)/H(v),     H = 5.5181 - 3.9658 v + 0.9915 v^2 - 0.2063 v^3 + 0.0366 v^4.
```

`c >= 0` for `v <= v*`, and `c(v*) = 0`. `certify.py` proves (i), (ii), `H > 0` and `U > 1` on `0 <= v <= 2.436`, and that `v* < 2.436`. It first proves a tube around `U(v)`: `e = (3-U)/v` solves `v(2-ve) e' = 3 - 5e - ve + 2ve^2` with `e(0) = 3/5`, and two polynomials are shown to fence it in. The fence needs `2 - ve > 0`, which is `U > 1`. As a control, `c = 0` fails (i).

**Conclusion.** Suppose `v(R) > v*`. At the first radius with `v = v*`, which is inside the cloud, `B <= beta = c(v*) w = 0`, because `B_0(v*) = 0` too. So `B` has vanished inside and the cloud is unstable.

Suppose `v(R) = v*` and the cloud isn't unstable. Then `v = v*` first happens at `R`, and `B` hasn't vanished before that, so `B = 0 = beta` there and `D(R) = 0`. Near `R`, `v > 2`. Where `v > 2` and `u = 1`, `du <= (2 - v) dx < 0`, so once `u` drops below 1 it stays there and `v` falls for as long as `v > 2`. Then `v` couldn't reach `v*` at `R`. So `u >= 1` just inside `R`, `a` is bounded there, and its integral from any interior radius up to `R` is finite. So `D(R) = 0` forces `I = 0` almost everywhere. By (i) and (ii), `I > 0` wherever `w > 0` and `v > 0`, so `w = 0` all the way in and the static cloud is isothermal. []

## How it fits with PROOF.md

Theorem 3 includes the upper limit of Theorem 1, but it needs a computer for two inequalities. Theorem 1 doesn't. We looked for a simple formula for `c` that would avoid the computer and didn't find one.

## What it doesn't cover

Phase changes at a finite rate, which fall between the two cases above. Heat gained or lost at a finite rate, where the response depends on time and no single `c_ad` describes it. We haven't an argument for either.

Anything that isn't a radial motion of a round, still, unmagnetised cloud. That includes convection: a cloud can obey this theorem and still churn. Turbulence and magnetic fields aren't a sound speed, so a real cloud held up by them can pass this limit.
