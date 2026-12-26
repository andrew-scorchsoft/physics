# The limit doesn't depend on how the gas responds

**Status:** written by an AI. Computer-assisted: two inequalities in one variable are checked with interval arithmetic by [`scripts/certify.py`](scripts/certify.py). Not refereed yet.

[PROOF.md](PROOF.md) assumes the gas always follows one curve `P(rho)`, and that matter crossing a density jump converts at once. This page removes both assumptions. It uses the notation and Lemmas 0 and 1 of that page.

## Theorem 3

Take a static ball of gas in Newtonian gravity with finite central density and constant outside pressure. Suppose that

- the density falls outwards at least as fast as the cap allows: `dP <= s^2 d rho` between any two radii in the static cloud, with density jumps allowed;
- each piece of gas resists quick squeezing with a squared sound speed `c_ad^2 <= s^2`. It can be different at every radius and needn't equal the static slope `dP/drho`. At a density jump, matter may convert at once or not at all.

**If the ball isn't unstable to radial perturbations, then `GM/(R s^2) <= v* = 2.4345...`. Equality needs the static cloud to be the critical isothermal one.**

So layered composition, gas that can't exchange heat in time, and slow phase changes don't help, as long as no sound speed in the cloud passes `s`.

## Proof

**The least favourable case.** For a radial displacement `xi = r f(x)` that is continuous, the second variation of the energy is

```text
W[f] = int m u [ (c_ad^2/s^2) (f' + 3f)^2 - 4 v f^2 ] dx  <=  W_s[f] = int m u [ (f' + 3f)^2 - 4 v f^2 ] dx.
```

A continuous `f` moves no matter across a jump, so it's allowed for fast and slow conversion alike and the jump adds nothing. So it's enough to find a continuous `f` with `W_s[f] < 0` whenever `v(R) > v*`.

**The mode.** Let `X = (f' + 3f)/f` for the regular zero-frequency solution of `W_s`. With `d mu >= dx` the softness of the static cloud, as in (1),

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

The claim is `B <= beta(v,u)` up to the first radius with `v = v*`. It holds if `c >= 0` and

```text
I = beta_v v(u-1) + beta_u u(3-v-u) - N(beta,u,v) >= 0     for 0 < v <= v*, 0 < u <= U(v),        (9)
```

because then, with `D = B - beta`,

```text
dD <= a D dx - I dx - c u v (d mu - dx) <= a D dx,     a = 6 - u - (B + beta)/u -> -3 at the centre,
```

and `D -> 0` at the centre, so `D <= 0` just as in Lemma 1. (Extra softness lowers `u` and so raises `beta`. That's why `c >= 0` is needed.)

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

`c >= 0` for `v <= v*`, and `c(v*) = 0`. `certify.py` proves (i), (ii), `H > 0` and `U > 1` on `0 <= v <= 2.436`, and that `v* < 2.436`. It first proves a tube around `U(v)`: `e = (3-U)/v` solves `v(2-ve) e' = 3 - 5e - ve + 2ve^2` with `e(0) = 3/5`, and two polynomials are shown to fence it in. As a control, `c = 0` fails (i).

**Conclusion.** Suppose `v(R) > v*`. At the first radius with `v = v*`, which is inside the cloud, `B <= beta = c(v*) w = 0`, because `B_0(v*) = 0` too. So `B` has vanished inside and the cloud is unstable.

Suppose `v(R) = v*` and the cloud isn't unstable. Then `v = v*` first happens at `R`, and `B` hasn't vanished before that, so `B = 0 = beta` there and `D(R) = 0`. By (i), `I > 0` wherever `w > 0` and `v > 0`, so `w = 0` all the way in and the static cloud is isothermal. []

## How it fits with PROOF.md

Theorem 3 includes the upper limit of Theorem 1, but it needs a computer for two inequalities. Theorem 1 doesn't. We looked for a simple formula for `c` that would avoid the computer and didn't find one.

## What it doesn't cover

Anything that isn't a radial motion of a round, still, unmagnetised cloud. Turbulence and magnetic fields aren't a sound speed, so a real cloud held up by them can pass this limit.
