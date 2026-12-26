# What an evenly spaced ladder sends back

**Status, revised 26 December 2026 after two referees' reports ([first](REFEREE.md), [second](REFEREE-2.md)).** Both referees are AI agents. No physicist has checked this.

- Theorem 2 and Corollary 3 are **PROVED only if the comb includes a line at zero area change (`w = m Omega`) as strong as the others.** For evenly spaced levels coupled through a coordinate whose matrix elements between levels are finite, that line has zero strength in the flow, and part of the wave then comes back before T.
- Our first version said "PROVED under the stated assumptions" and never stated that one. That claim is **FALSE** as it stood.
- Theorem 4 turns that gap into a result. **PROVED** under its five numbered assumptions, and checked by one other AI agent. Our looser summary ("evenly spaced levels, a bounded coordinate, ordinary until `T`") was **FALSE**: a half-step offset gets round it, and "bounded" clashes with "ordinary" by itself.
- Corollary 5 is **PROVED** as a conditional. Its distances are **NUMERICAL**, good to a factor of about 2.
- **KNOWN** parts: the recurrence (Lemma 1), the sawtooth commutator behind Theorem 4, and the idea that an area gap keeps soft waves out. See "Closest earlier work".

`scripts/comb.py` tests Theorem 2 in the time domain, but it puts the zero line in by hand, which is why it missed the gap. `scripts/zero_line.py` tests Theorem 4.

## Set-up

- A one-way wave channel ends at a horizon surface. The incoming wave is `b(t)` and the returned wave is `o(t)`. The surface feels the force `F = b + o` and moves with the flow `V = b - o`, in units where the channel has impedance 1.
- The response is linear and causal: `V(t) = integral of Y(t - t') F(t') dt'`, with `Y = 0` for negative times.
- **Ladder assumption.** Every transition the wave can drive has a frequency `m*Omega + n*D`, with `n` a whole number. For area steps of `alpha` at fixed change in spin, the first law gives `D = alpha*kappa/(8 pi)`.
- **Zero-line assumption** (Theorem 2 and Corollary 3 only). The line at `n = 0`, where the area doesn't change, is there and is as strong as the others. Theorem 4 shows what this costs.
- **Coherence assumption.** Each line's coherence decays at the same rate `g`. (`g = 0` is the ideal ladder.)

Write `T = 2 pi/D`, `rho = exp(-g T)` and `z = exp(i (omega - m*Omega) T)`. In time, `z` means "wait `T` and turn the phase by `m*Omega*T`".

## Lemma 1: the response repeats

By the Kubo formula, for `t > 0`, `Y(t)` is the average of a commutator, `(i/hbar) <[V(t), x(0)]>`. Expand it in energy levels. Every term has a time factor `exp(-i (m*Omega + n*D) t - g t)`. Moving `t` to `t + T` multiplies every term by the same number, `rho exp(-i m*Omega*T)`. So

`Y(t + T) = rho exp(-i m*Omega*T) Y(t)` for all `t > 0`.

It doesn't matter what state the horizon is in, how strongly each line couples, or how many hidden states share a level. QED

This is the same recurrence that Zhang and Liu prove for boosts of an evenly spaced horizon (arXiv:2612.07567, section 3.1, 4 December 2026). Theirs was public first, so this lemma is **KNOWN**.

## Theorem 2: swallow everything until T, then give it all back

This is close to a one-port version of a known result in optics: a matched comb of atomic lines takes in a pulse and gives it back after `2 pi`/spacing ([0805.4164](https://arxiv.org/abs/0805.4164), [1004.2469](https://arxiv.org/abs/1004.2469)).

Suppose a sharp pulse sent in at time 0 returns nothing before time `T`. (Theorem 4 shows this needs the zero-line assumption.) Then the whole returned signal is one pulse, at `T`, of size `rho`:

`R(omega) = -rho exp(i (omega - m*Omega) T)`.

*Proof.* If `b` is a unit pulse and `o = 0` for `t < T`, then `F = V` on that stretch, so `Y` is a unit pulse at 0 and nothing else before `T`. A unit pulse at the start of a causal response is half of the two-sided pulse of weight 2 in the commutator. Lemma 1 repeats that two-sided pulse at `kT` with weight `2 rho^k` (and the matching phase). Summing,

`Y = 1 + 2 (rho z + rho^2 z^2 + ...) = (1 + rho z)/(1 - rho z)`.

From `F = b + o` and `V = b - o`, `R = (1 - Y)/(1 + Y) = -rho z`. QED

So the returned share is the same at every frequency. The horizon's absorption is flat, `1 - rho^2`, and **the lines can't be seen in what it absorbs**. The steps show up only as a delay.

## Corollary 3: the weakest signal a searcher can face

Suppose the horizon does reflect a share `r0` straight away, with all lines equally coupled. Then `Y = y0 (1 + rho z)/(1 - rho z)`, and up to an overall sign for the second term

`R = (r0 - rho z)/(1 - r0 rho z)`.

The prompt pulse has size `|r0|`, and the first delayed one has size `rho (1 - r0^2)`. One falls as the other rises, so at least one of them is no smaller than the value where they meet:

`x = (sqrt(1 + 4 rho^2) - 1)/(2 rho)`.

For an ideal ladder, `x = 0.618`. For wide lines it tends to `rho`. QED

## Theorem 4: without the zero line, the wave starts back by T/2

An ordinary horizon has a simple response to a kick. It moves, and it stays moved. A ladder can't do that.

**Assumptions**

1. The wave couples to a coordinate `x` of the horizon, through `-(F x* + h.c.)`. Then the power taken in is `F` times `dx/dt`, so `V` is `dx/dt`, seen in the frame that turns with the horizon.
2. Every transition that `x` drives has frequency `m*Omega + n*D`, `n` whole, so one line sits exactly at `m*Omega`. Any number of hidden states may share a level.
3. The state is stationary: it doesn't change while nothing is sent in. It needn't be thermal.
4. The matrix elements of `x` between levels are finite, and so is its total strength on each line. The `n = 0` line is the one that matters. High lines may be strong. We don't assume `x` is a bounded operator. It can't be: a bounded `x` gives `K(0+) = 0`, so the horizon would reflect the highest frequencies at once. An ordinary horizon needs line strengths falling like `1/n`, and the spread of `x` then grows as the logarithm of the number of lines.
5. The response is linear. The coordinate may lose coherence as `exp(-g|t|)`, the same for every line. Unequal widths aren't covered.

Let `K(t)` be how far `x` has moved a time `t` after a unit kick, in the turning frame. An ordinary horizon has `K = 1` for all `t > 0`.

**Claim**

- (a) `K(T-t) = -exp(-g(T-2t)) K(t)*` for `0 < t < T`. So the real part of `K(T/2)` is zero, whatever `g` is.
- (b) The horizon can't look ordinary past `T/2`. Some of the wave must come back by then.
- (c) The total size of what comes back by `T/2`, after a unit pulse, is at least **1/3**, and at least **1/2** if `r` is real in the turning frame. (Total size means the integral of `|r(t)|`. Put another way, some wave of height 1 returns with height at least 1/3 by `T/2`.)
- (d) `T/2` is the best possible: some ladders return nothing before it.

*Proof of (a).* Kubo's formula gives `K(t) = (i/hbar) sum over a, b of (p_a - p_b) |x_ab|^2 exp(i(E_a - E_b)t/hbar)`, times `exp(-g|t|)`. Write `K(t) = exp(-g|t|) k(t)`. In the turning frame every phase is `exp(-i n D t)`, so `k(t + T) = k(t)`. The weights `(p_a - p_b)|x_ab|^2` are real and the sum carries one factor of `i`, so `k(-t) = -k(t)*`. Together, `k(T - t) = k(-t) = -k(t)*`. By assumption 4 the sum on each line is finite, so `k` is a genuine periodic function (or distribution, if high lines are strong). QED

*Proof of (b).* If nothing has come back before `t0`, then `o = 0`, `F = V`, and `K = 1` on `(0, t0)`. By (a), `K(T/2 - s)` and `K(T/2 + s)` can't both be 1. So `t0` is at most `T/2`. QED

*Proof of (c).* Let `r` be the returned signal, `e` its total size up to `T/2 + s`, and suppose `e < 1`. Let `rho(t)` be the running total of `r`. From `V = b - o` and `F = b + o`, `K = 1 - rho - K*r` (`*` is convolution). So `|K| <= (1 + e)/(1 - e)` and `|K - 1| <= e + e(1 + e)/(1 - e) = 2e/(1 - e)` on that stretch. By (a), the real part of `K` is zero or negative at one of each pair `T/2 - s'`, `T/2 + s'`, so `|K - 1| >= 1` there. Hence `2e/(1 - e) >= 1`, which gives `e >= 1/3`. Let `s` go to 0. QED

*Proof of (d).* Take equal lines at odd `n` only. Then `K` is 1 up to `T/2` and -1 from there to `T`, `Y = (1 - w)/(1 + w)` with `w = exp(i(omega - m*Omega)T/2)`, and `R = w`. Everything returns at `T/2` and nothing before. QED

**The best constant.**

- *Real `r`:* the least total is **1/2**. **PROVED**. The proof is by the second referee ([REFEREE-2.md](REFEREE-2.md)). We checked it and wrote out the steps below, so two AI agents have seen it and no person has.
- *Complex `r`:* 1/3 is **PROVED**. Searches with up to 64 time bins never got below 1/2 (**NUMERICAL**). A short attempt at a proof failed.

*Proof for real `r`.* Let `G(t)` be the running total of the kernel of `1/(1+R)`. Since `Y = 2/(1+R) - 1`, `G = (1+K)/2`. Split `r = b - a` with `a, b >= 0` not overlapping, and total sizes `q` and `p` up to `t`, so `e = p + q`. Take `e < 1`.

1. Let `A = 1/(1-a) = 1 + a + a*a + ...`, which is never negative. Its running total `u` lies between 1 and `1/(1-q)`.
2. `1/(1+R) = A - (A*b)*[1/(1+R)]`, so `G = u - (A*b)*G`.
3. While `G >= 0`, step 2 gives `G <= u`. The total size of `A*b` is at most `p u`. So `G >= u - p u^2`.
4. That bound is concave in `u`, so it is least at an end: `1 - p`, or `(1-p-q)/(1-q)^2`. Both are at least `1 - e`.
5. So `G >= 1 - e > 0` for as long as `G` stays non-negative, and `G` starts at `1/(1+r_0) > 0`. Could `G` jump below zero at some `t`? Only an instant pulse in `A*b`, of size `c`, brings `G(t)` into its own equation, which then reads `(1+c) G(t) >= u - (p u - c) u > 0`, because `p u < 1`. So it can't, and the bound holds for all `t` with `e < 1`.

By (a), `G <= 1/2` at one of each pair of times around `T/2`, so `e >= 1/2`. The 1/2 is approached by `K = 1`, then 0 just before `T/2`, then -1 just after. QED

*By `T`, for real `r` and `g = 0`, the total is at least 1.* Let `r_0` be the instant part of `r`. By (a), `G(T-) = 1 - G(0+) = r_0/(1+r_0)`. If `r_0 <= 0` this is zero or negative, so `e >= 1`. If `r_0 > 0`, write `1 + R = (1 + r_0)(1 + R')` and apply the bound to `R'`, whose total is `e' = (e - r_0)/(1 + r_0)`. It gives `r_0 >= 1 - e'`, so `e >= 1 + r_0 - r_0^2 >= 1`. (The referee's version took `r_0 = 0`. This fills that gap.) QED

**What it means.** These can't all be true: levels evenly spaced with one line exactly at zero area change (`omega = m Omega`), a stationary state, a linear response, a coordinate with finite matrix elements, and a horizon that returns nothing until after `T/2`.

**The lines must sit at whole multiples of `D`.** If they sit at `(n + s)D`, then `K(T-t) = -exp(-2 pi i s) K(t)*` (for `g = 0`), up to the sign convention for `s`. At `s = 1/2` the claim fails: a ladder with strengths `1/(pi(n + 1/2))` returns nothing until `T` and then everything. (It is the ladder in (d), with its spacing called `D` instead of `2D`.) Even area steps with the same spacing for every spin change give `s = 0`. A spectrum that mixes area and spin need not.

**A changing state is not a way out.** In the turning frame `x(t+T) = x(t)` holds in every state (`g = 0`).

- For a single kick, the limit moves from `T/2` to `T`.
- For a horizon that looks ordinary for *every* kick, the limit is still `T/2`. Write `K(t; t0)` for the response to a kick at `t0`. Then `K(T/2; t0) = -K(T/2; t0 - T/2)*`, so two kicks half a period apart can't both find `K = 1`.

**Three ways out**

- **A coordinate that can drift without limit.** A classical horizon's strain does exactly this: it keeps a memory of each push.
- **Slow motion among hidden states at the same area.** Split the zero line into a slow pair at `+-d`. The 8 pi return before `T` falls from 0.72 to 0.42, 0.06 and 0.006 for `d T = 3, 1, 0.3` (**NUMERICAL**, `results/zero_line.csv`). So the levels must be nearly, but not exactly, evenly spaced, with a slow motion that takes longer than about `T`, and a coupling that grows as it slows.
- **A strong, non-linear response, lines of unequal width, or lines off the whole multiples.** A merger is a strong push.

## Would LIGO notice? No

Total size isn't energy, and it isn't a statement about a ringdown. Theorem 4 puts **no lower limit on the energy** a real ringdown gets back early.

- The forced return sits within about `1/T` of `m Omega/2 pi`, which is 184 Hz for GW250114. That is 11 Hz for 4 ln 2.
- For 4 ln 2, equal lines without the zero line return about 7 to 8% of the ringdown's energy before `T`. It is a long, faint tone at 184 Hz that never passes about 6 to 9% of the wave's height, depending on how the wave starts (**NUMERICAL**).
- 184 Hz is also where the barrier around the hole lets nothing through. The authors of [2610.12429](https://arxiv.org/abs/2610.12429) say their echo "vanishes at the superradiant threshold f = m Omega_H/2 pi = 184 Hz" (supplement, on the plunge). So the tone could hardly be driven from outside, or get out.
- For 8 pi the early part is bigger, about half the energy. But it overlaps the ringdown itself and peaks near 196 Hz, still close to the closed barrier. We haven't turned that into a test.

So there is no early echo to look for. Theorem 4 is a consistency test for models. It isn't a prediction for a detector.

**Closest earlier work.** Fahn and Pesci ([2507.18709](https://arxiv.org/abs/2507.18709), section 3 and conclusions; also 2507.16911) already argue that an area gap stops soft waves entering a horizon, and that this gives it "sort of reflectivity at low frequencies". They assume a sharp cut-off and study quantum superpositions, not returned pulses. Zhang and Liu ([2612.07567](https://arxiv.org/abs/2612.07567), section 3) show that exact recurrence at `T` conflicts with the smooth horizon's shear. Their conflict is at `T` and in a correlation between the two sides. Ours is at `T/2` and in the wave sent back.

**KNOWN:** the commutator itself is a textbook one. For a one-way (chiral) boson field on a circle of length `L`, von Delft and Schoeller ([cond-mat/9805275](https://arxiv.org/abs/cond-mat/9805275), eq. 49) give `-2i(arctan((x-x')/a) - pi(x-x')/L)`: a step minus a straight line that fades as `L` grows. That is our sawtooth, `K = 1 - 2t/T`, with `a` smoothing the step.

We found no earlier example of the `T/2` limit on a horizon's silence, or of the 1/2 or 1/3 bounds. Both agents searched arXiv and the web on 26 December 2026, and we also searched INSPIRE and Zenodo.

## Corollary 5: whose steps are they?

Close off the hole at a surface near the light ring, and suppose the levels of **everything inside it** are evenly spaced. Suppose the hole looks ordinary down to a depth with round-trip time `t_d`, so nothing comes back sooner. Then

- `t_d <= T/2` under Theorem 4's assumptions
- `t_d <= T` if the zero line is there and the lines keep any coherence.

*Proof.* The first is Theorem 4(b). For the second, if nothing returned until after `T`, then `Y` would be a pulse at 0 and nothing else up to and beyond `T`. Lemma 1 says it repeats at `T` with weight `2 rho`, which isn't zero. QED

So steps that belong to the whole hole already include the travel time, and `T` is the longest possible delay for the first return. But they also force the hole to differ from Einstein's far outside a Planck length. For GW250114's remnant (**NUMERICAL**, `scripts/depth_map.py` and the second referee's `scripts/referee2_c5.py`):

**Rough distance from the horizon, measured from r = 3M**

| Whole-hole step | Change must start at least about this far out, with the zero line | Without it |
| --- | --- | --- |
| 4 ln 2 | about 0.17 micrometres | about 27 cm |
| 4 ln 3 | about 6 to 7 mm | about 50 m |
| 8 ln 2 | about 27 cm | about 330 m |

Starting from the prograde or retrograde light ring instead gives 0.07 or 0.25 micrometres for 4 ln 2, and 11 or 37 cm. We assume Kerr exactly outside that distance, signals that move locally at light speed, lines at whole multiples of `D`, a stationary state, a linear response, and lines sharp enough to keep coherence.

A hole that is ordinary down to a Planck length (293 ms) can have whole-hole steps only below about 0.85 Planck areas, or about 0.42 without the zero line.

If instead the ladder lives on a surface at depth `t_d`, its return arrives at `T + t_d` (with the zero line). The levels of the whole hole are then more closely spaced than `D`, and not Bekenstein and Mukhanov's evenly spaced masses in the plain sense.

*Weak spot.* "The levels of everything inside" means with the outer surface closed off. A real hole leaks through it, so its own levels are blurred at the frequencies a merger uses.

## The first version of this lemma was FALSE

T15-45 guessed that evenly spaced **absorption lines**, with causality, force a pulse back at `2 pi/spacing`. They don't.

*Counterexample.* Let `R0` be any causal reflection with a comb of absorption lines. Then `z^k R0` is also causal, for any whole number `k`. It absorbs exactly the same share at every frequency, but sends everything back `kT` later. In `comb.py`, delays of 0, 1, 5 and 50 periods give the same absorption to 15 digits. So absorption alone sets no upper limit on the delay, and the smallest possible pulse at `T` is zero.

What absorption does fix (standard results, **KNOWN**), for a periodic comb with `R = sum of r_n z^n`:

- the total energy returned: `sum |r_n|^2 = 1 - average(A)`
- the echo pattern's self-overlap at each lag `k`: minus the `k`-th Fourier coefficient of `A`
- the largest possible prompt pulse: `|r_0| <= exp(average of (1/2) log(1 - A))` (Jensen's formula).

Theorem 2 escapes because it uses the positions of the **levels**, not the shape of the absorption. `z^k` belongs to a ladder `k` times finer.

## What the theorem doesn't cover

- **Where the surface sits.** Theorem 2 gives the delay at the surface where the ladder sits. The trip there and back adds to it, and depth is a free quantity here. See Corollary 5.
- **A missing zero line.** See Theorem 4. For equal lines without it, 0.72 of an 8 pi wave is back before `T` and 0.70 between `T` and `2T`.
- **Uneven lines.** A random jitter of a quarter of a spacing cuts the return from 0.99 to 0.59 in the one case we ran.
- **Scrambling.** The coherence assumption can fail when the wave is strong. See the README.
- **Drifting spacing.** The hole's mass changes by about 1% during the ringdown, which shifts `T` by about as much.
