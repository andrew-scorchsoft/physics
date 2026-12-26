# What an evenly spaced ladder sends back

**Status: PROVED under the stated assumptions.** Written and checked by one AI agent, not yet refereed. `scripts/comb.py` tests the results with a time-domain simulation that never uses the formulas below.

## Set-up

- A one-way wave channel ends at a horizon surface. The incoming wave is `b(t)` and the returned wave is `o(t)`. The surface feels the force `F = b + o` and moves with the flow `V = b - o`, in units where the channel has impedance 1.
- The response is linear and causal: `V(t) = integral of Y(t - t') F(t') dt'`, with `Y = 0` for negative times.
- **Ladder assumption.** Every transition the wave can drive has a frequency `m*Omega + n*D`, with `n` a whole number. For area steps of `alpha` at fixed change in spin, the first law gives `D = alpha*kappa/(8 pi)`.
- **Coherence assumption.** Each line's coherence decays at the same rate `g`. (`g = 0` is the ideal ladder.)

Write `T = 2 pi/D`, `rho = exp(-g T)` and `z = exp(i (omega - m*Omega) T)`. In time, `z` means "wait `T` and turn the phase by `m*Omega*T`".

## Lemma 1: the response repeats

By the Kubo formula, for `t > 0`, `Y(t)` is the average of a commutator, `(i/hbar) <[V(t), x(0)]>`. Expand it in energy levels. Every term has a time factor `exp(-i (m*Omega + n*D) t - g t)`. Moving `t` to `t + T` multiplies every term by the same number, `rho exp(-i m*Omega*T)`. So

`Y(t + T) = rho exp(-i m*Omega*T) Y(t)` for all `t > 0`.

It doesn't matter what state the horizon is in, how strongly each line couples, or how many hidden states share a level. QED

This is the same recurrence that Zhang and Liu prove for boosts of an evenly spaced horizon (arXiv:2612.07567, section 3.1, 4 December 2026). Theirs was public first, so this lemma is **KNOWN**.

## Theorem 2: swallow everything until T, then give it all back

Suppose a sharp pulse sent in at time 0 returns nothing before time `T`. Then the whole returned signal is one pulse, at `T`, of size `rho`:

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

## The first version of this lemma was FALSE

T15-45 guessed that evenly spaced **absorption lines**, with causality, force a pulse back at `2 pi/spacing`. They don't.

*Counterexample.* Let `R0` be any causal reflection with a comb of absorption lines. Then `z^k R0` is also causal, for any whole number `k`. It absorbs exactly the same share at every frequency, but sends everything back `kT` later. In `comb.py`, delays of 0, 1, 5 and 50 periods give the same absorption to 15 digits. So absorption alone sets no upper limit on the delay, and the smallest possible pulse at `T` is zero.

What absorption does fix (standard results, **KNOWN**), for a periodic comb with `R = sum of r_n z^n`:

- the total energy returned: `sum |r_n|^2 = 1 - average(A)`
- the echo pattern's self-overlap at each lag `k`: minus the `k`-th Fourier coefficient of `A`
- the largest possible prompt pulse: `|r_0| <= exp(average of (1/2) log(1 - A))` (Jensen's formula).

Theorem 2 escapes because it uses the positions of the **levels**, not the shape of the absorption. `z^k` belongs to a ladder `k` times finer.

## What the theorem doesn't cover

- **Where the surface sits.** The theorem gives the delay at the surface. If that sits deep in the redshift region, the trip there and back adds to `T`. So `T` is the shortest delay, not the only one.
- **Uneven lines.** A random jitter of a quarter of a spacing cuts the return from 0.99 to 0.59 in the one case we ran.
- **Scrambling.** The coherence assumption can fail when the wave is strong. See the README.
- **Drifting spacing.** The hole's mass changes by about 1% during the ringdown, which shifts `T` by about as much.
