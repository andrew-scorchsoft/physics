# Second check: is condition (H) really proved?

27 December 2026. By an AI agent that wrote neither [PROOF.md](PROOF.md) nor [REFEREE.md](REFEREE.md). No specialist has checked any of this. Code and results are in [`referee-code-2`](referee-code-2).

## Verdict

**PROVED (computer-assisted), for sound no faster than light and `p <= eps/3`.** The first referee's program does what it says. I found no gap in it. My own program tests (H) by a different route, in different arithmetic, and also certifies it.

The bound can be sharpened. A star that isn't unstable has **`C < 0.312583`**, and I certified a strictly stable star with `C > 0.3125826`. So the limit is known to six decimals with every rounding error bounded.

| Question | Answer |
| --- | --- |
| Condition (H) at `s = 1`, for every `1/x'` in `[3 - 2^-20, 3]` | **PROVED**, by two programs that share no code or formulas beyond the star equations |
| `C < 0.31259` | **PROVED**, by both programs |
| `C < 0.312583` | **PROVED**, by my program only |
| No limit below `0.3125826` can hold | **PROVED**, by my program only |
| The candidate where `F = 0` exactly is the only place `F` changes sign | NUMERICAL. The limit doesn't need it |
| (H) for other caps `(s, x)` | Not checked here |

It rests on R72: its hand lemmas and its certificate for linear stars. I read the lemmas I use, but didn't re-run that certificate. It covers what R72 covers: perfect fluid, fast phase changes, no spin.

PROOF.md still needs the text changes in section 4 before it reads as a full proof. None of them changes a number.

## 1. What has to be certified

Notation is from [the R72 proof](../../all-caps/PROOF.md) (AC). I derived this before reading the program.

- **The sign.** At each point of a candidate's outer layer, `H1 = n^2 d_n t_L + n sin 2t_L >= 0`.
- **Which stars.** Every candidate whose centre is above `p1`. Each is labelled by where its outer layer leaves the core curve. That runs from the centre (`lam -> p1`) to the point where the core itself has `A = 0`. The core has `P > 0` before that point, and `P = 0` at it, because `A` is a positive multiple of `P` there.
- **Which depths.** From the corner until `y = 0` or `A = 0`, whichever is first.
- **Which caps.** Step 6 lets `x'` fall to `x`, so (H) is needed on some interval `(x, x0)`. The value `x' = 1/3` alone isn't enough.
- **At the corner** `H1` is exactly zero, so no amount of sampling or interval evaluation at the corner can settle the sign. It needs an exact cancellation done by hand.
- **Linear stars** (`lam <= p1`) are covered by R72.

## 2. Audit of `bounded.py`

I reran `H`, `C`, `neg`, `test` and `ident.py`. All match the report (627 and 3,577 cells, none failed).

| Point | Finding |
| --- | --- |
| The algebra (equations for `c` and `h`) | Right. `Om > 0` holds: just outside the corner `M1 = 2 kappa v'(k0 y - z) < 0` with `kappa > 0`, and it stays negative |
| Are the steps enclosed, or only precise? | **Enclosed.** Each step first finds a box that Picard's iteration maps into itself. The last Taylor term is evaluated on that whole box. The spread of starts is bounded by the matrix exponential of a matrix that dominates the Jacobian on the box |
| Is the sign tested between steps? | Yes, on the box that covers the whole step |
| Gaps between cells | None. Cells tile each step of the core curve, halve exactly in binary, and run past the point where `P < 0` for certain |
| A neighbourhood of `x' = 1/3` | Yes. `k = 1/x'` is a ball, `[2.999999, 3]`, in every operation |
| Vanishing cores | **By proof.** The flow points inwards on the faces of a box, and the slow drift in `Y` is bounded |
| Pieces skipped because "the centre box did them" | Fine. The skip uses midpoints plus a margin of `1e-8`, which isn't obviously safe. I checked it: the skipped pieces are 0 to 380 without a break, their core radius is at most `1.482e-4` against the box's `1.65e-4`, and the true error is about `3e-9` |
| The corner | **By proof.** `h W1 -> 0` and `c = n/P` there. The start `L = 1/2` needs `P/n < 2`, which is asserted for every cell. The largest `P/n` is 1.0001 |
| `y = 0`, `A = 0` | A run stops only when every point of the box is past one or the other |
| Rounding outside ball arithmetic | Only in choosing step sizes and in cell ends that are exact binary fractions. Neither can cause a false pass. A NaN always fails |

**One line to tidy.** The argument uses "a first zero of `h`", but `h` starts at zero. The clean form is linear. Where `P > 0`, `dh/dtau + (alpha + beta) h = beta`, with `alpha = (P/n)(r_n+r_a+Om)` and `beta = 2n(z-v)T1/(a P R1) > 0`. The integrating factor times `h` tends to 0 at the corner, so `h` is a positive integral of `beta` all the way.

**Do the controls test the code?** Partly.

- `neg` raises the thresholds past the true minimum. That shows the sign tests aren't empty. It says nothing about the enclosures.
- `test` does test the equations. I put a wrong term in the equation for `L`, in two different ways, and 524 and 690 of 3,470 comparisons fell outside.
- Neither would notice a missing remainder, because it's far below the test's tolerance. So I wrote [`step_control.py`](referee-code-2/step_control.py), with low order and a coarse step. The real code has 0 of 180 outside. With the remainder sabotaged, 225 of 225 are.

## 3. My own proof of (H)

[`direct.cpp`](referee-code-2/direct.cpp) doesn't use AC (16), Lemma 10, `c`, `h`, `Om`, `T1` or the lower bound `L`. It computes `H1` itself, from the derivative of the family.

**The formula.** Let `d` be any derivative along the family of candidates that isn't along the star. With `P d_a + (z-v) d_n = d/dtau` and `Theta = dt/dtau`,

```text
H1 = n^2 (P dt - Theta da)/(P dn - N da) + n sin 2t.
```

Adding a multiple of the flow to `d` changes nothing. So subtract the flow, which makes `da = dn = dt = 0` exactly at the corner. What's left is a change of the outer layer's density scale alone, `d ln r = -1/2`. Put `R = 4 pi r^2 eps_s`, `nu = n/R`, and

```text
D = da/R,     E = dn/R,     F = dt + (sin 2t) dn/n,     rho = 2 d ln r.
```

As `Theta + (N/n) sin 2t = r(t)/a`,

```text
H1 = R nu^2 phi/J,     phi = D r/a - (P/R) F,     J = (N/R) D - (P/R) E.
```

`J` is a positive multiple of `W1`, so it's positive by step 1 (the boxes show that too in 885 of the 921 cells below; I looked at one of the others, and it's near the end of the curve, where `J` is small). So **(H) is the same as `phi >= 0`**. The equations are regular, with nothing singular at the corner:

```text
dD/dtau = 2n(D - 2E)
dE/dtau = 2aD - 4nE + rho + k0(aD - nE) + q(D-E) - 2qE
dF/dtau = (R/a)[2 sin^2 t (aD - nE) - 2n sin 2t E] - rRD/a^2 + (r_t/a - (2N/n) cos 2t) F + (E/(nu a)) [2r cos 2t - r_t sin 2t]
drho/dtau = 2R(D - E),          D = E = F = 0 and rho = -1 at the corner,
```

where `r_t` is the derivative of `r(t)` in `t`. So `D`, `F` and `phi` all vanish to second order at the corner. On the first step `phi = tau^2 phi_2`, with `phi_2` a second Taylor coefficient somewhere on the step. The program shows `phi_2 > 0` on the whole box. After that it tests `phi > 0` directly.

**What else is different.**

| | `bounded.py` | `direct.cpp` |
| --- | --- | --- |
| Integration variable | `ln r` | `tau`, with `d tau = d(ln r)/q` |
| Variables | `v/R, y/R, t, L` | `n/R, y/R, tan((t - 3pi/4)/2)`, and `D, E, F, rho` |
| Arithmetic | balls, 80 bits | intervals of doubles with directed rounding, using only `+ - * /` and square root |
| Spread of starts | a box | centre + (corner position) x vector + a small box |
| Corners | mapped from the core | the curve of corners has its own equation |

**Results.**

| Run | Result |
| --- | --- |
| (H), `1/x'` in `[3 - 2^-20, 3]`, corners with `R > 9.1e-13` | all 921 cells pass, and none had to be split |
| (H), corners with `R <= 9.1e-13` | pass: a run with `R` in `[0, ...]`, then a box the flow can't leave, then one run to the end |
| `C < 0.31259`, or `A < 0` at the surface | all 1,296 cells pass, and so do vanishing cores with the linear star at `p1` (`C < 0.2860`) |
| `C < 0.312583`, or `A < 0` at the surface | all 1,451 cells pass |
| `C < 0.312582` | **fails, as it should** |
| A candidate with `A > 0` from centre to surface | `C` in `[0.31258264, 0.31258267]` |

**Checks on it** ([`test.py`](referee-code-2/test.py)).

- 4,000 interval operations against exact fractions: no errors.
- 2,856 enclosures against separate 30-digit numerics, which take `D, E, F, rho` from neighbouring stars: none outside. The widest is 0.0023.
- With a wrong sign in the `E` equation, 1,352 fall outside. With wrong damping of `F`, 337 do.
- The formula for `H1` matches to 29 digits.
- The sign of `phi` has a lot of room, so the sign test alone doesn't catch the damping mistake. The enclosure test does.

## 4. The repairs to PROOF.md

**Step 2: right.** `y' + g v' = 2y - g(v+y) = 2y - n^2 = P`. The factor `q` in PROOF.md is wrong, and the sign isn't affected.

**Step 3: right, plus a sentence.** `g + Y' = P/v'` on the core curve. The argument as written follows the star out from the centre. In principle a star could pass round the far end of the curve and come back from the other side. That does no harm, but step 5 should say why:

> Next to a corner before the end, the outer layers lie strictly below the core curve, since `(z - y/x')` grows from 0 there. So a lift that ended on the curve would reach it from points below it. But at such a point `(y - Y(v))' < 0`, so just before it the star is above the curve. Contradiction.

**Step 5: right.** The case `lam_i -> lam_max` was missing, and the first referee's paragraph closes it. `A` crosses zero transversally, so the outer layer shrinks to the end point of the curve, where `y > 0` and `t_L = T0`.

**Step 6: right.** Say how `F` is defined at `lam_max`: carry on (9) to `y = 0`. `t` crosses `T0` only upwards, so `F > 0` there, and the limiting label can't be `lam_max`.

**Sharpness: the formula is right, but "the rest is the same" isn't.** I re-derived

```text
W[zeta] = int b zeta_0^2 (d h2/d mu)^2 d mu + [b (psi_0/zeta_0) zeta^2],
```

and it shows that a candidate with `F < 0` is strictly stable, and one with `F = 0` is marginal. But AC's sharpness line also uses its Lemma 9, that `F` has one zero. Nobody has proved that for candidates. So "strictly stable stars reach the limit" is still NUMERICAL for the exact supremum. The certified star above settles it in practice: it's strictly stable, and no limit below `0.3125826` can hold.

## 5. Suggested wording

> PROVED (computer-assisted): a perfect-fluid star with `0 <= dp/deps <= 1`, `p <= eps/3` everywhere and fast phase changes, that isn't unstable to radial motion, has `GM/(c^2 R) < 0.312583`. A strictly stable star with `0.3125826` exists. Condition (H) was certified by two independent programs. No specialist has checked it.

If only what both programs prove should be quoted, use `0.31259`.

## What this leaves open

- Does `F` change sign only once along the candidates? A proof would make the sharpness line exact, as in AC Lemma 9.
- Can (H) be proved by hand? The equations in section 3 are regular and `phi` has a lot of room, so it may be possible. The easy route fails: `F` isn't always negative where `P > 0` (NUMERICAL), so the two terms of `phi` don't have fixed signs. A hand proof would cover every pair of caps `(s, x)` at once.
