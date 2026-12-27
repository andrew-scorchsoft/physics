# Referee's report: the 0.3126 limit and what follows from it

27 December 2026. By an AI agent that didn't write [PROOF.md](PROOF.md) or [README.md](README.md). No specialist has checked any of this. My limit and free search were computed before I opened their proof or code. Everything here reruns from [`referee-code`](referee-code), with results in [`output.txt`](referee-code/output.txt).

## Verdict

**I couldn't break it, and the missing sign is now proved.** Condition (H), the one step left as NUMERICAL, holds with every rounding error bounded, for `s = 1` and ratio caps just above 1/3. So the limit is PROVED (computer-assisted), subject to R72, the repairs below, and one caveat: nobody has yet checked my bounded check.

| Claim | Verdict |
| --- | --- |
| A stable star with `0 <= dp/deps <= 1`, `p <= eps/3` and fast phase changes has `C <= 0.312583` | **STANDS.** Proved bound: `C < 0.31259`. The last digits are NUMERICAL |
| Condition (H), at `s = 1`, `x = 1/3` | **STANDS, now PROVED** by bounded arithmetic |
| PROOF.md steps 1, 4, 6 | **STANDS** |
| PROOF.md steps 2, 3 | **STANDS WITH CHANGES** (a wrong factor `q`, sign unaffected) |
| PROOF.md step 5 | **STANDS WITH CHANGES** (one exit isn't covered, and is easily closed) |
| "Strictly stable stars reach it in the limit" | **STANDS WITH CHANGES** (needs one line of proof) |
| "`H1/(n delta)` looks like exactly 1/2 at the corner" | **FALSE** in general. It's 1/2 only for vanishing cores, and larger for all others I tried |
| "A slowly spinning star above that proves `p > eps/3`, whatever its matter" | **STANDS WITH CHANGES** to the wording |
| 4.724 and 5.454 km per solar mass, no spin | **STANDS** |
| 9.85 and 11.46 km at 2.0 suns with SLy to saturation | **STANDS WITH CHANGES**: 9.88 and 11.51 km with the whole crust |
| "Our lines err on the safe side" for spin | **FALSE** as stated for the no-nuclear-input lines. The compactness limit rises, but only by about 0.0002 |

I didn't referee the joint fit, the posterior shares or the perturbative QCD test.

## 1. My own limit

My solver uses pressure as the variable and carries exact derivatives in central pressure. A star counts as stable if its zero-frequency radial displacement has no node and baryon number rises with central pressure. It gives the known 0.35404 and 0.27073 without the pressure condition.

- **Candidate:** `eps = max(eps_s + p, 3p)`, last stable star at `eps_s/p_c = 1.06022`, `C = 0.3125827`.
- **Free search:** nine random starts, 8 to 20 layers, with jumps, slides along `p = eps/3` and soft crusts all allowed. Central pressure was part of the shape, so nothing assumed the limit sits at the greatest mass. All nine ended between 0.31256 and 0.31258, and none passed the candidate.
- **Second families:** 1,500 random sequences with large jumps. The most compact star beyond an unstable stretch had `C = 0.3118`, and the most compact of all 0.3124.
- **Compactness keeps rising past the last stable star** (0.3169 at `eps_s/p_c = 0.6`). So stability is what sets the limit.

## 2. The proof, step by step

**Step 1 stands.** The core has no scale, so `W1 = 0` there. `v'` and `y'` are continuous at the corner because the density is, so `W1` starts at 0 outside it and `da > 0` makes it positive. The family is only finitely smooth where the core first appears (`lam = p1`). A small core changes `t` by order `(lam-p1)^(3/2)`, so the first derivatives used are still continuous. That deserves a sentence.

**Step 2, repair.** AC has `da/dtau = P` and `dx = q dtau`, so `da/dx = P/q`. Replace `y' + g v' = q^2 da/dx = q P` with `y' + g v' = q da/dx = P`. Direct check: `2y - (y+z)g + g(z-v) = 2y - n^2 = P`.

**Step 3, repair.** For the same reason `g + Y' = P/v'_Gam`, not `q P/v'_Gam`. Both are positive, so the argument is unchanged. The switch from the pointwise condition is sound: `p <= x eps` is used as `z >= y/x`, at each point where the star could touch the core curve. A density jump changes `z` but not `(v,y)`, and `z >= y/x` holds on both sides of it. Taking `x' > x` first is needed, because a star with `p_c = x eps_c` would otherwise start on the curve.

**Step 4 stands.** The star's central ratio is below `x'`, so near the centre it lifts to linear candidates. AC Lemmas 6 and 7 use only that the candidate's softness is `k0` where the lift is.

**Step 5, repair.** Step 3 closes the core curve only *before* the point where the core itself has `A = 0`. The labels `lam_i` could still tend to the largest one, `lam_max`, whose corner sits exactly at that point. Add:

> If `lam_i -> lam_max`, the corner and the end of the outer layer close up on the same point, so the limit point is the end of `Gam`. There `y > 0` and `t_L = T0`. Since `u >= 0` up to `x0`, `t >= T0` at `x0`, inside the star, and AC Lemma 2 makes it unstable.

The worry that `W1 -> 0` near `Gam` is harmless. The bounds are needed only up to each `x1 < x0`, and `t_L` is continuous up to the edge.

**Second-family stars.** The proof never follows a sequence, so they need no separate treatment. It takes one star that isn't unstable and lifts its interior.

**Step 6 stands.** `F <= 0` is a closed condition and `lam` stays in a bounded range. `lam_max` itself is excluded, since `F > 0` there.

**Sharpness, repair.** AC Lemma 5 is written for linear stars. For candidates, replace `k0 dx` with `d mu`: `W[zeta] = int b zeta_0^2 (d h2/d mu)^2 d mu + [b (psi_0/zeta_0) zeta^2]`, with `zeta_0 > 0` because `dv > 0`. The rest is the same.

## 3. Condition (H), proved

**The idea.** AC Lemma 10 nearly does it, and what's left needs only the background star and one scalar. Use AC's `c`, `h = 1 - cP/n`, `Om` and `T1`. By AC (15), `H1 = n^2 r h/(a(z-v))`, so (H) follows from `h > 0`. Two equations follow from AC (9). I re-derived them from scratch, and they agree to more than 100 digits at random points ([`ident.py`](referee-code/ident.py)):

```text
dc/dtau = h (r_n + r_a + Om) - c [2a - 4n - N/n + ((z-v)/n) r_n]
dh/dtau = -h (P/n)(r_n + r_a + Om) + (1-h) (z-v) 2n T1/(a P R1)
```

1. **Signs we have for free.** `P > 0` at every corner (step 2). At `P = 0`, `dP/dtau = -4n(z-v) < 0`, so `P` changes sign once at most. In the outer layer `M1' = (...)M1 - k0(g + wE)W1`, with `M1 < 0` at the corner and `W1 > 0`. So `M1 < 0` and `Om > 0`.
2. **At the corner, `h = 0`.** `h W1` is a regular multiple of `n(dt a' - t' da) - sin 2t W1/q^2`, which vanishes there because `(dv,dy,dt)` is a multiple of `(v',y',t')`. Also `(P/n) Om/q = W1'/W1 +` a bounded term. So the solution of the `h` equation has no singular part, and `c = n/P` at the corner.
3. **Where `P > 0`:** `(1-h)/P = c/n`, and the source term is positive as long as `T1 cos^2 t > 0`. So `h > 0`.
4. **Where `P <= 0`:** while `h >= 0`, dropping `h Om >= 0` gives a lower bound `L <= c`, where `dL/dtau = (1 - L P/n)(r_n + r_a) - L[...]` and `L` starts at 1/2. That start is allowed because `P/n < 2` at every corner. If `1 - L P/n > 0` then `h > 0`: at a first zero of `h`, `c = n/P < L`, a contradiction.

**What the computer proves.** [`bounded.py`](referee-code/bounded.py) uses ball arithmetic (python-flint). For every `1/x'` in `[2.999999, 3]` and every core size, up to the first point where `y = 0` or `t = T0`: `r > 0`, `z > v`, `T1 cos^2 t > 0` wherever `P` could be positive, and `1 - L P/n > 0` wherever `P` could be negative.

| Run | Result |
| --- | --- |
| Condition (H) | all 627 cells pass, plus a box for vanishing cores |
| Every candidate at `x = 1/3` has `C < 0.31259` or `F > 0` | all 3,577 cells pass, plus the box |
| Conditions tightened, but short of the true minimum | 44 of 44 sample cells pass |
| Conditions tightened past the true minimum | fails, as it should (23 and 37 of 44 pass) |
| Balls against ordinary high-accuracy numerics | 0 of 3,470 comparisons outside |

There's plenty of room: `T1 cos^2 t` is at least 0.38 of its natural scale, and `1 - L P/n` is at least 0.64 (NUMERICAL).

Linear stars with `lam <= p1` need R72's certificate for (H), and AC section 3 for `C` rising up to `p1`, where `C < 0.287`.

**Scope.** I proved (H) for `s = 1` at `x = 1/3`, and also for `1/x'` around 1/0.3. For the other entries in PROOF.md's two tables it's still NUMERICAL. My runs at 0.1, 0.2, 0.4, 0.5 and 0.6, and at `s` of 0.8, 0.6 and 0.5, stopped because the starting box needs retuning. That says nothing against them.

**About the 1/2.** The corner rate is `T1 cos^2 t/(a P q)`. Along the core curve it runs from 0.501 for small cores through 0.57 and 1.78 and grows without limit at the end ([`corner_rate.py`](referee-code/corner_rate.py)). Replace "exactly 1/2 at the corner" with "tends to 1/2 as the core shrinks, and is larger otherwise".

## 4. Wording: what such a star would prove

"Whatever its matter" is too strong. A star above 0.31259 proves that at least one of these fails: `p <= eps/3`, `dp/deps <= 1`, a perfect fluid, fast phase changes, or Einstein's gravity. Say "whatever its equation of state, for a perfect fluid with fast phase changes and sound no faster than light". The proof also covers only perturbations that follow the star's own `p(eps)`.

## 5. Mass and radius

**No nuclear input: stands.** `1.476625/0.3125827 = 4.7240` km and `1.476625/0.270734 = 5.4542` km per solar mass.

**With SLy to saturation: a small correction.** The script sets the pressure to zero at `10^10 g/cm^3`, which cuts off the outer crust. With the same cut I get 9.846 and 11.461 km, matching theirs. Taking SLy's crust down to `10^7` gives:

| Radius in km | 1.4 suns | 2.0 suns | 2.073 suns |
| --- | ---: | ---: | ---: |
| trace anomaly negative: README | 6.92 | 9.85 | 10.20 |
| the same, whole crust | 6.94 | 9.88 | 10.23 |
| sound² above 1/3: README | 8.10 | 11.46 | 11.87 |
| the same, whole crust | 8.13 | 11.51 | 11.92 |

Their numbers are on the safe side, since the true line is slightly larger. Either say the crust is cut there or use these. A free search over eight further layers never beat "one jump, then the stiffest matter", but it only got to within 0.07 km (NUMERICAL). R72 and PROOF.md don't cover stars with a trusted crust, so these lines aren't proved.

## 6. Spin

I used second-order Hartle-Thorne theory for the candidate matter ([`spin.py`](referee-code/spin.py)). The last stable star was taken as the turning point of mass at fixed angular momentum, and `R` as the equatorial circumferential radius. Checks: the first law holds to `3e-12`, and flattening tends to the Newtonian 5/4. NUMERICAL.

With `w = Omega^2 R^3/GM`, the limit moves to `0.31258 (1 + 0.040 w)`. **It goes up, not down.** Mass grows by `0.311 w` and equatorial radius by `0.260 w`. The last stable star also has a slightly lower central pressure, which takes back a fifth of that gain.

| Star at the line | Spin | `w` | Limit | Radius moves by |
| --- | ---: | ---: | ---: | ---: |
| 1.44 suns | 205 Hz | 0.0027 | 0.31262 | under 1 m |
| 2.0 suns | 205 Hz | 0.0053 | 0.31265 | -2 m |
| 2.0 suns | 346 Hz | 0.0150 | 0.31277 | -6 m |
| 2.073 suns | 346 Hz | 0.0161 | 0.31278 | -6 to -7 m |

For the sound line, 0.27073 becomes 0.27084 at 2.073 suns and 346 Hz (4 m). To first order in `w` the best matter doesn't need to be searched for again, because it already sits at the maximum. I haven't proved that here. These figures are for the lines with no nuclear input. A soft crust swells more at the equator, and I didn't compute that.

**Repair to README, weak point 4.** Its source ([2407.20345](https://arxiv.org/abs/2407.20345), section on the critical compactness, Fig. 2) finds the fall near the break-up spin, for sequences of fixed `p_c/eps_c`. It says that below about 1 kHz the compactness "is not significantly altered". So it doesn't show that the lines are safe. Say: "At 346 Hz the limit for our candidate rises from 0.3126 to about 0.3128, which moves the radius by under 10 m. That's far below today's radius errors." A claim about a real pulsar should use 0.313.

## 7. Earlier work

This was a quick look, not a full search. It found no earlier 0.3126. Add [Rezzolla and Ecker, 2510.12870](https://arxiv.org/abs/2510.12870) to PRIOR-WORK.md. They conjecture that each equation of state is most compact at its greatest mass, and find a limit near 1/3 once perturbative QCD is imposed. As summarised to me by a reading tool, they set no limit from `p <= eps/3`, but say the trace anomaly turns negative in much of the most compact stars. Someone should read it in full before any claim of priority.

## What this leaves open

- Someone else should check `bounded.py` and the argument in section 3.
- (H) for every pair of caps `(s, x)`, not only the ones above.
- A proof that "one jump, then the stiffest matter" gives the least radius once a crust is trusted.
