# Referee report: growth of fields on one sprinkling

**Verdict: Theorem A is right, and I could not break any step of its proof. The almost-sure claim is true but shows nothing about growth. The proposed one-line summary is not fair as it stands.**

This is an AI referee working from the claims first (`PHASE1.md`) and the proof second. No specialist has checked it. I did not search for prior work.

| Claim | Verdict | In short |
| --- | --- | --- |
| A | SURVIVES | Every step holds. Exact 2D test passes |
| A', sources and blurring | SURVIVES WITH CHANGE | True. Three short points are missing from the write-up |
| A', almost surely | SURVIVES WITH CHANGE | True but almost empty. See error 1 |
| B | SURVIVES WITH CHANGE | True in 4D. One norm bound is written wrongly. Growth is only shown as a lim sup, which can be repaired |
| C | SURVIVES | Say "for a fixed observer, or in mean square" |
| D | SURVIVES | Needs m ≠ 0, which "massive" covers |

## Errors and gaps, most serious first

1. **The almost-sure claim doesn't measure growth.** It follows from the infinite volume of the shell, whatever the dynamics.
   - Suppose U(empty) ≠ 0. Take x with exactly k mutually unrelated elements between 0 and x. Then φ(x) = U(k unrelated) + k U(empty)². This is unbounded in k, because U is bounded.
   - Each k has a positive chance at every proper time, and far-boosted copies are nearly independent. So with probability 1 there are infinitely many elements in [T, T+1] with φ² above **any** threshold, even e^{e^T}, for every T.
   - exp(L) has the same property (its entry there is k/2), and the authors say exp(L) does not grow.
   - **Fix:** keep it as a remark, and say it is no evidence for growth. Drop "one single sprinkling contains exponentially large values" as a headline. A useful version would be about typical elements, or a fixed worldline, and nobody has proved that.
   - Small print: the constant must be lowered to cover small T, where Theorem A gives no bound. It then holds because E φ² ≥ g² and g has only isolated zeros.

2. **B, "‖r_i‖ ≤ θ√ε" is false for the part of r at z_{i−1} itself.** A link that jumps m points and lands on z_i has weight about ε^{m+1}. So does the product of m+1 short steps. Their ratio does not shrink with ε, only with the boost.
   - **Fix:** ask for |r at the atom| ≤ θ and ‖r inside‖ ≤ θ√ε. The evaluation at the next z is then still within a constant times θε, and the induction closes as before.

3. **B proves a lim sup, not growth at every large τ.** The Laplace transform diverging only rules out slower growth along the whole line.
   - **Fix (sketch, not refereed):** take blocks of n steps whose first and last steps lie in opposite cones, so that blocks can be joined. Pair each block with its mirror image. For large n the weight of a block times e^{−σt} is above 1 for σ just below σ₀. The local limit theorem of Step 5 then gives growth for all large τ.
   - Until that is written out, state B as a lim sup.

4. **B needs D = 4 in its statement, and its reasoning should not be carried to 2D.** In 4D most pairs of steps are widely boosted, because directions are spread over a sphere. In 2D about half the pairs point the same way.
   - My runs of the smeared 2D operator sit far below the volume-only value: 5.85 ± 0.20 against 45.8 at ε = 0.1, τ = 8.9 ℓ_k. So volume-only is not a lower bound on the mean square itself, even where A holds.

5. **Blurring needs one more line.** ∫h g must be nonzero for a set of z of positive volume. It is, because two functions supported in a forward cone cannot convolve to zero unless one is zero. If "blurred" means a sum over sprinkled elements, choose z_n outside the support of h to remove an extra term.

6. **Sources need "for which x".** Growth along a fixed frame is clear. The first boosted step must be boosted relative to the source, not only relative to its neighbour. The text says so in half a sentence.

7. **The wording of what (H) covers is too wide.** "Any feature of the interval, if they die off exponentially in proper time" should say "for every order, not on average". The bound in (H) is for each order. exp(−L) dies off on average and still escapes.

## The proof of A, step by step

- **Last–Penrose.** I opened 0909.3205. Theorem 1.1 needs only a square-integrable function of a Poisson process. φ is bounded by (1+M)^N, so this holds. The n! orderings of a chain are disjoint, so they cancel the 1/n!.
- **Factorising.** For one chain, the signed sum over subsets of added points is a product over links, and it vanishes if some z_i is neither in the chain nor inside a link. The link intervals are disjoint, so the averages multiply, with points inside several links too.
- **Recursion (3).** I traced each case: start at z_{i−1}, start inside, land inside, land exactly on z_i, and end at x. Each chain is counted once. The last region is the atom part of step n+2, so the final bound needs only |r| ≤ ½ there.
- **Bound (2).** Adding points raises both chain length and n, so the bound survives. The stacked-interval estimate holds for both.
- **Near the light cone.** The bad set {τ(p) < δ} has a volume that depends only on the step's proper time, and K is bounded there. The rest uses p·ζ ≤ ζ², which is right. The case m = 2 works through p·ζ_{i+1}. The case m ≥ 3 uses at least two whole steps.
- **Constants.** The sizes of G, of evaluation at z_i, and of g depend on β only. The order α, β, κ, then θ, then δ, then E is consistent. A small κ only makes E larger.
- **Local limit.** The steps have zero mean sideways and x is within a bounded distance of N times the mean, so every large τ is reached.
- **D = 2.** It works. The volume W grows only like ln E, but that is enough.

**Attempted counterexamples that failed:** constant U; U and its inverse both bounded; averaged g zero on a large set (impossible, since g and Ū are analytic in V); cancellation between "through z" and "over z". The last can happen for averages if U falls like a power of n (in 2D, U(n) = kL_n(k)). So the exponential decay does real work.

## Is (H) natural?

- Yes for finite-layer operators. The smeared ones have c = 0 and |U| at most a power of n times (1−ε)^n. It also holds for link and chain sums.
- It is a definition of "local", though, not a consequence of physics. Order-invariant recursions outside it exist, such as the inverse of a direct kernel, or exp(−λL), which breaks both the bound and the decay.
- φ = 1 at one element is the retarded response to a kick there, a column of the discrete Green function. Averaging over sprinklings that contain 0 and x is the right average. The source version is closer to what a physicist would call the field.

## Numerical tests (own code, 2D)

**Constant U = −k (`test1.py`).** This is Johnston's massive 2D case. The mean square has an exact series, nothing is fitted, and the average field decays.

| k | τ | E φ², exact | E φ², measured | Median φ² |
| --- | --- | --- | --- | --- |
| 0.5 | 14.1 | 0.452 | 0.458 ± 0.008 | 0.10 |
| 0.5 | 24.5 | 4.37 | 4.41 ± 0.13 | 0.87 |
| 0.5 | 40.0 | 158.8 | 154 ± 8 | 25 |
| 1 | 11.0 | 123.0 | 126.4 ± 3.4 | 16 |
| 1 | 15.5 | 2,324 | 2,863 ± 353 | 196 |

**Smeared 2D operator (`test2.py`).** The average is stable and tends to 1, and U changes when points are added.

| ε | E φ²/ε² | Reading |
| --- | --- | --- |
| 0.1 | 1.99, 3.19, 5.85, 16.6 at τ = 4.0, 6.3, 8.9, 12.6 ℓ_k | Grows, as A says |
| 0.03 | 1.19, 1.27, 1.36 at τ = 4.0, 6.3, 8.4 ℓ_k | Rises slightly. Too short to show growth |

- The median grows too in the first table and at larger ε, but more slowly, and the kurtosis rises well above 3 (13 to 300). So "typical grows like the rms, kurtosis near 3" is not general. It was only seen at weak noise in 4D.
- **Jump terms (`dn.c`).** E D_zφ at ε = 0.5 moves from −0.054 with parallel steps to 0.219 ± 0.006 and 0.252 ± 0.012 at rapidity gaps of 4 and 5. The product g² is 0.302. It heads the right way, slowly. I did not reach the limit.
- **B's number (`rate4d.py`).** By a separate series, ½(4π∫τr²)^{1/2} is 1.287 up to τ = 7 for the L=5 operator. That agrees with 1.29.

## How surprising is it, and what is a fair summary?

- **Moderately surprising, and useful.** Causal set physicists know single-sprinkling fluctuations are a problem. Johnston (0806.3083, section 3.3) calls his results preliminary and leaves the rate open. 1403.1622 says it has not shown that smearing damps them. Growth for arbitrarily weak noise, with no threshold, goes beyond that.
- They would recognise the cause at once: infinitely many near-light-like neighbours, one set for each boost.
- They would also say that a physical answer may average over causal sets, that growth can start very late, and that the argument needs exact flat space and unlimited boosts.

**"Local Lorentz-invariant retarded linear dynamics on one sprinkling is always unstable to its own discreteness noise" is not fair.** "Local" hides (H). "On one sprinkling" is wrong, because the theorem averages φ² over sprinklings. "Unstable" suggests that a typical field value grows, which is not proved.

**A fair version:** "In flat space, take any linear field rule that steps forward on a Poisson sprinkling, with weights that depend only on the order in between and are constant, exponentially decaying, or a sum of the two. The mean square of its response, averaged over sprinklings, grows exponentially in proper time, however weak the noise. Fields defined directly by a bounded kernel don't."

## Outside the claims, but worth fixing

- `q0031/no-go/REPORT.md` says a mass brings growth back to exp(L), and quotes m = 0.7. Its own output shows the rms at m = 1 still **falling** (0.176, 0.100, 0.065, 0.047, 0.040 for τ = 6 to 60). That should be reported. The claim is not established.
- "The lesson is don't sum repeated local insertions" leans on that claim, so it should be softened too.
