# Check 2: do the referee's three additions hold?

*One AI agent, 28 December 2026, asked to break the arguments that [referee 1](referee-1.md) added to [PROOF.md](../build/PROOF.md). I wrote my own proofs and code. No specialist has checked this, and nobody has checked the parts that are new here (marked **new**).*

## Verdict

**I couldn't break any of the three. The main one is PROVED, in a stronger and cleaner form. Two were sketches with gaps, which I've filled.**

What needs correcting, worst first:

1. **"Not at first order for every tide" isn't "not at first order for this tide".** For any *one* tide from ordinary matter, a three-point rule is right at first order. The theorem says that each fixed rule has a tide it gets wrong. It doesn't say that one tide beats every rule.
2. **The condition was the wrong size.** The result needs only **sum over n of sup|F_n| finite**, not S finite.
3. **It can't be weakened to sum g_n sup|F_n| finite. FALSE, by a counterexample (new).** With weights in between, one fixed rule is *exactly* right on every ray in a wide class of smooth tides. So "no fixed rule can do it" must always carry the condition.
4. **The test universes break the dominant energy condition.** That's fixable: start from de Sitter space instead of flat space.
5. **Empty space at second order wasn't argued, only seen in G4's numbers.** It's now PROVED (new), for any rule with a largest n.
6. **The repair to Lemma 1 was a sketch.** The missing step is that a thin interval stays inside its own scale. A short scaling argument gives it.

| Item | Ruling |
| --- | --- |
| 1. No fixed rule right at first order in curvature | **PROVED** (Theorem 1). Stronger than claimed |
| 1. The same with only sum g_n sup\|F_n\| finite | **FALSE** (Theorem 3) |
| 1. For rules of at most n_0 points, one pair of tides defeats them all | **PROVED** (new) |
| 1. Empty space, second order | **PROVED** for sum g_n n^4 sup\|F_n\| finite (Theorem 2) |
| 2. Lower bound on the links' scatter | **PROVED**. One sentence of the reasoning was incomplete |
| 2. No fixed shape has zero limit, for any F | **PROVED**, given conditions on J |
| 3. Repair to Lemma 1 and Proposition 1 | **GAP, now filled** |
| 3. Repair to Theorem C, step 3 | **PROVED** |
| 4. Earlier work on item 1 | We found no earlier example. The method is standard |

## 1. No fixed rule is right at first order

### The idea in one paragraph

Put a thin sheet of matter across the ray, a fraction u of the way along, with u small. It focuses the wave, and the strength needed changes in proportion to **u**. But only a fraction 3u^2 of the points lie between the source and the sheet, and the rest hardly notice it. A fixed rule's response is at most a constant times **u^2**. So for a sheet close enough to either end, the rule is wrong.

### Setting

- Write N = sum over n >= 1 of sup|F_n|, and M = sum over n >= 1 of sqrt(n) g_n sup|F_n|. Since 1/2 <= sqrt(n) g_n <= 1/sqrt(pi) for n >= 1, **M is finite exactly when N is.** S finite implies both.
- The rule's sum is Phi = sum_n g_n E[F|n]. Its strength is Phi/X.
- The law of the order, and X, depend only on the tide A along the ray in affine length (Lemma 1).
- **"Right at first order for a tide T"** means: for tides eps T, the strength is constant + o(eps) as eps -> 0. If the rule is right in flat space the constant is 1.

### Theorem 1 (PROVED)

> Let F be a fixed interval rule with sum_n sup|F_n| finite, and with strength not zero in flat space. Then there's a number u_0 > 0, depending only on M and the flat strength, such that F is wrong at first order in curvature for every thin sheet of matter within a fraction u_0 of either end of the ray.
>
> The sheet can be smooth. The spacetime can be a smooth, globally hyperbolic, flat expanding universe that obeys the null energy condition, in which the ray is the only causal curve between its ends. It can also be chosen to obey the dominant energy condition.

**Step 1: the universes.** Take the metric a(w)^2 times flat space, w being conformal time, with the ray running from w = 0 to w = 1. Let 1/a = 1 + eps f. Pick a smooth chi >= 0 with integral 1, supported in (u/2, u), where 0 < u <= 1/2. Put

    f(w) = int chi(r) max(r - w, 0) dr.

- f is smooth and convex, f'' = chi, f = 0 for w >= u, and f(w) <= max(u - w, 0) for w >= 0.
- For eps > 0, a is smooth and positive for all w. The spacetime is flat space times a smooth positive factor. So it's globally hyperbolic, and the ray is the only causal curve joining its ends. There's no focal point.
- With H = -(1/a)', dH/dt = -(1/a)(1/a)'' <= 0. That's the null energy condition.
- In affine length the tide has trace T = 2 (1/a)^3 (1/a)'' = 2 eps chi + O(eps^2). So this is a sheet of matter at u, and its thickness is as small as we like.

**Step 2: what's needed.** X = sqrt(A)/(a_x a_y) with A = 6 int w(1-w) a^4 dw. So

    X'(0) = f(0) + f(1) - 12 int_0^1 w(1-w) f dw = int chi(r) K(r) dr,   K(r) = r - 2r^3 + r^4 = r(1-r)(1 + r(1-r)).

K increases on [0, 1/2], and K(r) >= 7r/8 for r <= 1/4. So X'(0) >= K(u/2) >= 7u/16.

**Step 3: what the rule gives.** The order is the flat one, and the n points are independent with density p_eps(w) proportional to w(1-w) a^4, whatever their other coordinates. Let s_eps = d/d eps of log p_eps = -4[f/(1 + eps f) - its mean]. For each n,

    d/d eps E_eps[F|n] = E_eps[ F * sum_i s_eps(w_i) ].

This is allowed because F is bounded and p_eps is smooth in eps with bounded log-derivative. The s_eps(w_i) are independent with mean zero. By Cauchy-Schwarz,

    |d/d eps E_eps[F|n]| <= sup|F_n| * sqrt(n Var s_eps) <= 4 sqrt(n) sup|F_n| (E_eps f^2)^(1/2).

- **Differentiating under the sum is justified.** The bound is the same for all eps in [0,1], up to a constant. Multiplied by g_n it has a finite sum, M. So Phi is continuously differentiable, term by term.
- At eps = 0, E f^2 <= 6 int_0^u (u-w)^2 w dw = u^4/2. Hence **|Phi'(0)| <= 2 sqrt(2) M u^2.**

**Step 4.** Being right at first order needs Phi'(0) = Phi(0) X'(0). So |Phi(0)| 7u/16 <= 2 sqrt(2) M u^2, which fails for u < u_0 = min(1/2, 0.15 |Phi(0)|/M). Reversing the ray gives the other end. ∎

**The dominant energy condition.** Start from de Sitter space: let 1/a have slope -h, h > 0, and add the bend 2 (1/a)^3 (1/a)'' = eps T. The tide is eps T, so steps 2 to 4 don't change. The sum of energy density and pressure is of order eps, while the energy density stays above 3h^2/(8 pi G). So the pressure never exceeds the energy density when eps is small.

### In terms of the tide

Only the trace T of the tide counts at first order. (Turning the ray's cross-section by 90 degrees flips the sign of the rest, and a rule can't tell.) For a tide eps T(u), u being affine length:

    needed:  (eps/2) int K(u) T(u) du,    rule:  (eps/2) int K_F(u) T(u) du.

| | Near an end |
| --- | --- |
| K, what's needed | falls like **u** |
| K_F, if sum sup\|F_n\| is finite | at most 2 sqrt(2) M **u^2** |
| K_F, if S is finite | at most a constant times S **u^3** |

- The last row is the referee's version. His kernel kappa is the average of -24 w(1-w) n (E[F | w_1 = w] - E[F]). It's bounded by **48 w(1-w) S**, so his claim is right. K_F is its second integral, which gives u^3.
- The u^3 is reached. For the pair fraction, **K_10(u) = -(16/3) u^3 (1-u)^3**, exactly.

### Answers to the questions asked

- **Is kappa bounded by a constant times S?** Yes. See above.
- **Is differentiating under the sum justified?** Yes, in step 3. The referee didn't say why.
- **Are the universes smooth, and do they obey the null energy condition?** Yes. His breaks the dominant one, and the fix is above.
- **Does it need both "right in flat space" and "right at first order for every profile"?** No. It needs a flat strength that isn't zero, and first-order accuracy for thin sheets near one end only.
- **One profile f, or a family?** A family. For a *fixed rule*, one profile that depends on the rule is enough, and u_0 says which. For a *fixed profile* of ordinary matter it's **FALSE**: K_10 is below zero everywhere between the ends, so F = w(n)[1 + k(q_10 - 1)], with three points and the right k, matches it at first order. The rules with M below a fixed size all fail on the same profile.
- **One pair of tides for all rules of a given size (PROVED, new).** Fix a largest number of points n_0. Then there are two smooth tides from ordinary matter that *no* rule using at most n_0 points can tell apart at first order, whatever its weights, and they need different strengths. *Proof.* There are finitely many orders on at most n_0 points, so all the possible K_F span a space of finite dimension. Each K_F is at most a constant times u^2 near 0, and K falls like u, so K isn't in that space. So some smooth g, zero near the ends, has int K_F g = 0 for every such rule and int K g not zero. Take the tides 1 and 1 + g/(2 max|g|). ∎
- **Which rays?** Any ray whose nearby tides are allowed. Flat expanding universes are enough.
- **Points against weight.** Step 3 also holds with the flat rms spread of F_n in place of sup|F_n|. Take a rule with one n that's right in flat space, and let the weight be the rms spread of g_n F_n. Then sqrt(n) x weight must be at least 0.15/u for the rule to be right for a sheet at u. **So more points do let you use smaller weights.** This is the Cramér-Rao bound of statistics.

### Theorem A gets stronger for free (new)

Theorem A needs only **sum g_n sup|F_n| finite**, even when a stays between 1/2 and 1. For each n, E[F|n] tends to its flat value as d -> 0, and the terms are at most g_n sup|F_n|. So the sum converges too, while X -> 2.

**It also holds in empty space (PROVED, new).** Take a plane gravitational wave with tide (k/u) chi(w) diag(1,-1), with 0 < k < 1, and chi as above but supported in (u(1-u), u).

- For small u there's no focal point, and 1/b(1,0) -> 1/sqrt(1 - k^2) as u -> 0.
- Past the wave, the source's light cone is that of a flat source moved along the ray by at most ku/(1-k), in opposite senses along the two axes. So the points beyond u have the flat order, in a region that tends to the flat one. A fraction O(u^2) lie before u. Hence c -> 1, Phi tends to its flat value, and X -> 1/sqrt(1 - k^2).
- At k = 0.8, G4's strength falls to 0.644, 0.607 for u = 0.01, 0.003. The limit is 0.6.

### Theorem 2: empty space at second order (PROVED, new)

> Let S_4 = sum g_n n^4 sup|F_n| be finite, as for any rule with a largest n, with strength not zero in flat space. Then for some smooth plane gravitational wave of profile h(w), the rule is wrong at second order in the wave's size.

First order is empty here: both sides vanish by symmetry.

*Proof.* Take the tide eps chi(w) sigma, sigma = diag(1,-1), chi supported in (u/2, u), |eps| <= 1, u <= 1/4. All quantities are even in eps.

**Needed.** The Volterra series gives E(1,0) = 1 - eps P sigma + eps^2 Q + O(eps^3 u^3), with P = int chi(r) r(1-r) dr and Q = int int_{r > r'} chi chi (1-r)(r-r') r'. So b(1,0)^2 = 1 - eps^2 (P^2 - 2Q) + ..., and P^2 - 2Q = int int chi chi min(r,r')^2 + O(u^3) >= u^2/4 - O(u^3). The rule's estimate below, with n = 1 and F = 1, gives |c - 1| <= C eps^2 u^3. So **X - 1 >= eps^2 u^2/8 - C eps^2 u^3.**

**The rule.** Write a point as (w, x, v), with x across the ray and v the null offset. Point i precedes point j when w_i < w_j and v_j - v_i >= q_ij, the least action between them. The interval is l_i <= v_i <= 1 - m_i, with l and m the least actions from the source and to the end. At fixed w and x the integral over v is over a box cut by planes, all of the form v_i = constant or v_j - v_i = constant.

- *How the planes move.* If x* is the least-action path, then dq/d eps = -(1/2) int chi x*.sigma x*, and |d^2 q/d eps^2| <= C u max|x*|^2, because the Green's function between two points is at most C times its distance from the nearer end. Inside the interval |x_i|^2 <= C w_i(1-w_i).
- *Points beyond u.* Only l_i moves. There x* <= C u/sqrt(w_i), so the first and second derivatives are O(u^2/w_i) and O(u^3/w_i).
- *Points before u.* They have probability O(u^2). There |x*|^2 <= C u, so the derivatives are O(u) and O(u^2).
- *Second derivative of the integral.* Moving one plane costs its area. Moving two costs the area where they meet. All these areas are at most a constant, because each plane fixes one v in terms of another. The only parallel pair is l_i and 1 - m_i. They meet at the interval's edge, which adds a term of the same size as the pair terms, integrated over x.
- *Adding up.* There are at most n^2 planes, so n^4 pairs. One plane's second derivative gives int w (u^3/w) dw = O(u^3). Pairs give at most u^4 log(1/u). Points before u give O(u^4). Dividing by volume^n adds terms of the same sizes.

So |E_eps[F|n] - E_0[F|n]| <= C n^4 sup|F_n| eps^2 u^3, and |Phi(eps) - Phi(0)| <= C S_4 eps^2 u^3. That's smaller than |Phi(0)| eps^2 u^2/8 once u is below a constant times |Phi(0)|/S_4. ∎

The power n^4 is crude. I'd expect n^1 or so to be enough, but haven't proved it.

### Theorem 3: the condition can't be dropped (PROVED for the formula, new)

> Let K be the set of tides with size and rate of change at most kappa, with kappa small enough that no ray has a focal point. There's one fixed interval rule with **sum g_n sup|F_n| finite** and sum g_n E[F|n] = X **exactly**, on every ray of K. So for any smooth tide profile T, it's exactly right for eps T once eps is small, and hence right at every order in curvature.

*Proof.* K is compact. The chances of each finite order type are continuous on K. Products of them, and their sums, are averages of bounded functions of the order. By Theorem B, X is a uniform limit of such sums.

Build it in steps. Let B be the largest X on K, and Y_j what the first j steps give, with |X - Y_j| <= 2^(-j) B on K. Pick such a sum P with |P - (X - Y_j)| <= 2^(-j-3) B. Let U be a bounded unbiased estimate of P from m points. Average it over many separate groups of m points, and cut that average off at size 2^(1-j) B. Average the result over all labellings of the points, so that it depends on the order alone. Call this T_j, using n_j points in all. By Hoeffding's inequality the cut-off changes the mean by less than 2^(-j-3) B if there are enough groups. Then |X - Y_(j+1)| <= 2^(-j-1) B.

Set F = T_j/g_n when n = n_j, with the n_j increasing, and 0 otherwise. The sum of g_n sup|F_n| is at most sum 2^(1-j) B, and the rule's total is X. ∎

- By Theorem 1, sum sup|F_n| must be infinite for this rule. The two results fit together.
- **What it's worth.** The rule isn't practical, and its noise isn't bounded. For a rule like this, Proposition 1 also needs the volume to grow at least in proportion to tau^4 *and* at a steady rate. I haven't written that out.
- **What it changes.** "No fixed rule works" is true only for weights that die away fast enough. Say so every time.

### Numbers (`check-2-lens.py`)

Response to a thin sheet of matter at u, divided by u:

| u | 0.5 | 0.2 | 0.1 | 0.05 | 0.01 |
| --- | --- | --- | --- | --- | --- |
| needed | 0.625 | 0.928 | 0.981 | 0.995 | 1.000 |
| G4 | 0.450 | 1.201 | 0.689 | 0.251 | 0.013 |
| three points | 0.875 | 0.573 | 0.204 | 0.060 | 0.003 |

- G4 misses most of a sheet in the first or last 5% of the ray.
- My kernels give the referee's numbers for a steady tide (1/10, -2/105, -6/65) and his +0.0033 and +0.0035 for wiggling ones (I get +0.0035 and +0.0034; his are at eps = 0.1).
- Sprinkled test at 8 points, 30 million intervals, u = 0.5: -0.0830 +- 0.0002, -0.1431 +- 0.0004 and -0.420 +- 0.011, against -0.0833, -0.1437 and -0.4023. All within 1.6 sigma. (A first run of 6 million was 2 sigma off the other way.)
- Empty space at u = 0.01: needed 0.499 (eps u)^2, G4 gives 0.027 (eps u)^2.

**Best first-order error.** Worst case over tides with 0 <= f'' <= 1, using ten patterns of up to seven points. Plain links: 0.20. "Weight" is the rms spread of g_n F_n in flat space, for a rule that uses one n.

| Points | weight | sqrt(points) x weight | error |
| --- | --- | --- | --- |
| 10 | 4.9 | 16 | 0.037 |
| 30 | 3.0 | 16 | 0.025 |
| 100 | 1.6 | 16 | 0.023 |
| 300 | 0.84 | 15 | 0.024 |
| 100 | 3.2 | 32 | 0.011 |
| 300 | 1.7 | 30 | 0.011 |
| 100 | 6.1 | 61 | 0.006 |
| 300 | 3.8 | 66 | 0.006 |

- **From about 30 points up, only sqrt(points) x weight matters**, as step 3 suggests. The error is about 0.35 divided by it (NUMERICAL, these patterns only).
- It stops improving near 0.004, which is the limit of these ten patterns.
- The proved floor adds up what step 3 says a rule must miss near the ends. It falls as one over the *square*, and lies far below: 1e-4 against 0.023. So it's safe but not sharp, for these patterns.

## 2. The scatter from below

**Ruling: PROVED.** What J needs: bounded, zero outside a bounded region, continuous at the light cone, and not zero almost everywhere on the cone.

- **The formula is right.** I re-derived D(L,S). Adding a point z puts in J(z) e^(-rho V(z)) and kills every link that jumps over z. The measure of the x behind z gives the factor 12(x-1). The part of the variance linear in the points is a lower bound for any function of a Poisson web.
- **The dense limit is safe for a lower bound.** At fixed (L,S) the integrand converges, by continuity at the cone, and Fatou's lemma does the rest.
- **The Mellin step is right.** D commutes with stretching L, so it's a multiplier on L J.
- **A cleaner proof that m is positive (new).** Transform in S as well. For J = L^(-1 + i om) and Re p > 0,

      int_0^inf S^(p-1) D dS = (1/2) Gamma(p/2) [1 - 6/((p+1)(p - i om)(p + 1 - i om))],
      m(om) = (1/2 pi) int |that|^2 d tau   at p = 1/2 + i tau.

  The bracket tends to 1 for large tau, so it isn't zero everywhere, and **m(om) > 0 for every real om**, including 0. It's bounded and continuous in om, and tends to sqrt(pi/8). So m has a lower bound above zero. No equation needs solving.
- **The equation.** s(1-s) = -6 has roots s = 3 and s = -2, so s = i om never solves it. **But the reasoning was incomplete.** As S -> 0, D doesn't settle to that constant. It keeps an oscillating term, -3 Gamma(i om/2)/(1 + i om) S^(-i om). The conclusion survives, because a non-zero constant plus an oscillation isn't zero for all S. It just doesn't "vanish only if".
- **Numbers.** The new formula gives m = 8.139, 3.634, 1.533, 0.694 and 0.629 at om = 0, 1, 2, 8 and 40. The referee has 8.114, 3.634, 1.533, 0.694 and 0.629. His value at 0 is 0.3% low, which looks like his grid's cut-off at small S. That the smallest value is the limit 0.627 is still NUMERICAL.

**"No fixed shape has zero limit, for any F": PROVED**, for F bounded with a largest n and not zero almost everywhere.

- In t = log L, the limit of sqrt(rho) Var is a diagonal term plus a kernel k(t - t'). Theorem C's bound gives |k(t)| <= C e^(-(1-2e)|t|). Pairs at different angles drop out, because thin intervals overlap only within an angle of order rho^(-1/4).
- So m_F(om) is the diagonal constant plus the Fourier transform of k. It's analytic in a strip and tends to the diagonal constant, which is above zero. So it isn't zero everywhere, and its zeros are isolated.
- J isn't zero on the cone, so its transform is non-zero on a set of positive measure. The limit is then above zero.
- **Scope.** m_F could touch zero at some om. So for a general F the scatter has the right power for each shape, but no lower bound that covers all shapes at once. For links there is one.

## 3. The two repairs

### Lemma 1 and Proposition 1: a sketch with a gap, now filled

Assume: the spacetime is globally hyperbolic, the ray is the only causal curve from x_0 to y, and b(1,0) > 0. (The last isn't automatic: y could be the *first* focal point. No pair in between can be conjugate, or there'd be a timelike route.)

1. **Intervals shrink onto the ray.** In a globally hyperbolic spacetime J(x,y) is compact and can't jump outwards as x -> x_0. J(x_0,y) is the ray, so J(x,y) ends up in any tube around it.
2. **The two-point function is smooth in a tube.** The map (p, V) -> (p, exp_p V) is locally invertible at every pair on the ray, and one-to-one on that compact set, so also near it. That includes pairs that coincide. For p <= q in J(x,y), the longest causal curve from p to q stays in J(x,y), so it's this short geodesic. So the order inside is given by the sign of sigma(p,q).
3. **Scaling.** In coordinates (w, v, x) along the ray, shrink v by lambda^2 and x by lambda. On the ray, sigma and its first x-derivatives vanish. So lambda^(-2) sigma extends smoothly to lambda = 0, where it's the plane wave's two-point function. This is uniform on bounded sets, both ends included.
4. **The missing step: nothing escapes (new).** The interval might be long compared with its own scale lambda (which is about tau). Suppose points p_k in J(x_k,y) have rescaled size mu_k -> infinity. By step 1, mu_k lambda_k -> 0. Rescale by mu_k lambda_k instead. Then x_k tends to x_0, on the ray, and p_k tends to a point of size 1 that lies between x_0 and y in the plane wave. But with no focal point, only the ray itself lies between them. That's a contradiction.
5. So the rescaled interval stays bounded. The boundary sigma = 0 has no volume, so volume and order chances converge. **Lemma 1 holds along the whole ray.** ∎

**Volume >= const tau^4, for all sources at once.** If not, take x_k in the source with V/tau^4 -> 0 and a limit x. If x is inside the cone, V and tau have positive limits. If x is on the cone and isn't y, use steps 1 to 5. The argument allows the ray to vary, as everything is uniform for nearby rays. If x = y, stretch by the size of x_k - y. The metric becomes flat, smoothly, so steps 1 to 5 apply with a flat limit, and V/tau^4 -> pi/24. ∎

**Proposition 1 then holds for more rules than stated (new).** It needs only sum sup|F_n| finite, not a largest n. With V >= const tau^4, sqrt(rho) int d(tau^2) P(N = n) is at most a constant for every n: P is at most C/sqrt(n) while rho V <= 2n, that range has length at most C sqrt(n/rho), and beyond it P dies away exponentially. So the terms are dominated by C sup|F_n|. **This is the same condition as in Theorem 1.**

This assumes the one-route condition for every point of the source on y's past cone. It gives strength on the cone only.

### Theorem C, step 3: PROVED

- For x = (t, r) with t^2 - r^2 = s^2, sqrt((1-a)(1-b)) <= 1 - (a+b)/2 gives r r' <= t t' [1 - (s^2/t^2 + s'^2/t'^2)/2]. Hence cosh eta >= t t' (s^2/t^2 + s'^2/t'^2)/(2 s s') always. That's the referee's bound.
- **The angle term survives.** The extra term is r r'(1 - cos theta). If both r >= t/2, it's at least of order t t' theta^2. If one r < t/2, then s^2/t^2 > 3/4 already beats any theta^2, up to a constant. He asserted this. It's true.
- The rest goes through with L read as time. The volume element is r s ds dt dOmega <= t s ds dt dOmega. The angle integral converges for e < 1/2. The powers of density add up to -1/2, and the kernel is (t t'/(t^2 + t'^2))^(1-2e).
- J^2 must be the largest value across the thickness at each time and direction, as he says.

## 4. Has anyone done item 1 already?

**We found no earlier example of a proof that bounded-size order patterns in an interval must miss focusing near its ends, or miss it at first order in curvature.** Searched on 28 December 2026: arXiv (16 abstract and full-record queries), Zenodo (15) and one INSPIRE full-text query, on no-go, impossibility, Fisher information, Cramér-Rao, minimax, obstruction, null ray, thin lens and plane waves. Two web searches as well. This adds to [PRIOR-WORK.md](../PRIOR-WORK.md). The Zenodo query for "thin lens" failed each time.

The method isn't new. A specialist would call step 3 a standard two-point or Cramér-Rao argument. The closest:

| Source | What it has | What's left |
| --- | --- | --- |
| **Martín Gandul**, [Zenodo 22655783](https://zenodo.org/records/22655783), 8 September 2026. Introduction read | **The closest in method.** For a density on a 1+1-dimensional diamond: "For each cardinality N we determine exactly which first-order perturbations survive the passage from the continuous copula to the law of the unlabeled causal order". For N points they form a space of finite dimension. That's the idea behind the "one pair of tides" result above | "No statement here concerns higher dimensions, general Lorentzian spacetimes". There's no focusing and no response |
| **Pellegrin**, [Zenodo 23632256](https://zenodo.org/records/23632256), 25 October 2026. Main sections read | **The closest in setting.** For empty plane waves he gives the second-order kernels of two- and three-chains (eqs. A.3 to A.5). "Their kernel averages also suggest smoothing and cancellation". "Flatness of the bump at the initial endpoint also makes early-prefix signals especially small". Theorem 4.1 has two different waves that short chains can hardly tell apart | He says his finite-grid examples "are not separate general information-loss theorems". There's no general rule, no comparison with focusing, and no matter |
| **Ghosh**, [Zenodo 21931074](https://zenodo.org/records/21931074), 14 August 2026. Sections 6 to 8 read | "the causal order is a deterministic function of the sprinkled positions, so I_causet <= I_positions by data processing". That's the principle in step 3 | It's about how many points you need to *estimate* curvature. He calls his own result "not a no-go theorem for arbitrary causal-set observables" |
| **Anonymous**, [Zenodo 24750790](https://zenodo.org/records/24750790), 2 December 2026. Statements read, not the proofs | Theorem 12: in 1+1 dimensions, the best possible error for the curvature *at the tip*, from the order. "The lower bound holds even if the observer receives the coordinates of every sprinkled point" | Same mechanism, a bump squeezed into the tip. It's about curvature at a point, in two dimensions, for any estimator. No rays and no response |
| **Fathi**, [Zenodo 23678840](https://zenodo.org/records/23678840) | Theorem 8.2, already in PRIOR-WORK | |

Cite Martín Gandul, Pellegrin, Ghosh and the anonymous paper beside Fathi. None has been refereed, as far as we can see.

## What to change elsewhere

- **PROOF.md:** replace "First order in curvature" with Theorem 1. Weaken Theorem A's condition to sum g_n sup|F_n| finite. Add Theorem 2 if wanted.
- **"What this doesn't cover":** a rule whose weights die away slowly can be exact on all gently varying tides (Theorem 3).
- **Lemma 1:** add step 4 above. **Proposition 1:** the condition is sum sup|F_n| finite.
- **Theorem C, lower bound:** use the two-transform formula, and drop "vanishes only if".

## What this leaves open

- **Can a rule that's exact on smooth tides also have bounded scatter?** Theorem 1 forces slowly dying weights, but doesn't force infinite noise. If it can, the web has an exact fixed rule with a price. If not, exact waves and small noise exclude each other.
- **What's the sharp price of accuracy?** The proved floor falls as one over (points x weight^2). The patterns I tried do no better than one over its square root.
- **What's the right power of n in Theorem 2?**

## Files

`check-2-lens.py` (item 1, all tables) and `check-2-lower.py` (item 2), each with a `.out`.
