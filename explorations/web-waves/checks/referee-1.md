# Referee 1: do the proofs hold?

*One AI agent, 28 December 2026, asked to break the builder's proofs in [PROOF.md](../build/PROOF.md) and the claims in [REPORT.md](../build/REPORT.md). All checks use my own code, beside this file. No specialist has checked any of this, and nobody has checked the fixes I suggest.*

## Verdict

**The rule survives. Two claims about it are false as written, one frozen test isn't met as written, and several proofs need a condition added.**

What's wrong, worst first:

1. **"Right to second order in curvature in any smooth spacetime" is FALSE.** The five fractions are correct, but what they cancel is the error up to the **fourth power of the ray's length**. If the tide varies along the ray, G4 is wrong already at **first** order in curvature with matter, and at second order in empty space. No rule covered by Theorem A can avoid this (proof below).
2. **"To see a change over the first fraction d of a ray, a rule needs of order 1/d^2 points" is FALSE.** Three points are enough if the weights are allowed to be of size 1/d^2. What's proved is a bound on points times weight.
3. **W1 isn't met as frozen.** It allows "one or two fixed numbers". G4 has seven.
4. **The field is never named.** Everything is about the strength on the light cone. That's the whole answer only for the scalar with conformal coupling, in flat, de Sitter or conformally flat space. An ordinary massless scalar, or a gravitational wave, also leaves a tail inside the cone in an expanding universe, and this rule has none.
5. **"No focal points" isn't enough.** The ray must also be the only causal route from x to y. If there's another route, the rule gives zero.
6. **W3 passes only in the limit.** At the density the builder simulated, I get 3.3% off at redshift 2 and 1.03% at redshift 1. Both are just outside the limits. They come inside at about five times that density.

Theorems A and B, Lemma 2 and the bound in Theorem C are right once small repairs are made. I give the repairs.

## Rulings

| Claim | Ruling | In one line |
| --- | --- | --- |
| Lemma 1, volume and order of thin intervals | **GAP, fixable** | Formula right, also for tides that don't commute. Needs "x to y has no other causal route". The source quoted proves it only for small regions |
| Proposition 1, mean strength | **GAP, fixable** | Formula right. The step that swaps limits needs a uniform lower bound on volume, compact source, and the field named |
| "Exact in de Sitter space" | **PROVED, in the limit of infinite density** | Every ray's tide is zero. At finite density it's not exact, and it's for conformal coupling |
| Theorem A, no fixed rule is exact | **PROVED** | The bound and the chosen universes are fine. The condition can be weakened, and the headline misdescribes it |
| "Needs of order 1/d^2 points" | **FALSE** | Explicit three-point counterexample |
| Corollary, fails near a big bang | **PROVED** | |
| Lemma 2, chain counts fix the strength | **PROVED**, one step loose | A one-line replacement makes it a clean two-sided bound. Holds for any tidal matrix |
| Theorem B, any accuracy over a compact range | **PROVED, for strength on the cone** | n0 must be at least the total number of points used, not "the degree of P" |
| Theorem C, upper bound | **GAP, fixable** | False as stated for sources off the cone. Step 3 is false near the observer. Both are repaired by using time instead of distance |
| Theorem C, "same power as links" | **GAP, fixable** | Only upper bounds were given. I supply the lower bound |
| Theorem C, ratio doesn't depend on duration | **GAP, fixable** | True for a fixed shape, if the source is continuous at the cone and the links' limit is above zero, which I show |
| Expanding-universe remark | **PROVED, but weak** | An upper bound whose constant grows with the range of sizes. No fixed ratio follows |
| Section 5, mixtures of chain sums | **GAP, fixable** | As written it covers nothing: the integral never converges absolutely. True with an ordinary limit. The number 0.911 is right |
| Section 5, short hops | **Argument, as labelled** | |
| The five fractions | **PROVED** | Re-derived exactly with general tides |
| "Second order in curvature in any spacetime" | **FALSE** | See 1 above |

## Kill tests

| Test | Ruling |
| --- | --- |
| **W1** | **Not passed as written.** It uses only the web: no coordinates, size, frame or patch. But "one or two fixed numbers are allowed", and G4 has two window numbers and five fractions. It passes only if the test is read as "one or two *adjustable* numbers". That's a fair idea of what the test was for, because algebra sets the fractions once the patterns are chosen. But the reading came after the rule, and the patterns were chosen after looking at 11 of them for noise and accuracy. So call it an amended test, with the date, not a pass |
| **W2** | **Passes**, for the conformally coupled scalar as density grows. The build files should say so. For an ordinary massless scalar in de Sitter space it fails "nowhere else", because the true response has a tail |
| **W3** | **Passes as written**, because it says "as density grows". The limits are 0.22% at redshift 1 and 2.75% at redshift 2, and I reproduce both. The builder's single sprinkled intervals pass in the thin limit (0.15 +- 0.14% and 2.72 +- 0.12%). No whole web has been dense enough to pass at either redshift |
| **W4** | **Passes in flat space**, for a fixed shape of source, once the lower bound below is added. In an expanding universe it's bounded by proof and steady in the simulations, not proved to have the same growth |

## Details, claim by claim

### Lemma 1: thin intervals

- **Right.** In the plane wave the two cones have shape matrices S_x and S_y. The Wronskian of the two Jacobi matrices gives E(w,0)^T (S_x + S_y) E(1,w) = E(1,0)^T up to sign, so det(S_x + S_y) = det E(1,0) / (det E(w,0) det E(1,w)). Nothing needs a diagonal tide. I checked it to 8 figures with a rotating tide, whose matrices at different times don't commute.
- **Sprinkled test.** `referee-1-plane.py` puts points in such an interval and tests the order pair by pair with the two-point action, never with b or c. The results are in the table at the end.
- **Gap 1: other routes.** "No focal points" doesn't stop a second causal route from x to y. **Counterexample:** flat space with one direction rolled into a circle. There are no focal points anywhere. But once a ray has gone more than halfway round, y can also be reached the other way with time to spare. The interval is then thick, holds a huge number of points, and F = 0. The true strength is 1 and the rule gives 0. The later image behind a cosmic string does the same. **Fix:** ask for a globally hyperbolic spacetime in which the ray is the only causal curve joining its ends.
- **Gap 2: the source.** Hamilton proves the needle limit for *small* regions with a single geodesic between any two points (his assumptions A1 to A3). He says that going further "is open" (Remark 3.5). PROOF.md uses it along whole rays and doesn't say so. **Fix (my sketch):** with the condition above, intervals shrink onto the ray as x nears it. No pair on the ray is conjugate, so the two-point function is smooth near the ray and its rescaling tends to the plane wave's, ends included. Then V/tau^4 is continuous up to the cone.
- Pellegrin's eq. (3.10) is quoted correctly. It covers fixed-polarisation plane waves only, as PROOF.md says.

### Proposition 1: mean strength

- **The formula is right.** I re-derived the constant, g_n and R.
- **Swapping the limits.** The proof is one sentence. It needs V >= const * tau^4 for every x in the source, all at once. Near y that's the flat limit. Near the rest of the cone it follows from Gap 2's fix, and away from the cone from compactness. Then sqrt(rho) int d(tau^2) P(n < n1) has a fixed bound, and what's left is r dr, as claimed.
- **Unbounded past.** It isn't covered. The source must have compact support, or fall off fast enough for a bound of this kind.
- **What "strength" means.** It's the weight of the light-cone spike when density goes to infinity at fixed x and y. At finite density the mean response is spread over tau^2 of order rho^(-1/2), and it's wrong for x within a few times rho^(-1/4) of y. That's why the builder's nearest bin reads 0.63.
- **Which field.** PROOF.md and REPORT.md never say. The cone strength is the same for any coupling, but the tail isn't. In an expanding universe an ordinary massless scalar has a tail unless a'' = 0. In a general curved spacetime even the conformally coupled one has a tail. So REPORT's "a fixed rule can be as accurate as you like ... in any smooth curved spacetime" should say "as accurate in its strength on the light cone".

### Exact in de Sitter space

- Along every ray the Ricci part R_kk and the Weyl tensor are zero, so the tide is zero and the plane wave is flat. Points off the ray don't matter, because the whole interval shrinks onto it. **PROVED** in the limit. The value is exactly 1 in my code too.
- It isn't exact at finite density, since volumes of thick intervals differ. "Exact in flat and de Sitter space" should carry "as density grows".

### Theorem A

- **The bound holds.** Two sets of n independent points differ in total variation by at most n times the one-point difference, and an average changes by at most 2 sup|F| times that. In conformal coordinates the order is the flat one and only the density in w changes, so one dimension is enough.
- **The chosen universes are allowed.** With u = 1/a, dH/dt = -u u''. So convex u is exactly the null energy condition, and smooth convex examples exist. I used u = 1 + (1 - w/d)^3 for w < d. G4's strength falls to 0.77, 0.57, 0.51 and 0.501 for d = 0.3, 0.1, 0.03 and 0.01.
- **They're odd universes.** Expansion stops dead, which breaks the dominant energy condition. That isn't needed. **Plain radiation does the job, with a weaker condition.** The strength is at most R * sum g_n sup|F_n|, and R -> 0 as a_x -> 0. So no rule with **sum g_n sup|F_n| finite** is right on every ray. G4's strength is 0.81, 0.43, 0.15 and 0.05 when a grows by 4, 10, 33 and 100.
- **The headline is wrong about the condition.** REPORT says "rules whose weights don't grow too fast". But S = sum g_n n sup|F_n| diverges even for *constant* weights. The weights must **die away faster than n^(-3/2)**, or n^(-1/2) with my version. PROOF.md states S correctly. The headline should say "whose weights die away fast enough, such as any rule with a largest n".

### The 1/d^2 remark: FALSE

Take n = 3 and F = N[1 + k(q_10 - 1)]. In the universes above, q_10 - 1 is about -0.86 d^2 for small d. Choose k = (X-1)/(q_10 - 1), about -1.2/d^2. The rule is then exactly right in flat space and in that universe, with three points, for any d. What Theorem A does show is that (n) times (size of F) must reach order 1/d^2. **Fix:** say "needs of order 1/d^2 points *or weights of that size*, which cost noise". The same sentence is in REPORT's table of failures.

### No rule is right even at first order in curvature (my addition)

Let 1/a = 1 + eps*f(w), with f fixed and eps -> 0. Then

- X = 1 + eps [ f(0) + f(1) - 12 int w(1-w) f dw ] + ...
- sum g_n E[F|n] = const + eps int kappa(w) f(w) dw + ..., with kappa bounded by a constant times S.

Take f convex and decreasing, equal to 1 at w = 0 and 0 beyond w = d. The first bracket tends to 1 as d -> 0 and the second integral tends to 0. So for some smooth f that obeys the null energy condition, the two disagree at first order in eps. **PROVED for every rule with S finite; nobody has checked this argument.** It sharpens Theorem A, and it rules out claim 1 for G4 or any relative of it.

### Lemma 2

- **PROVED for any symmetric tide.** Only det E is used, never a product of two scalars.
- **Loose step.** "Bounded by the flat-type growth exp(sqrt(L+M)t), the last term is at most const * Psi" needs a *lower* bound on Psi, and none is given. **Fix, one line:** b > 0 and Psi = b + L int b Psi. The extra term in Psi'' is b_tt + L int b_tt Psi, the same expression with b_tt in place of b. So the extra term lies between min and max of b_tt/b, times Psi. With |b_tt/b| <= M', Psi is trapped between the solutions of Psi'' = (L - M')Psi and Psi'' = (L + M')Psi. That gives the asymptotics with an error of at most a constant times M'/sqrt L, the same for the whole family.
- **Sign.** b_tt/b = -(1/2) tr A - (1/2) tr(shear^2). So b_tt <= 0 under the null energy condition and in empty space. Only the bound matters. M' is finite because there's no focal point, ends included.
- **Numbers.** For a rotating tide, R times the expression is 0.935, 0.964, 0.981 and 0.990 at m/c = 25, 100, 400 and 1600. The error halves each time, as 1/sqrt L should.

### Theorem B

- b, c, X and p_k are continuous when the tides vary uniformly. Equal p_k force equal X by Lemma 2. A continuous function on a compact set of sequences can be matched by a polynomial in finitely many entries. All correct, including that c is itself fixed by the p_k.
- Two rays of different length or tide can share all p_k and still be fine, because X is then the same.
- **Products.** Disjoint sets of points give unbiased products, because the n points are independent. That needs n at least the *total number of points used*, not "the degree of P".
- The flat ray must be added to K before setting P = 1 there. That's harmless.
- F is bounded, but nothing limits how big the weights are. The noise cost isn't controlled.
- It inherits the conditions above: one causal route, and cone strength only.

### Theorem C

**The covariance bounds are right.** Replacing the shared region by a fresh copy gives |Cov| <= 4B^2 min(1, rho|I n I'|). The mix with P and P' is right too. The volume bound holds, with the better constant pi/8 in place of 2 pi. Powers of density: 2 - e from the prefactors, -1 from the two measures, -2(1-e) from the volumes, 1/2 - e from the angle. They add to -1/2.

**Three things need fixing.**

1. **Step 3 is false near the observer.** With s = s' = L' = 1 and L -> 0, cosh(eta) tends to 1.41, but the claimed bound grows like 1/L. **Fix:** let L be the *time* back from y, not the distance. Then cosh(eta) >= (L L'/2)(s^2/L^2 + s'^2/L'^2)/(s s') always, and the angle term survives as well. The rest goes through.
2. **The bound is false for a source off the cone.** If J is zero on the cone but not inside it, the right side is zero and the variance isn't. **Fix:** use the largest J^2 across the thickness at each time and direction, or state the bound for the limit.
3. **The limit needs J continuous at the cone.** "Bounded" allows a source that wiggles faster and faster towards it.

**x' inside I(x,y).** I did this case in full, since x' then raises n by one and the overlap bound doesn't apply. The integral gives rho^(-1/2) times (L'/L)(1 - L'/L), so the stated kernel is right. Schur's test with weight L^(-1/2) gives finite integrals in both variables.

**"Same power as links" was not proved.** The proof gives upper bounds for both rules, and two upper bounds say nothing about a ratio. The missing half (my addition):
- *Links.* Keep only the part of the variance that's linear in the points. Stretching symmetry turns the dense limit into int |h(om)|^2 m(om) d(om), with h the Mellin transform of sqrt(L) J. As s -> 0, that part vanishes only if i om (1 - i om) = -6, which no real om satisfies. So m > 0 everywhere, and m tends to sqrt(pi/8) = 0.627 for large om. The smallest value I find is that limit (NUMERICAL). So the links' scatter has the matching lower bound, for every shape at once.
- *Any F.* The full m is analytic and tends to a positive constant, so its zeros are isolated. No fixed shape can have zero limit. So the power rho^(-1/2) is exact for every rule and every fixed shape.
- With this, "the ratio tends to a fixed number for a given shape" is **PROVED**, and the ratio is bounded over all shapes.

**In an expanding universe** the order is still flat, so the upper bound does carry over, with constants that depend on the range of a. Those constants grow without limit towards a big bang. It isn't proved that the ratio tends to one fixed number for all distances, and REPORT doesn't claim it is.

**R100.** The contrast is fair and fits R100's scope.

### Section 5

- "The integrals converge absolutely" is never true. In flat space psi(1; -u^2) = sin(u)/u, and its size integrates to infinity. In our universe int |psi| du keeps growing like log u. **Fix:** ask only for an ordinary limit, plus int |weight(q)| dq/q finite. The partial integrals are bounded, so the swap is allowed.
- The ratio at redshift 1 is 0.911, as stated. At redshift 2 I get 0.771.

### The five fractions

`referee-1-g4.py` uses exact algebra with a general tide: three free symmetric matrices that don't commute, for its value, slope and curvature at mid-ray. The slope drops out by symmetry. Four invariants are left, giving four equations, plus the flat condition. The unique answer is **9251/192, -2217/16, 3795/28, -19305/448, -715/672**. All five agree.

### "Right to second order in curvature": FALSE

G4 minus 1, per unit of eps (matter) or eps^2 (empty space), for weak tides eps*f(w):

| Tide along the ray | links | G4 | G4's error starts at |
| --- | --- | --- | --- |
| matter, steady | -0.0997 | 0.0000 | order 3 or later |
| matter, 1 + cos(2 pi w) | -0.0668 | **+0.0033** | order 1 |
| matter, 1 + cos(6 pi w) | -0.0968 | **+0.0035** | order 1 |
| empty, steady | -0.00754 | 0.0000 | order 3 or later |
| empty, cos(2 pi w), one gravitational wave cycle | -0.00220 | **-0.00068** | order 2 |
| empty, cos(6 pi w) | -0.00028 | **+0.00004** | order 2 |

Over one cycle of a gravitational wave, G4 removes only about 70% of the links' error. The true statement is that the error falls as the **sixth power of the ray's length** in a fixed smooth spacetime. I checked that on a rotating tide: error/L^6 settles near 0.0003. **Fix:** say "right to fourth order in the length of the ray", in PROOF, REPORT and anywhere it's repeated.

### Numbers

- **Strengths.** I get every links and G4 entry in REPORT's table, by two routes (the a^4 formula, and the tide along the affine ray).
- **T6 column: three entries are slightly off.** With the weights in `series6.json` I get 0.9887, 0.9560 and 0.8560 at redshift 2, 3 and 5. REPORT has 0.9890, 0.957 and 0.859. The builder's own `intervals.out` has 0.98872.
- **Finite density** (`referee-1-thick.py`, exact volumes, no random numbers). Density is in the builder's units and the window is 20 to 160 points:

| Density | redshift 1 | redshift 2 |
| --- | --- | --- |
| 5.1e7 (the builder's webs) | 1.03% off | 3.27% off |
| 1e8 | 0.80% | 3.13% |
| 3e8 | 0.55% | 2.97% |
| 5e9 | 0.30% | 2.81% |
| infinite | 0.22% | 2.75% |

- So the builder's far bin (redshift 1.79, 0.975 +- 0.007) agrees with what I expect at that density (0.974), not only with the infinite-density 0.981 REPORT compares it with. At redshift 1.10 I expect 0.988 and the builder found 0.990 +- 0.009.
- **Fix for W3's wording:** say that no web was dense enough to pass at the exact redshifts, and that a density about five times higher should be.

**Rotating tide, sprinkled** (`referee-1-plane.py`, 1 million intervals of 8 points, links 0.7393):

| | formula | sprinkled |
| --- | --- | --- |
| q_10 | 0.9311 | 0.9325 +- 0.0008 |
| q_20 | 0.8813 | 0.8839 +- 0.0014 |
| q_30 | 0.8465 | 0.8503 +- 0.0023 |
| q_22 | 0.714 | 0.727 +- 0.036 |
| G4 | 1.018 | 1.008 +- 0.039 |

These patterns move together, so the first three count as one difference of 1.7 sigma. Two smaller runs with other point counts came out 0.4 sigma high and 1.6 sigma low on q_10. I read the three together as agreement.

**Flat webs, own code** (`referee-1-web.cpp`, window 10 to 40, so noisier than the builder's). What matters in flat space is density times duration to the fourth power, rho T^4:

| rho T^4 | webs | links' scatter | lower bound, dense limit | G4 / links |
| --- | --- | --- | --- | --- |
| 9.8e2 | 800 | 0.109 | 0.137 | 14.5 +- 1.1 |
| 1.6e4 | 800 | 0.065 | 0.069 | 24.9 +- 1.3 |
| 2.5e5 | 800 | 0.0344 | 0.0343 | 29.5 +- 1.1 |
| 1e6 | 600 | 0.0247 | 0.0242 | 33.0 +- 1.9 |

- The links sit almost exactly on my lower bound once the web is dense. So nearly all their noise comes from single points, and the bound isn't slack.
- **The ratio isn't flat at low density.** It doubles over this range, because G4 needs thick intervals that don't fit near the observer. My runs don't show clearly that it has stopped rising. The proof says that it must, in the dense limit. REPORT's "doesn't grow with density, distance or duration" needs "once the web is dense enough".

## What I couldn't break

- The rule's strength at any redshift in the table, the five fractions, and the formula behind them.
- Theorem A, in a stronger form than claimed.
- Lemma 2, including tides with no fixed axes.
- The power rho^(-1/2) in the scatter.

## What I didn't check

- `web.c`, `intervals.c` and `vacuum.c` line by line. I compared results only.
- The search for earlier work (W5).
- T6's algebra. I only evaluated its weights.
- Whether my own additions are already published. These are the first-order result, the lower bound on the links' scatter, and the repair to Lemma 1. A fresh reader should check all three before anyone relies on them.

## What this leaves open

- Is there a rule, with a window that grows with something the web can count, that's right at first order in curvature for every tide? Any rule with S finite isn't.
- How much noise does each step in accuracy cost? Points times weight must reach 1/d^2, so there should be a sharp trade-off.
- Can the tail inside the cone be added using only the web? Without it, this doesn't carry an ordinary massless scalar or a gravitational wave across our universe.

## Files

`referee-1-g4.py` (fractions), `-rays.py` (any tide), `-frw.py` (expanding universes, Theorem A, Lemma 2, section 5), `-thick.py` (finite density), `-lower.py` (links' lower bound, step 3), `-plane.py` (sprinkled rotating tide), `-web.cpp` and `-web.py` (flat webs). Each has a `.out`. The web runs used seeds 1 and 2 (400 webs each, density 2.5e5) and 11 and 12 (300 each, density 1e6). Raw run files aren't kept. Build with `g++ -O3 -march=native -ffast-math`.
