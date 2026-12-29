# Can a rule on a random web carry a changing mass? A blind answer

Worked from the question alone: no project notes, no web search. No specialist and no second reader has checked the proofs.

## Answer

**It depends on how the mass changes, and the line can be drawn fairly sharply in two dimensions.**

1. **Yes for a step, and for a one-way slow change (D=2).** One explicit rule, using only order and labels, has exactly the right average for *every* bounded mass pattern. It is quiet whenever the total up-and-down of the mass along any causal path grows more slowly than proper time. That covers a sudden step across any "everything after this moment" boundary, any fixed number of such steps, and any bounded mass that only rises or only falls.
2. **No for all bounded patterns (D=2).** No rule can be exact and quiet for all of them, even if told every point's position. A finely chequered mass is only seen where there are points, so it looks like random labels, and an exactly unbiased rule must then carry noise growing like exp(kappa tau), kappa ~ A^2/(4 m rho) (+-A is the size of the chequering in mass squared, m the mean mass). The cause is sampling the background at random points, not causal order.
3. **A step in space (a wall that sits still) is not impossible.** My explicit rule is noisy there, but an averaged version of it is exact and stayed quiet in every run. No proof of quietness.
4. **Four dimensions is different in kind.** Exact rules do not exist there at all, even for one constant non-zero mass. No rule at any density is uniformly accurate over all continuous mass patterns. Only approximate rules on tamer patterns are left.
5. **"Error goes to zero as density grows" is too weak a test.** Cutting off large values of the ordinary chain rule passes it and is trivially quiet. The useful question is how far a rule stays accurate at fixed density. For chequered masses that is of order m rho/A^2.

A warning about the definition. E[K^2] >= G^2, and G itself can grow exponentially when the mass oscillates in time (G reached -2020 at tau=60 for mu=1+0.8 sin 2t, `resonance.txt`). Then nothing is "quiet", for a dull reason. The no-go above avoids this: G stays close to its constant-mass value there.

## The rule

k_m(N) = L_N(m/2rho)/2 (Laguerre polynomial of the number of points between; m is mass squared), and

K(y,x) = k_{mu(x)}(N(y,x)) - (1/rho) sum over z between of (mu(z)-mu(x)) k_{mu(x)}(N(z,x)) K(y,z).

It carries the wave exactly and directly at the local mass, and pays only for *changes* of mass.

## Claims

| # | Claim | Label | How checked |
|---|---|---|---|
| 1 | The frozen rule is exact for all bounded mu>=0, D=2 | PROVED (Thm 1) | Mean against a wave-equation solver on 9 patterns, within about 2 standard errors up to tau=20; beyond that the noisy patterns have large errors |
| 2 | It is quiet when variation along causal chains is o(tau) | PROVED (Thm 2) | Step: E K^2 = 0.10, 0.08, 0.09, 0.08, 0.07 at tau=10,15,20,30,40, against 0.28 to 214 for the chain rule. Ramp: 0.05 to 0.20 up to tau=60, against 13,850 |
| 3 | A rule using only the list of labels is exact and quiet for mu=f(u)g(v), and is the only such rule | PROVED (Thms 3, 4) | Simulated on eight or more stripes |
| 4 | Any exact rule, any D, has mean noise at least the "cell" sum | PROVED (Thm 5) | Special case checked by 6 and 7 |
| 5 | No exact rule is quiet on all bounded mu (smooth or two-valued) in D=2, with the explicit rate above | PROVED (Thm 6) | Bound solved numerically: 0.050 at tau=40, rate formula 0.0625 for A=0.5, m=rho=1. Transform checked to 15 digits |
| 6 | The bound is reached exactly by a rule that knows positions, and nearly by one that knows only order | PROVED (Thm 8) | Order-only second moment: predicted 0.0460, 0.0517, 0.0570, 0.0835, 0.172; simulated 0.0460, 0.0519, 0.0569, 0.0830, 0.167(10) at tau=5,10,15,20,30 |
| 7 | The step-by-step chain rule grows at kappa ~ m^3/(4 rho) at constant mass | PROVED (Thm 9) | Random-label version predicted 0.125, 0.395, 1.48, 5.97, 107; simulated 0.124, 0.392, 1.44, 5.43, 95(11) |
| 8 | Every direct rule is also a recursion with some coupling U; exact ones need a U that never dies away with separation | PROVED (Thm 10, D=2) | Identity checked numerically |
| 9 | Limited to slowly varying cells of volume v, any exact rule still has noise above the averaged signal by a factor (1-e^{-rho v})^{-d}, d the mean "degree" | PROVED (Thm 5) | |
| 10 | d grows roughly in proportion to tau, so that factor is a true but tiny exponential, of relative rate about e^{-rho v} | NUMERICAL | d = 0.23, 0.43, 0.86, 2.1(3) at tau=16,32,64,128 |
| 11 | Averaging over the unmarked points keeps exactness for any timelike wall | PROVED (Thm 16) | Means agree with the solver |
| 12 | The averaged rule is quiet for a straight timelike wall | NUMERICAL | With positions: E K^2 = 0.040, 0.0090, 0.0014, 0.00042, 0.00011, 0.000013 at tau=5,10,20,30,40,80. Order plus left/right: 0.033, 0.0078, 0.0056, 0.0023 at 5,10,15,20 |
| 13 | At fixed tau every rule, biased or not, has worst error at least about 0.31 A/sqrt(32 m^2 rho) for chequered masses (m tau large) | PROVED (Thm 12) | Integral checked numerically |
| 14 | D>=3: no exact rule even for one constant non-zero mass | PROVED (Thm 13) | |
| 15 | D=4: over continuous mu in [m^2, m^2+Delta], every rule at every density has worst error at least Delta/(16 pi) | PROVED (Thm 14) | |
| 16 | Any D: the frozen rule built from any bounded constant-mass rules is quiet when variation is o(tau); its mean inherits their bias | PROVED (Thm 15) | Not simulated in D=4 |
| 17 | The frozen rule is quiet for a timelike wall | FALSE | E K^2 = 0.15, 0.63, 2.6, 11 at tau=10,20,30,40 |
| 18 | The unbiased rule is unique once it must work for all two-valued mu | FALSE | Free directions left for n=1,2,3 points: 0, 1, 9 on posets (NUMERICAL, `nullspace.py`). The bound holds for every choice |
| 19 | Some single exact rule is quiet on every pattern that is not finely chequered | CONJECTURE | Only 2, 3 and 12 support it, with different rules |

## Where the line is

- **Exact, D=2.** Possible on: limited causal variation (o(tau)); mu=f(u)g(v), even wildly varying; probably timelike walls. Impossible on any class containing arbitrarily fine two-way chequering of fixed size A. Not settled: a mass that rises and falls for ever. The forced extra noise there is of relative order e^{-rho v}, which is nothing in practice for a mass varying over many point spacings. My rule is noisier than that: for a period of 20 its E K^2 went 0.04, 0.08, 0.28, 1.2 at tau=10 to 40.
- **Recursive or direct is not the line.** Any direct rule is a recursion with long-range coupling. The line is whether the coupling already carries the local mass exactly over long distances (quiet) or adds the mass point by point (exponential).
- **Four dimensions.** The exact version is empty. The light cone's sharp edge makes the answer depend on the mass on a two-dimensional sphere, which sprinkled points almost surely miss.

## Weakest steps

1. Theorem 6(a), the limit of fine cells, is written tersely: uniform control of cells met more than once rests on absolute convergence.
2. Theorem 14's vanishing of higher-order terms on the sphere is argued by measure theory, not computed.
3. Claim 12 is simulation at one density (rho=1, labels 0.5 and 1.5) and for a straight wall. The order-only version needs to know which of two spacelike points is on the right, which a bare poset does not always say.
4. In Theorem 6, the background with a small G and a noisy rule is guaranteed only if the rule's noise is bounded over the class at that tau. If not, the rule is noisy anyway, but perhaps on a pattern where G is large.
5. At tau=40 the noisiest simulated second moments are dominated by rare samples and are likely too low.
6. The frozen rule uses the label of x itself. If that is not allowed, a fixed reference mass in the outermost step fixes it.

## Ways out of the no-go

1. Restrict the backgrounds: one-way or limited changes, or anything smooth over many point spacings.
2. Give up exactness. A biased rule can be quiet, but no rule is then accurate beyond a proper time of order m rho/A^2 on chequered masses.
3. Let each point carry more than the local value, such as an average of the mass over its surroundings. The no-go needs the unseen gaps.
4. Put the field on the points only, and define the target from the points. Then there is nothing unseen to estimate.
5. Average the source and detector over a region. In four dimensions this removes the light-cone problem of Theorem 14.
6. Use something other than a Poisson sprinkling, such as a more even set. The no-go is about random sprinklings, not all grainy spacetimes.
7. Ask for quietness relative to the signal, or averaged over webs with the field reacting back. Not studied here.
8. Negative mu, unbounded mu and curved backgrounds: Theorem 5 still applies, the quiet rules have not been checked.

## Files

`KILL.md`, `PROOF.md`, `sim.cpp` (`sim_growth.txt`), `sim2.cpp` (`sim_slow.txt`, `resonance.txt`), `rb.cpp` (`rb.txt`), `rbo.cpp` (`rbo.txt`), `bound.py` (`bound.txt`), `cells.cpp` (`cells.txt`), `nullspace.py` (`nullspace.txt`), `checks.py` (`checks.txt`).
