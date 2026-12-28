# Referee report on `blind/PROOF.md`

*28 December 2026. One AI referee, who didn't write the proofs. Verdicts were reached from the definitions and `PROOF.md` alone, before opening the blind agent's report or scripts. No specialist has checked any of this. Points marked **[mine]** are the referee's additions, and nobody has checked those.*

## Short version

Nothing is broken. Theorems 5, 6 and 7 need small repairs, and Theorem 2 needs its scope spelled out wherever it's quoted.

- **Possible (D=2).** One order-plus-labels rule has exactly the right average for every bounded non-negative mass background. It's quiet where the mass changes little in total along every causal chain. That covers a sudden change in *time*, and a mass that only ever rises.
- **Not shown.** The same rule is **not** quiet for a wall that stands still in space, nor for a slowly varying static mass. Those are the readings of the two README test cases that matter most for particles. Our runs show exponential-looking growth for the wall.
- **Impossible (D=2).** No rule, even one told every position, can be exactly right on average for all backgrounds *including ones that flicker on scales far below the point spacing*, and still have noise that keeps pace with the signal on each of them. This is a sampling limit. Nobody can see what the mass does between the points. It isn't about causal order.
- **It isn't a no-go for smooth or slowly varying masses.** For cells holding many points, the noise that the proof forces is smaller by about e^(-points per cell).

## Verdicts

| Theorem | Verdict | Repair or note |
| --- | --- | --- |
| 1. Exact average | STANDS | Uses the label of x. The fixed-reference variant also works |
| 2. Quiet if variation is o(tau) | STANDS | Scope: walls that are *future-set boundaries* only. Bound is very loose for steps (repair A) |
| 3. Label-list rule for mu=f(u)g(v) | STANDS | Confirmed by our own runs on a null step |
| 4. Its uniqueness | STANDS | |
| 5. Lower bound for any data rule | STANDS AFTER REPAIR | Leave out the cells that hold x and y (repair B) |
| 6. Fine chequer no-go | STANDS AFTER REPAIR | Repair B, and drop the "or the sup is infinite" case (repair C) |
| 7. One background | STANDS AFTER REPAIR | Repair C removes its last caveat |
| 8. Bound nearly reached | STANDS | Our runs agree with both W and W~ |
| 9. Chain rule growth | STANDS | |
| 10. Recursive = direct | STANDS | Add "with E\|K\| bounded on smaller intervals", so that E\|U\| is finite |
| 11. Cut-off rule passes | STANDS | Shows that "approximate" in the README is too weak |
| 12. Accuracy floor | STANDS | A floor that is constant in tau, not growth. For chequered classes only |
| 13. No exact order rule, D>=3 | STANDS | KNOWN here for D=4 and bounded rules (Gravity 13) |
| 14. No uniformly accurate rule, D=4 | STANDS | Bounds the *error* E\|K-G\|, not the bias. Needs mass features far thinner than the spacing |
| 15. Noise in any D | STANDS | Says nothing about how good the mean is |
| 16. Averaging, timelike wall | STANDS | Version (ii) isn't an R1 rule, as it needs left and right. Quietness unproved, as stated |

## Theorems 1 and 2: what we attacked

**Mean.** We rederived E L_N(s) = sum (-s rho V)^k/(k!)^2 and the resolvent identity with a reference that changes at each step. Three places could fail, and none does.

- *Conditioning.* Mecke's formula puts z in as an extra point, and then N(z,x) and K(y,z) use the open intervals I(z,x) and I(y,z). These are disjoint.
- *Label of the receiver.* mu(z) is a fixed number given z, so freezing the mass there adds no dependence.
- *Null sets.* mu is a function defined at every point, and x or y may sit on the wall. G ignores the value on a null set, but the frozen rule at x uses it, and is still exact, since the identity holds for *any* constant reference.

The time-reversed rule (frozen at y) works the same way.

**Variance.** The count of pairs of chains sharing i points is right: the unshared points of the second chain form a chain themselves, and the pair is fixed by them and by which i points are shared. The factorials check: (l!)^6 (i!)^4 before the square root. The exponents are of order (B tau^2)^(1/3) and (B tau)^(1/2), so B = o(tau) is the right condition for this bound.

**Counterexamples tried.** Spacelike, null and kinked walls, a receiver exactly on the wall, mass falling to zero, a ramp and an 8-step staircase. All are consistent with the theorem.

**Repair A: a better bound for steps [mine].** If the label changes at most J times along any causal chain, then only chains of length j <= J enter the rule, so

||K|| <= C sum_{j<=J} (C r/rho)^j ||N_j||, which is a polynomial of degree 2J in tau.

For a single step, ||K|| <= C + (C^2 r/rho)(rho V + rho^2 V^2)^(1/2). This is a two-line proof and much stronger than exp(tau^(2/3)). Use it for steps, and keep Theorem 2 for gradual one-way changes.

**Scope, which must travel with the claim.** "Future set" is doing real work. Causal chains can cross a timelike wall as often as they like, so B is infinite there. A static mass with gradient g has B of order g tau, which isn't o(tau) either. In our runs at rho=1, with labels 1 and 2, the frozen rule at a static wall gives E K^2 = 0.19, 0.40, 0.79, 3.0, 14, 49 at tau = 10, 15, 20, 30, 40, 50, a rate of about 0.14. A static wave of period 31 between the same masses goes 0.017, 0.024, 0.067, 0.80 at tau = 10, 20, 40, 60. NUMERICAL. This is the failure of one rule, not a no-go for static walls.

## Theorems 5, 6 and 7

**The logic is sound.** K is one rule for each density. The rule is fixed first, then tau, then the background, which may depend on both. K is unbiased for *each* sign pattern separately, so it's unbiased for the average over patterns. Unhit cells have signs the data say nothing about, whatever the rule does. Randomised rules are covered, and measurability is no problem because at each mesh there are finitely many cells.

**Fine-cell limit.** The o(1) is uniform for fixed j and gap, because double visits cost a total of order (cell volume) x V in an absolutely convergent series. The transform is right: we rederived k^(p) = 1/(2p sqrt(p^2+4m^2)), hence kappa sqrt(kappa^2+4m^2) = A^2/(2 rho).

**Repair B.** If the rule may use the labels of x and y, those two labels reveal the signs of the cells that hold them. Restrict T to other cells. The chains with gaps above e already avoid them, so nothing changes in the limit.

**Repair C [mine].** The theorem ends "either the sup is infinite, or...", and Corollary 7 then loses control of the signal. This isn't needed. For fine cells E_xi E K^2 >= W - eta and E_xi(1 + G^2) <= 1 + G_m^2 + eta. If every sign pattern had E K^2 < c(1 + G^2) with c = (W-eta)/(1+G_m^2+eta), averaging would give a contradiction. So some mu in M always has

**E_mu K^2 >= [(W-eta)/(5/4+eta)] (1 + G_mu^2).**

So noise outgrows signal exponentially, with no exceptions and no assumption on the sup. Corollary 7 follows with the same words for every diamond.

**Repair C matters, because the bare statement is empty.** M contains mu = m^2 + A cos(2mt), and there the *true* wave grows like exp(A t/4m) by parametric resonance. E K^2 >= G^2, so R3 as written fails on M for any exact rule, random web or not. We checked it: at m=1, A=0.5 the largest |G| is 0.70, 9.2, 88, 850, 12,200 in windows ending at tau = 20, 40, 60, 80, 100. Always quote the no-go relative to the signal.

**What the parenthesis after Theorem 5 does and doesn't show.** The bound does apply to families as smooth as you like. But no exponential growth is proved for coarse cells. [mine] To leading order at weak coupling, and for cells small against 1/m, replacing A^2/rho by A^2 v/q and subtracting the signal's own A^2 v gives a forced noise rate, relative to the signal, that is the fine-chequer rate times

x/(e^x - 1), with x = rho v the mean number of points per cell.

That's 0.58 at one point per cell, 5e-4 at ten and 4e-42 at a hundred. So the obstruction that's proved lives at or below the grain scale. It's CONJECTURE, not proved, that smooth classes have no exact rule that's quiet relative to the signal at such tiny rates.

**Is it a standard fact?** In method, yes. It's Cauchy-Schwarz for an unbiased estimator, applied to the Hoeffding (sign-product) decomposition with labels seen at random. Bounds of this type are textbook statistics. What's specific here is the wave application, the sum over chains and the closed-form rate. We haven't searched for it, so make no claim of novelty on it. The frozen rule is likewise the parametrix idea (a perturbation series with the coefficient frozen at the end point) with an unbiased random estimate. The search agent should look under "parametrix" and "unbiased simulation".

**In one sentence.** You can't have one rule that's exactly right on average for every background, including ones that flicker between the grains, and whose noise stays in proportion to the signal on all of them. You can have one that's exact for all of them and quiet on the ones that change only a limited amount along causal chains.

## Theorems 13 and 14: four dimensions

**13.** Correct. The poset law of n points depends only on n, so E K is analytic in V at 0, and the massive function contains odd powers of V^(1/2). Gravity 13 already says this just after its equation for K_m: "No bounded weight that depends only on the order of the elements between y and x can make it exact", for the same reason. The new parts are unbounded rules, all D >= 3, and any open range of volumes. Credit Gravity 13. The way out is a rule that looks at points *outside* the interval, which R1 excludes.

**14.** Correct. At first order the shift is Delta/(8 pi), and it comes entirely from the sphere S where the two light cones meet, as the small-tau series of the massive function confirms. Higher orders vanish, because two different points of S are never causally related. Three limits on what it says:

1. **It bounds E\|K-G\|, not \|E K - G\|.** The two data laws differ on an event of small probability, and an unbounded rule could fix its mean there. So this isn't a no-go for "right on average".
2. **It uses absurdly thin features.** The tube of width w has volume about pi^2 tau^2 w^2, so it's missed only if w is well below 1/(pi tau sqrt(rho)). That's the spacing squared divided by tau, far below the spacing itself.
3. **A gradient bound removes it [mine].** If the gradient is at most g in a fixed frame, a bump of width w has height at most g w. The same argument then gives a floor of only

   E\|K-G\| >= g/(24 sqrt(3) pi^2 tau sqrt(rho)) at leading order (pair at rest in that frame),

   which goes to zero as rho grows. And a rule told the positions does get there: fill in the mass from the nearest point and solve the wave equation. The largest hole near the interval shrinks to zero, G is continuous in mu in the sup norm, and it's bounded, so E\|K-G\| -> 0 uniformly over the class at a fixed pair. Any class of backgrounds sharing one modulus of continuity will do.

So Theorem 14 says nothing against approximate rules in 4D for smooth or slowly varying masses. Whether an *order-only* rule reaches uniform accuracy there is open. Smearing the detector should also remove the obstruction, because the spheres then sweep out a region with many points in it.

**A sharper version [mine].** In D=4 let K be any rule with E_mu K = G_mu for every continuous mu in [m^2, m^2+Delta], even one told positions. Let p be the chance that a point hits the tube. K is the same under both backgrounds unless it's hit, so \|G_1-G_m\| <= sqrt(p) (\|\|K\|\|_1 + \|\|K\|\|_m). The left side tends to Delta/(8 pi) and p to 0. So **the sup of E K^2 over the class is infinite at every fixed tau and density**, while G stays bounded. In D=3 the fine-cell sum also diverges at one insertion, because the square of G_0 isn't integrable at the light cone. So for D >= 3 "exact on every background" is the wrong thing to ask for, whatever the rule may use.

## Is "quiet" the right test?

Not on its own. Three problems:

1. **A useless rule passes.** Theorem 11's cut-off chain rule meets approximate R2 and R3 as the README states them. So the approximate version of the question already has a trivial yes. Replace it with accuracy that's *uniform in tau* over a time T(rho) growing faster than rho/m^3, the chain rule's own growth time.
2. **Quiet can still mean drowned.** For a step in time, the frozen rule's E K^2 levels off at 0.06 to 0.09 (rho=1, labels 1 and 2, tau from 10 to 100), while the signal's square falls like 1/tau. So noise over signal grows like sqrt(tau). [mine] With positions known, the noise from one step tends to a constant of order Delta^2/(64 m_a m_b rho). That passes the signal at a tau of order m rho/Delta^2 (times a number we didn't pin down). For Delta near m^2 that's the *same order of time*, rho/m^3, at which the chain rule goes wrong. The exponential blow-up is gone, but a single point-to-point response isn't usable for longer. At a uniform mass the noise falls with the signal, so this is a real cost of the step.
3. **Exact plus quiet isn't cheating.** The frozen rule doesn't rebuild coordinates and doesn't cut anything off.

Better test: E K^2 <= C (1 + G^2) as the minimum, and E(K-G)^2 <= C G_env^2 as the useful one, where G_env is the envelope of the signal. The label-list rule of Theorem 3 appears to pass the useful one on a null step: its E K^2 falls like 1/tau, from 0.028 to 0.00093 between tau = 5 and 160. NUMERICAL. The frozen rule fails it.

## Numerical checks, with new code

`noise.cpp`, `W.py` and `small.py`, all written from the definitions. Outputs are in `sim.txt`, `sim2.txt`, `W.txt` and `small.txt`.

**Means** (tau=5 unless stated, rho=1, 200,000 to 500,000 webs, target from a separate grid solver):

| Background | Target | Frozen rule |
| --- | --- | --- |
| Null step 1 to 2 | 0.09165 | 0.09226 +- 0.00048 |
| Step in time 1 to 2 | 0.04184 | 0.04125 +- 0.00062 |
| Step in time 3 to 0 | -0.18676 | -0.18332 +- 0.00260 |
| Kinked null wall | 0.07996 | 0.07966 +- 0.00049 |
| Receiver on the wall | -0.08880 | -0.08843 +- 0.00062 |
| Static wall | 0.07022 | 0.07048 +- 0.00054 |
| Rough chequer 0/2, cells 0.25 | -0.07515 | -0.07605 +- 0.00192 |
| Same, tau=6 | 0.08752 | 0.08948 +- 0.00334 |
| Rough chequer 0/3, cells 1, tau=4 | -0.09226 | -0.09136 +- 0.00328 |

All are within 1.4 standard errors.

**Noise of the frozen rule, step in time 1 to 2:** E K^2 = 0.088, 0.091, 0.091, 0.078(20), 0.063(10) at tau = 10, 20, 40, 60, 100. It doesn't grow. The fixed-reference rule reaches 112 at tau = 60.

**Theorems 6 and 8 on random labels** (m^2 = A = 1, rho = 1, 40,000 webs):

| tau | W, the bound | Rule told positions | W~ | Fixed-reference order rule | Frozen rule |
| --- | --- | --- | --- | --- | --- |
| 4 | 0.0930 | 0.0916(10) | 0.175 | 0.173(2) | 0.279(3) |
| 8 | 0.137 | 0.137(2) | 0.444 | 0.437(5) | 4.92(8) |
| 12 | 0.286 | 0.281(6) | 1.44 | 1.43(3) | 114(4) |
| 16 | 0.667 | 0.665(14) | 5.02 | 4.84(8) | 2800(100) |

W grows at 0.238 between tau = 40 and 60, against kappa = 0.248 in the limit. No rule fell below the bound.

**Cautions.** Runs where noise dwarfs the signal rest on rare samples, so late E K^2 values are likely too low. All long runs are at rho = 1 with m^2/rho of order 1, plus a few at 0.1 to 0.2. We didn't simulate D=4. Theorem 14 was checked by hand only.

## After the verdicts

We then read `blind/REPORT.md`. It already concedes the static wall failure, the resonance trivialisation, and the weak approximate notion, and our runs agree with it. Two changes to it are needed:

- Its headline "yes for a step, and for a one-way slow change" must keep the words "in time" or "one-way" when it's quoted.
- Its weak step 4 is removed by repair C.

## A fair statement of the result

In two dimensions, on a random web of points in flat spacetime, there's an explicit rule using only causal order and the mass values on the points whose average is exactly the right wave for every bounded, non-negative mass background. Its noise grows more slowly than any exponential whenever the mass changes by a limited total amount along every causal chain, such as a sudden change in time or a steady one-way drift. For a single step the noise is at most polynomial, though it does outlast the signal in the end. For a wall standing still in space, or a mass that rises and falls for ever, this rule isn't quiet, and whether another order-only rule is remains open in these proofs. No exact rule, even one told every position, can keep its noise in proportion to the signal for all backgrounds if they may flicker on scales far below the point spacing, because the points don't see the flicker. That limit all but disappears for masses that vary over many spacings. In four dimensions no exact rule built from the order between the two points exists, even for a constant non-zero mass, and nothing here rules out good approximate rules for smooth masses. All of this is for random webs, not all grainy spacetimes.
