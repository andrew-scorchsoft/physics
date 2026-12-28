# Check 4: what changed in version 3

*28 December 2026. A second AI reader, not a specialist, who had no part in drafting. I checked everything that changed between versions 2 and 3, and read the whole of version 3 once. I didn't redo what the earlier referees covered.*

## Verdict

**The new arguments are right. I found no wrong equation, and nothing that touches a theorem. Seven changes of wording are needed.**

- **The three reasons in Appendix A(ii) hold.** Every classical wave in the proof has a smooth second-order metric, with its l = 0 and 1 parts, and nothing obstructs it. The area may be taken term by term.
- **The rule for the edge is well defined and agrees with Theorem 1**, once it says what the l = 1 part is a function of.
- **What the stationary edge is: right, for any Λ and both parities.** I got it by a shorter route that also proves Lemma 3. But more than one surface has the property, so "the surface" is wrong.
- **The rebuilding step still proves what the theorem needs.** The shortening cut one fact that the proof uses.
- **The reply to Conboye and Ó Murchadha gives the wrong reason.**
- **The credits point to the right places.** Three descriptions need correcting.

This checks a clean leading-order result. It doesn't move it closer to a breakthrough.

## Required changes

### 1. Appendix A(i): the reply to Conboye and Ó Murchadha

The quotation is exact. The reply says our formula escapes because it "isn't a local expression in a and b". But their sentence is about two scalar functions of any kind. With Ψ₁ = b/λμ and Ψ₂ = a/λμ, our own formula E = −𝖳[Ψ₁] − curl 𝖳[Ψ₂] is explicit and local in two scalar functions, and so is Dain and Friedrich's. What differs is the setting. Their sentence follows one about "a conformally transformed spatial metric", and their abstract says that only one potential is found "in a more general spatial slice". Replace

> There's no clash\new: our formula needs a flat ball and a chosen centre, and it inverts an operator on each sphere, so it isn't a local expression in $a$ and~$b$.

with

> As we read it, that's about a general spatial metric, and they add that the form depends on boundary conditions. So there's no clash: our formula, like Dain and Friedrich's, needs flat space and a chosen centre, and ours is for fields that are smooth there.

### 2. Appendix A(i): restore the fact that was cut, and state Dain and Friedrich's exception

The check of the formula also needs 𝖳 to be transverse and traceless, with xⁱxʲ𝖳ᵢⱼ = 0. Version 2 said so and version 3 doesn't. Replace

> To check this, use $x^j\mathsf T_{ij}=-\ell_i(\ell^2+2)\Psi$ and $\ell^2=-\lambda$.

with

> To check this, use that $\mathsf T$ is transverse and traceless, with $x^j\mathsf T_{ij}=-\ell_i(\ell^2+2)\Psi$, $x^ix^j\mathsf T_{ij}=0$ and $\ell^2=-\lambda$.

Dain and Friedrich's Theorem 4.1 has four extra terms (their eqs. 76 to 79), with ten constants in all. So one complex function isn't enough on the punctured ball. Replace

> Dain and Friedrich~\cite{df} proved it for the punctured ball,

with

> Dain and Friedrich~\cite{df} proved it for the punctured flat ball, apart from ten constants with $l=0,1$ that a field smooth at the centre doesn't have,

### 3. Step 3, "What this edge is": it isn't one surface

A shift in time doesn't change θ_lθ_k at first order, and nor does an l = 1 shift. So many surfaces keep the round value. They are exactly the first-order stationary edges, which is a better statement. Replace

> To first order it's the surface on which $\theta_l\theta_k$ keeps its round value, $-2f/R^2$. That needs no choice of gauge.

with

> To first order, the stationary edges are exactly the surfaces near the round one on which $\theta_l\theta_k$ keeps its round value, $-2f/R^2$. That needs no choice of gauge. (They can differ from each other in time, and by a shift with $l=1$.)

Then replace "The edge at fixed $V_3$ is in the same place in space, and differs only in time." with

> For $\Lambda=0$ the edge at fixed $V_3$ is one of these. It fixes the time as well.

### 4. §6, "The rule for the edge": say what the l = 1 part is a function of

Replace

> its geodesic distance from $o$ has no $l=1$ part.

with

> its geodesic distance from $o$, as a function of direction at $o$, has no $l=1$ part.

### 5. §2: three descriptions of other people's work

**Toupin** says what the geometric term is, and doesn't name the vacuum. Their Corollary 4 is about "entanglement equilibrium", and they add that the term "is the canonical energy of Hollands and Wald". Replace

> They call the vacuum a strict maximum in the ``state directions'' and leave the geometric term uncalculated.

with

> They call the equilibrium state a strict maximum in the ``state directions''. They say that the geometric term is Hollands and Wald's canonical energy, and don't calculate it.

**Jensen, Sorce and Speranza**, eq. 5.46, has no geometric term. It's minus one relative entropy for the fields, minus another for the observer. Replace

> Jensen, Sorce and Speranza have the same form with an observer included (\cite{jss}, eq.~5.46).

with

> Jensen, Sorce and Speranza include an observer, and get $-\Srel$ minus a second relative entropy for the observer (\cite{jss}, eq.~5.46).

**Kudler-Flam and others** do use a regulator. It's in their title. Replace "defined $\Delta\Sout$ without a cut-off and proved" with

> defined $\Delta\Sout$ with a covariant regulator in place of a short-distance cut-off, and proved

### 6. "No theorem or formula has changed" isn't quite true

Theorem 2 now says what K is for photons, and assumes that it's the modular Hamiltonian. That's a new assumption in the statement. In the manuscript, replace "No theorem or formula has changed." with

> No formula has changed. Theorem~\ref{thm:max} now says what $K$ is for photons, and what it assumes about it.

In the README, replace the same line with

> No formula has changed. The theorem about the maximum now says what it assumes about photons.

### 7. Say what has been checked now

*Status box.* Replace "The parts marked \new\ are worded afresh in version~3, and only the AI that drafted it has checked them (\S\ref{sec:checked})." with

> Another AI has since checked what changed in version~3 and read it through once (\S\ref{sec:checked}).

*§9, "What has been checked least".* Replace everything from "Only the drafting agent" to "reworded them." with

> Another reader checked what changed in version~3 (\repo{papers/gravity/gravity-37/reviews/check-4.md}{\texttt{check-4.md}}): the three reasons in step~(ii) of Appendix~A, the rule for the edge, what the stationary edge is, the shorter step~(i) and the new credits. They found no wrong equation, and corrected some wording.

In the same paragraph, replace "Nobody has refereed version~3 as a whole." with

> The last reader read version~3 through once, but didn't redo the parts that hadn't changed.

*README.* Replace the bullet that starts "**Only the drafting agent has checked the new wording in version 3**" with

```
- **What changed in version 3** has been checked by [another agent](reviews/check-4.md), who found no wrong equation and corrected some wording. They read the whole paper once, but didn't redo the parts that hadn't changed. The drafting agent rechecked the [algebra](reviews/drafter-numbers.py) and the [edge's jitter](reviews/drafter-jitter.py).
```

The daggers can then go. If you use other wording than mine in changes 1 to 5, nobody has checked it.

## Suggestions

- **There's a one-line proof of what the edge is, and of Lemma 3.** At first order in vacuum, √a is linear along a null generator, because the shear only enters squared. So the area swept back from *any* surface to the tip is ⅔a/θ_l. The multiplier of V₄ is 3f/R², which gives

  r_k = aθ_k + (3f/R²)(⅔a/θ_l) = (a/θ_l)(θ_lθ_k + 2f/R²).

  Swap k and l and you have r_l. Both vanish exactly when θ_lθ_k = −2f/R². It needs no gauge, no harmonics and no cone from a special tip, and it holds for any Λ. Lemmas 1 and 2 follow from it and the Gauss equation. It's new here, so it needs its own check if it goes in. The rays below are a start.
- **Appendix A(ii), "First".** A reader may expect trouble from the background's symmetries. One sentence would settle it: "Those obstruct a solution only on a closed slice. Here the outer sphere is free to carry the mass and momentum." Also say "through order $\varepsilon^2$", as "up to" can leave that order out.
- **Appendix A(ii), "Third".** The products are of data at *two points* of the same sphere, because of the 1/λμ. "At pairs of points on the same sphere" is clearer.
- **"The step from classical waves to all states got only a light search"** is honest and should stay.

## What passed, and how

### 1. The three reasons in Appendix A(ii)

| Claim | How I checked it | Result |
| --- | --- | --- |
| The constraints separate | By hand. The slice has no extrinsic curvature in the background, so the second-order metric and momentum each have their own equation and source | Right |
| The conformal factor | By hand: with h = 4ψγ, the change in the slice's scalar curvature is −8(∇² + Λ)ψ. For Λ ≤ 0 there's no zero mode. For Λ > 0 the ball is a cap of a 3-sphere, of angle χ. Its lowest eigenvalue, in units of Λ/3, is (π/χ)² − 1, and that has to beat 3 ([script](check-4-edge.py), part 3) | Right for any cap smaller than a hemisphere. That's what "inside the horizon" means, and f > 0 leaves room for a slightly larger ball |
| The vector potential | By hand: a zero mode would be a conformal Killing vector that vanishes on a sphere, and there isn't one | Right |
| Obstructions, and l = 0, 1 | By hand: they come from Killing fields on a closed slice. A ball has an edge, so the source's l = 0 and 1 parts are allowed for by the values at the outer sphere | None |
| Evolving it | By hand: the source is conserved because h solves the first-order equations. The larger ball's diamond contains a neighbourhood of the closed one | h₂ is smooth where Theorem 1 needs it |
| 𝓔₂ is a quadratic form | By hand: X[u] and h[u] can be chosen linear, h₂ comes from a quadratic source, and Step 0 says the choices don't matter | Right |
| Term by term, with the edge terms | By hand: by Theorem 1 for u ± v, 𝓔₂'s bilinear form equals −4G times K's for every pair of waves. So it has K's bound, and a bounded form extends to the convergent sum in one way | Right. The edge terms need no estimate of their own |
| K's bound | By hand: φ is r times a, up to a factor. K then has only a and ∂_r a, or the same for b, with weights 1/λμ and 1/μ. As kernels on the sphere those are bounded and logarithmic | Right |

### 2. The rule for the edge

- **Fixed once each:** Σ sets the time, the centring sets l = 1, stationarity sets l ≥ 2 and V₄ sets the size. The shape has one solution, because μ ≠ 0.
- **It agrees with Theorem 1.** Being stationary within Σ is only one condition. But some fully stationary edge exists, and a displacement from it costs μX² with no cross term in time (Lemma 2). So the edge in Σ differs from that one only in time and by l = 1, and is stationary itself. 𝓔₂ is then the same by Step 0.
- **The size:** the wave has l ≥ 2, so it changes neither V₄ nor the stationary size at first order.
- **The choice of o doesn't matter** for waves on these backgrounds: moving o or tilting its time direction is a symmetry of the background.
- **Matter:** the formula in my first suggestion gains a different source along each cone, so r_k and r_l can't both vanish in general, even without a trace. That's what the paper says.

### 3. What the edge is

- **By hand:** the round value, the Gauss equation with its −2C_rtrt (checked on Schwarzschild), ν on S, and −2μX/R³ are all right. The shears of l and k enter only as a product, and both vanish in the background, so that cross term is second order. So is the twist. The l and k expansions depend on how you scale them, but their product doesn't.
- **By light rays, without Lemmas 1 to 3** ([script](check-4-edge.py), part 1). I dented a sphere at random in space and time (l = 0 to 3), and put it in waves with every l ≥ 2 and both parities, at ΛR² = 0.61, 0 and −0.76. I shot rays along both cones to get the swept areas and expansions. r_kθ_l/a and r_lθ_k/a match θ_lθ_k + 2f/R² with errors that fall by 3.98 to 4.02 when the wave is halved, so the match is exact at first order.
- **Fixed V₃, Λ = 0:** stationarity there makes the edge's mean curvature in the slice 2/R and its expansion in time zero. So θ_lθ_k is −2/R², as claimed.

### 4. The rebuilding step

- **The formula:** I rechecked it with exact polynomials for five pairs (a, b), with l = 2 to 5. E is symmetric, transverse and traceless, and gives back a and b.
- **Dain and Friedrich, Theorem 4.1**, says what's needed: *every* smooth solution on the punctured ball has their form. Their eqs. 72 to 74 show that E_rr and the curl part fix the rest for l ≥ 2. Their extra terms are all singular at the centre, so a = b = 0 gives E = 0.
- **Jezierski, Theorem 7 and appendix B:** right. The two functions are 2xⁱxʲEᵢⱼ and the same for the magnetic part, and eqs. B.5 to B.8 use the second one's time derivative, which is our b. So "the same two functions" is fair.
- **Novak, Cornou and Vasset, §3.3:** two potentials, as reported.
- **The centre and the edge:** 𝖳 is a differential operator in x, y and z, and 1/λμ is an average over rotations with a bounded weight. So both hold.
- **Any Λ:** the conformal map keeps the Weyl tensor's equations. On a region without holes each solution comes from a metric perturbation.

### 5. The credits

| Source | Result |
| --- | --- |
| 2312.07646 | Eq. 25, the finite-S_rel condition and the split are right. Change 5 |
| Toupin, 24629126 | Corollary 4, fixed volume, the quotation and the date are right. Change 5 |
| 2306.01837 | The quotation is exact. Assumption A4 covers conformal matter in a flat ball. Change 5 |
| 2601.07910, eq. 3.107 | Right: a maximum-entropy state built on the Bunch–Davies state, with gravitons and an observer |
| 2601.07915, §8.3 | Right: eq. 8.52 and its weight, footnote 53, eq. 8.48 for the proper time, and "linearized gravity is not a CFT" |
| 0905.2133 | Right, with the dominant energy condition |
| 1612.04374 | Both quotations exact |
| 2511.11203, 1904.00007 and 2501.08308 | The abstracts say what the paper says. I didn't read further |

### 6. The whole paper

I looked at all 17 pages of the PDF. Nothing overlaps, is cut off or has a broken reference. The only contradictions and stale statements I found are in changes 6 and 7. The abstract matches the theorems.

## What I didn't check

- Theorems 3 to 6 and Appendices B to D, and Steps 1, 2 and 4 to 6 of Theorem 1, beyond reading them. They haven't changed.
- Whether K is the vacuum's modular Hamiltonian. Theorem 2 assumes it.
- Credits that were already in version 2, and whether earlier work has been missed.

**Script:** [check-4-edge.py](check-4-edge.py) needs numpy and sympy, and takes about 4 seconds.
