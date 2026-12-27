# Draft: a relativistic web of points has no finite vacuum of its own

**27 December 2026. DRAFT, written by the session's main agent. Nobody has checked it. Treat it as a CONJECTURE until a fresh referee has.**

> **Replaced by [the referee's version](referee/PROOF.md).** The claim held, but step 3 below needed three repairs. Two sentences here went too far: that smearing can't rescue the field isn't proved, and the result does hold in two dimensions for the usual rules. Kept as it was, for the record.

## Setting

- Spacetime is flat, with D >= 3 dimensions. ω is a Poisson sprinkling of density ρ. Everything below uses only that its law is invariant and mixing under boosts.
- **The rule.** For each ω there's a real, antisymmetric Δ(x,y) on pairs of points of ω, and [φ_x, φ_y] = iΔ(x,y). It's zero for spacelike pairs. It's **covariant**: move the whole picture by a Poincaré transformation and Δ moves with it. Rules built from the causal order alone are like this (links, chains, layers).
- **It does something.** Let g(τ) be the average of Δ(0,y) over ω, given that 0 and y are both points, with y at proper time τ after 0. Assume g isn't zero for almost every τ.
- **The state.** For each ω there's a two-point function W(x,y): positive, with W(x,y) - W(y,x) = iΔ(x,y). It's covariant too, and depends measurably on ω. So the web alone fixes the vacuum, and nothing else picks a frame.

**Claim.** W(x,x) can't be finite. Any finite vacuum has to use something besides the web, such as a preferred frame or the shape of a region.

## Argument

**1. The mean square is the same number at every point.** Put a point at 0. W(0,0) doesn't change under Lorentz transformations of ω about 0. These act on the sprinkling as a mixing, and so ergodic, group: a large boost moves nearly all of any bounded set off itself. So W(0,0) is almost surely a constant, w. Suppose that w is finite.

**2. Spacelike correlations aren't random either.** Take two points y, y' a spacelike distance L apart. The transformations that fix both form SO(1,D-2), which isn't compact when D >= 3. W(y,y') is unchanged by them, so it's almost surely a number, F(L), with |F| <= w. By Mecke's formula this holds at once for all such pairs in ω, also when a third point is present.

**3. Two averages that can't be told apart.** Put points at 0 and 0', spacelike to each other. Let A be a weighted average of φ_y over points y in a thin shell of proper time after 0, where g has one sign. Take the weight so that the rapidity r is spread evenly over [0, M] and the direction is uniform. Let B be the same kind of average around 0', keeping only points spacelike to 0. As M grows:

- each point's weight goes to zero, so the terms with y = y' go to zero
- almost all pairs, within A, within B and between them, are spacelike, with log L spread over a range of order M. Moving from "within A" to "between A and B" shifts log L by order 1, or less. So the three averages of F(L) have the same limit, for any bounded F.

So the mean square of A - B goes to zero.

**4. But φ_0 can tell them apart.** φ_0 commutes with B. Its commutator with A averages to i × (the mean of g over the shell), which doesn't go to zero, because the shell looks the same at every boost. Uncertainty says

    |average of Δ(0, A - B)|² <= 4 w × (mean square of A - B).

The left side stays put and the right side goes to zero. So w can't be finite.

## Why ordinary fields escape

In smooth space φ(0) already has an infinite mean square, and only smeared fields make sense. That's Wizimirski's old theorem (see [the search](../points-glow/PRIOR-WORK.md) and [math-ph/0602036](https://arxiv.org/abs/math-ph/0602036)). On a web, a single point *is* the smallest region, and smearing can't rescue it.

## What it doesn't cover

- Two dimensions, where step 2 fails.
- Finite regions, and expanding or curved spacetimes.
- A quantum sum over webs. Here one web is fixed at a time.
- Fermions.
- It doesn't say that W(x,x) grows for the Sorkin–Johnston state on bigger and bigger diamonds. It says that if W(x,x) stays finite, the limit must remember the shapes used, or pick a frame.
