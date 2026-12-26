# Proofs: finite networks and Lorentz symmetry

Status: written by the session's main agent on 26 December 2026. How each part was checked is in [README.md](README.md). No specialist has read it.

**Words used.** A *link* joins an event to a later one, along a light ray or slower, so it carries a non-zero vector x = (x0, **x**) with x0 >= |**x**|. Its *direction* is a point of the closed ball B: the inside is hyperbolic space (slower than light, each point is a frame), and the edge is the sphere of light rays. B is compact, and Lorentz transformations act on it continuously. *Valence* is the number of links leaving an event. *Rapidity* h means speed tanh h, in units of light speed.

## Theorem A. No finite spread of directions is nearly the same for everyone

Let nu be any probability measure on B, in 3+1 dimensions. For a unit vector u, let b be the boost of rapidity h along u. Averaged over u,

  TV(nu, b nu) >= tanh(h/2).

A spread of light rays that is even in every direction in one frame gives equality, so the constant can't be improved.

**Proof.** Put w = tanh(h/2) and x_u = **x**.u. Let A be the set of directions with x_u < w x0. Under b, x0 becomes x0 cosh h + x_u sinh h, and x_u becomes x_u cosh h + x0 sinh h. Since cosh h - w sinh h = 1 and w cosh h - sinh h = -w, the image of x lies in A exactly when x_u < -w x0. So

  nu(A) - (b nu)(A) = nu( -w x0 <= x_u < w x0 ),

and TV is at least this. Now average over u. For a fixed x with |**x**|/x0 = v <= 1, x_u/x0 = v c, where c is the cosine of a random angle. In three space dimensions c is uniform on [-1, 1] (Archimedes), so the chance that |v c| < w is min(1, w/v) >= w. Averaging over nu too gives the bound.

*Equality.* For an even spread of light rays the boosted density is (cosh h - c sinh h)^-2 times the original. That's increasing in c and equals 1 at c = w, so A is the best possible set, and nu(-w <= c < w) = w. ∎

**Other dimensions.** In 2+1 the same proof gives (2/pi) arcsin(tanh(h/2)). In 1+1, c = +1 or -1, so links at the speed of light give nothing. An even spread over rapidities from -R to R changes by only h/2R, which goes to zero as R grows. **So 1+1 dimensions really are different.**

**Scope.** Every observer must be judging the same links. If each observer has their own way of counting, as with particles in ordinary quantum theory, all of them can get the same finite answer. The quantum agent found this gap.

**A shorter proof of the exact version** needs only three observers: see [quantum/PROOF.md](quantum/PROOF.md), Theorem 1. It carries over to superpositions of networks. The session's main agent read it and tested its angle step at random, but it has had no fresh referee.

## Theorem B. Pick two (exact symmetry only)

Let G be an infinite connected network in which every event has at least one outgoing link and at most k links in all. A *step* follows a link either way, forwards or backwards in time. Let H be any group of symmetries of G that acts on link directions through Lorentz transformations: dir(g e) = rho(g) dir(e), with rho a homomorphism from H into the Lorentz group. Suppose the number |B(r)| of events within r steps of some event o grows slower than exponentially: |B(r)|^(1/r) tends to 1. Then in n+1 dimensions, n >= 2, rho(H) fixes a frame, or fixes a light-ray direction, or preserves a pair of them. In particular rho(H) isn't dense in the Lorentz group.

**Proof.** *Step 1, averaging.* For each whole number s, |B(r+s)|/|B(r)| comes as close to 1 as we like for some arbitrarily large r. Otherwise it would stay above some q > 1 from some r on, and growth would be exponential. So pick r_1 < r_2 < ... with |B(r_s + s)| <= (1 + 1/s)|B(r_s)|. Let nu_s be the even average of the directions of all links leaving events in B(r_s). It's a probability measure on the compact ball B, so a subsequence converges weakly to a probability measure nu.

*Step 2, invariance.* Take g in H, and let t be the number of steps from o to g o. Then g B(r) is the ball about g o, which lies inside B(r + t). It has the same number of events as B(r). So for s >= t, g B(r_s) and B(r_s) differ by at most 2|B(r_s)|/s events, hence by at most 2k|B(r_s)|/s links, out of at least |B(r_s)|. Now rho(g) nu_s is the average over links leaving g B(r_s). So nu_s and rho(g) nu_s differ by a multiple of k/s in total variation, and in the limit rho(g) nu = nu.

*Step 3, what fixes a measure.* If nu gives mass to the inside of B, restrict it there. It's a finite measure on hyperbolic space preserved by rho(H). Some closed ball K holds more than half its mass, so g K meets K for every g in rho(H). Then rho(H) has a bounded orbit, and it fixes the centre of the smallest ball holding that orbit. That's a preferred frame. Otherwise nu lives on the sphere of light rays. If some point has mass at least 1/2, there are at most two such points, and rho(H) preserves the set of them. If no point does, nu has a conformal barycentre: a unique point of hyperbolic space that moves with nu (Douady and Earle, 1986). rho(H) fixes it, which is again a preferred frame. ∎

**In 1+1** the conclusion is empty: there are only two light-ray directions and every boost fixes both.

**Steps must run both ways.** If steps only run forwards in time, the theorem is FALSE: the referee found a counterexample ([referee/REFEREE.md](referee/REFEREE.md), R2). The referee also says that k can be dropped by counting each event once instead of each link. Nobody has checked that version.

**What B doesn't need.** Events needn't all look alike, the network needn't be random, and no background spacetime is needed, only directions for links.

**Theorem B' (no symmetry assumed).** Steps 1 and 2 give every such network a large-scale spread of link directions nu. By Theorem A, nu changes by at least tanh(h/2) under an average boost of rapidity h. Making k larger doesn't help. Nor does coarse-graining into finite blocks, because the result is another network of the same kind.

**Theorem B'' (finite density).** Suppose instead that a random network sits in Minkowski space, with statistics unchanged by translations and a finite average number of links per unit volume. Let L(S) be the average number per unit volume with direction in S. If the statistics were Lorentz invariant, L would be too, and L/L(B) would contradict Theorem A. So L(B) is 0 or infinite.

## Theorem C. The price

Let L be a measure of total mass N on hyperbolic space in 3+1 dimensions. If L(ball of radius d about x) >= c for every x within h of a base point, then N >= c (sinh 2h - 2h)/(sinh 2d - 2d).

**Proof.** Integrate L(ball(x, d)) over x in the ball of radius h. It's at least c Vol(h). Swapping the order, each unit of mass is counted at most Vol(d) times, so it's at most N Vol(d). And Vol(r) = pi (sinh 2r - 2r). ∎

For d of about 1 or more, the blind agent's bound is better: N >= 2c/(1 - sqrt(1 - sinh^2 d/sinh^2 h)), for h > d ([blind/PROOF.md](blind/PROOF.md), Q4). At d = 1 and h = 4 it gives 2,156c instead of 911c.

An even spread of mass over the ball of radius h + d has the property, with N larger only by a factor Vol(h+d)/Vol(h), which tends to exp(2d).

## What this doesn't show

- It's about the network's own links. It doesn't show that anything made of matter would notice.
- A network can hide its frame from slow observers by having many links at extreme speeds. Theorem C says how many. Theorem A then sees the difference only in those extreme links.
- **It doesn't rule out relativity at large scales.** An agent trying to break these claims built a network with finite average valence and close to four-dimensional growth, whose longest paths tend to exact Minkowski proper time in every direction ([grids/PROOFS.md](grids/PROOFS.md), section 5). It adds ever sparser bundles of worldlines at ever more speeds. The links near each event still pick a frame, as Theorem A says. A fresh referee rebuilt it, and it stands with the fixes listed there.
- Theorem B is about exact symmetry of the network. Large-scale symmetry that no exact symmetry causes isn't covered.
- A network with infinitely many links per event, or whose neighbourhoods grow exponentially, isn't covered.
