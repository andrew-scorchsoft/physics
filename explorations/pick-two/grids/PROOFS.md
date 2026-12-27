# Proofs for the grids report

Written by one agent, 26 December 2026. No referee has checked them. "Causal" means time-like or light-like, future-pointing and non-zero.

## 1. Events in M_n and events per region

Grids form a tree with N = (3·5^n − 1)/2 nodes. Events are identified only along tree links, and no two points of one grid are ever identified. So the grids holding one event form a connected subtree, and that subtree has one more grid than it has tree links. Each grid has 1/2 a point per unit 4-volume (boosts keep volume). A point is shared with the neighbour in direction (i, s) exactly when t + s·x_i ≡ 0 mod 4. This is one point in four, because t + s·x_i mod 4 maps the grid onto Z/4. Counting grids minus tree links:

events per unit volume = N/2 − (N−1)/8 = (3N + 1)/8.

Links are never shared between grids (along a link t + s·x_i changes by 0, 1 or 2, so both ends are shared only when it changes by 0, and then the step is two links long on the other grid). So the links out per event, averaged over M_n, are 7N/2 ÷ (3N+1)/8 = 28N/(3N+1) < 28/3.

## 2. A typical event of M_∞ has no finite expected valence

Take a path of grids from the root with directions d_1…d_k. Let L be the points of the last grid that are shared all the way back to the root. It is a lattice. Say the last direction is along axis x, with u = t + s·x the combination that must be 0 mod 4 to carry straight on.

Claim: L always holds (e) a point with u ≡ 2 mod 4, and (f) a point with t ≡ x and y ≡ z ≡ t+1 mod 2.

- *Consequence.* On L, u is always even, so by (e) exactly half of L carries straight on. By (f), t ± y and t ± z take odd values on L, so they map L onto Z/4, and exactly a quarter of L turns in each of four ways.
- *Start.* In direction x from the root, t + s·x is odd at the point (1,1,0,0), so use that point as f in the "turn" step below.
- *Turn, say to y.* Let U = t + s'·y, odd at f. The point 4f has U ≡ 4 mod 8, so it's shared. On the new grid its new U' = U/2 ≡ 2 mod 4, which gives (e). There t' = U/4 + (t − s'y) is odd and y' ≡ t', while x and z stay ≡ 0 mod 4. That gives (f).
- *Straight on.* The point 2e has u ≡ 4 mod 8, so it's shared. Its new u' ≡ 2 mod 4, which gives (e). Its t' = u/4 + (t − s·x) is odd (t − s·x is even at 2e), x' ≡ t', and y, z are even. That gives (f).

So the expected number of depth-k grids holding a random root event is (6/4)·(1/2 + 4·1/4)^(k−1) = (3/2)^k. The sum diverges.

*Moving the grids doesn't help.* Suppose each pair shares a shifted copy of the sublattice instead. On a path that turns at every step, each map above is still onto Z/4, so each shift is met by exactly a quarter. There are 6·4^(k−1) such paths, each holding a share 4^−k, so each depth adds at least 3/2. In M_n some event is on at least 1 + 3n/2 grids. No choice of shared points gives M_∞ bounded valence.

## 3. Steps

From any point of a grid, one light-like link (forwards or backwards) reaches a point shared with any chosen neighbour: residue 2 use x+, residue 1 or 3 use a y link. At most two more links reach a point on that grid only. Such points on different grids are different events. So in M_n, with r ≤ n+2, there are at least (3·5^(r−2) − 1)/2 events within r steps of a root event. For fixed n and r → ∞, the links have bounded length in the root frame and the density is finite, so the count grows no faster than r^4.

O is on every grid. Its valence in M_n is 14N, and it is infinite in M_∞. So in M_∞ the ball around any event is infinite once it goes one step past O.

## 4. Claim B, exact version

**Theorem.** Let G be a connected network, each event having finitely many links, with events placed in R^(d,1) so that every link is causal. Let Γ be a group of symmetries of G acting as Poincaré maps on the places. If the Lorentz parts of Γ fix no point of hyperbolic space H^d, no light-ray direction, and no pair of light-ray directions, then the number of events within r steps grows exponentially.

*Proof.* By the standard ping-pong argument (KNOWN), the Lorentz parts contain a free group on two generators whose non-trivial elements are all loxodromic (boost-like). Lift it to a free subgroup S of Γ. A loxodromic map fixes no causal vector: a fixed time-like vector makes it elliptic, and it rescales its null eigenvectors. If g ≠ 1 in S fixed an event, it would permute that event's finitely many links, so some power would fix a link and its causal vector. That's impossible, so S acts freely on events. Let D be the furthest either generator moves a chosen event, in steps. Then at least 3^r events lie within D·r steps. ∎

**Why "pair" is needed.** Let g be a boost along x and R the half-turn about z. Place events at g^n(0,0,0,1) and g^n(0,0,0,C), with links from g^n(0,0,0,1) to g^m(0,0,0,C) for |m−n| ≤ 1 and C large. This is a connected network with finite valence and linear growth. Its symmetries g and R fix no frame and no light-ray direction. They swap a pair.

**Corollary (regions).** If Γ also contains four independent translations, some bounded region holds infinitely many events. *Proof.* Take an event e and carry each s·e, s in S, back to one cell by a translation t_s. If t_s·s·e = t_s'·s'·e with s ≠ s', then a map with loxodromic Lorentz part s'^−1·s fixes e, which was ruled out. ∎

**Without translations it fails.** Let Λ be the group in `poincare.py`. Take events g·(0,0,0,1) and g·(0,0,0,4), with links g(0,0,0,1) → gs(0,0,0,4) for s = 1 or a generator. The generators move (0,0,0,1) by at most arcosh 2, and 4 > e^(arcosh 2) = 3.73, so the links are time-like. All events are integer points, so every bounded region holds finitely many. Valence is finite and the network is connected.

## 5. Large-scale distances escape Claim B

**Fixes from the referee, 26 December 2026** ([report](../referee/REFEREE.md), R4). Read the construction below with these added:
1. Boarding and leaving links must last proper time 2 or more. Without that the upper bound can fail.
2. Light-like links count zero.
3. The stretch saved for landing runs along F's rest direction.
4. "Every direction" means each fixed direction. It's even over all speeds below a fixed limit, but not over all speeds. At any finite scale, fast enough observers see F's frame.

Sparse fast lanes are a known trick for ordinary distances: Häggström and Meester (1995), Pach, Pollack and Spencer (1990), and Burago and Ivanov (2015), as described in arXiv:2110.00055 and arXiv:2507.23105.

**Network H.** Start with one frame-grid F. List 4-velocities u_1, u_2, … dense in H^3, with Lorentz factors γ_j. Choose R_j growing, with R_j ≥ 2^j and R_j ≥ exp(γ_(j+1)). For each j add straight worldlines x = l_j(k + (½,½,½)) + v_j·t, for k in Z^3 and l_j = 100·R_j, ticking every proper time 2. Link each tick from a nearby F point in its past and to a nearby F point in its future.

- *Finite valence.* Bundle j misses the ball of radius R_j about the origin, so any bounded region meets finitely many worldlines. Ticks per unit volume are at most Σ l_j^−3, so mean valence is finite too.
- *Polynomial growth.* Inside radius X only bundles with R_j ≤ X occur, so (beyond the first) γ_j ≤ log X and a step has length O(log X). After r steps, X = O(r log r). That ball holds O(X^4)·(1 + Σ l_j^−3) + O(X log X) events. So growth is O(r^4 log^4 r).
- *Distances.* Let Q, U be F points with U − Q = T·u, for u in a compact set K. Then the largest number of time-like links on a forward path, times 2, is at most T by the reverse triangle inequality. For any ε it's at least (1−ε)T − C, with C depending on K and ε only. Pick four listed velocities within ε' of u with u in the interior of their cone, so T·u = Σ a_i u_i with Σ a_i ≥ T/cosh ε'. Ride each bundle for proper time about a_i. Boarding from F takes bounded time, because at time s ≈ 10·l_j + 10 later some worldline of the bundle passes within reach. Save a fixed final stretch in F to land on U. ∎

So distances in H tend to exactly Minkowski proper time in every direction. The spread of links still picks F's frame, as Claim A says it must.

## 6. Claim A

The map from a frame to the isotropic spread of light directions in that frame commutes with Lorentz maps, and such maps can't raise total variation. So time-like links reduce to light directions. Total variation is convex, so averaging the spread over rotations can only lower the average over boost directions. What's left is the isotropic spread, where the change is max over μ of (μ' − μ)/2 with μ' = (μ + tanh h)/(1 + μ tanh h), which is tanh(h/2). In 2+1 dimensions the same argument gives (2/π)·arcsin(tanh(h/2)).
