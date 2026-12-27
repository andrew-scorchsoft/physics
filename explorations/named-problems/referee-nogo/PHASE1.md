# Phase 1: attempts to refute, written before opening PROOF.md

1. **Constant U = c.** Then D_z phi(x) = phi(0,z) phi(z,x) exactly, and D^n phi is zero unless the added
   points form a chain. The chaos expansion gives an exact renewal equation S = W^2 + W^2 * S, with
   W = E phi and S = E phi^2. In 2D with c = -k, W = -k J_0(2 sqrt(kV)). The integral of W^2 over a slab
   of proper time is infinite, because the hyperboloid has infinite volume. So S grows for every k > 0.
   No refutation: this is probably the mechanism of the proof, and it gives an exact numerical test.
2. **Pairs where U and its inverse are both harmless.** I need (1-U)^{-1} = 1+K with K bounded.
   K = k*C (constant) forces U = chain sum, which is unbounded, so (H) fails. K supported on finite interval types is never
   nilpotent: the interval P + z + P has exactly one splitting. No counterexample found.
3. **Averaged g vanishing on a large set.** g(V) = e^{-V} sum u_n V^n/n! with u_n bounded is entire in V,
   so it has isolated zeros unless every u_n = 0, which (N) excludes.
4. **Vertex cancellation.** Adding z gives "paths through z" plus "paths that jump over z, with U changed".
   These could cancel. If they cancelled for all z, E phi would not depend on density, so
   E phi = const and g = k J_0-like (2D): u_n = k L_n(k), which decays like n^{-1/4}. (H) excludes this, so the
   exponential decay in (H) does real work. The proof must show that the "jump over" term is
   negligible or not identically cancelling. Watch this, above all for claim B, where the two terms have the same
   order in eps at spacing ~ l_k. There the escape has to be large relative boosts.
5. **Rare events.** E phi^2 can grow while phi at a typical element does not. A' "infinitely many elements at
   proper time in [T,T+1]" can be had from any positive probability, however tiny, because the shell has infinite
   volume. So A and A' don't show that a typical element, or a fixed observer's worldline, sees growth. A real limit on
   the one-line summary, not a refutation.
6. **Small T in A'.** Needs P(phi^2 > C') > 0 in each low shell. OK: a smallest order type P with U(P) != 0
   gives phi = U(P) != 0 with positive probability.
7. **C.** Number of y between the start time and x is polynomial in the coordinate time of x, not in proper time. Watch
   the wording for boosted x.
8. **D.** 2D: U = const = ab. 4D: U = ab*1(link). Both fit (H) if m != 0. For m = 0 the field is not a recursion.
   Needs E phi over sprinklings.

State before reading: I expect A to be true, B plausible (scaling eps a^2 G^2 with density 1/eps gives
sigma^2 = 4 pi a^2 eps int tau G^2, rms rate sigma/2, matching the claim), C and D true.
