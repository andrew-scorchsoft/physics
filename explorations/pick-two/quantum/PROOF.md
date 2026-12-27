# Proofs: quantum networks, the ruliad and Lorentz symmetry

Status: written on 26 December 2026 by the agent on the quantum angle. Nobody else has checked these proofs. Numbers come from `escapes.py`, `frames_network.py` and `lattice_waves.py`.

**Words.** Links, directions and the closed ball B are as in [../PROOF.md](../PROOF.md). A link is a non-zero vector x = (x0, **x**) with x0 >= |**x**|. An observer u, in units with c = 1, says the link lasts t_u(x) = u.x. I write w = tanh(h/2) for the bound at rapidity h.

## 1. Three observers are enough

**Theorem 1 (PROVED).** Let o be an observer at rest. Let b1, b2, b3 move at the same speed, above 0.8c, at 120 degrees to each other in a plane. For any link x, at most one of the three has t_b(x) <= t_o(x).

*Proof.* Write **x** = v x0 **n** with v <= 1, and let c_i be the cosine between **n** and the motion of b_i. Then t_b <= t_o says cosh h - v c_i sinh h <= 1, so v c_i >= w. At 0.8c, h = ln 3 and w = 1/2. Above that speed c_i > 1/2, so **n** is within 60 degrees of b_i, strictly. Two motions 120 degrees apart can't both manage that. ∎

**Corollary (PROVED).** In 2+1 dimensions or more, a Lorentz-invariant average can't give a finite, non-zero number of links per event.

*Proof.* Let v be the average number of links, and T_i the links with t_bi <= t_o. A half turn in the frame midway between o and b_i swaps the two observers, and it's in the connected Lorentz group. So "no longer for b_i" and "no longer for o" have equal averages. Together they cover every link, so each is at least v/2. By Theorem 1 the three T_i don't overlap, so 3v/2 <= v. A finite v must be 0. ∎

The proof uses no measure theory and no continuity. It fails in 1+1 because there's no third direction.

## 2. Superpositions, mixtures and states that can't be normalised

**Setting Q.** Lorentz transformations act by symmetries a_g on an algebra of observables. For each set S of directions there's a positive observable N(S), "links per event with direction in S". It adds up over disjoint sets, and a_g N(S) = N(gS). A state is any positive linear rule W giving averages, with W(1) = 1. It needn't come from a wave function. Let v = W(N(B)).

**Theorem 2 (PROVED).** If v is finite, then for every h and every e > 0 there's a boost of rapidity h and a set A of directions for which the average of N(A) changes by at least v(w - e). So W is Lorentz invariant only if v = 0.

*Proof.* For a unit vector u, let D_u be the slab of directions with -w x0 <= **x**.u < w x0. The proof of Theorem A in ../PROOF.md writes D_u as the difference of a set A_u and its boosted copy. So W(N(D_u)) is the change in the average of N(A_u). Pick M vectors u spread evenly over the sphere. A link of speed v' lies in a fraction min(1, w/v') >= w of all slabs, and for large M in at least a fraction w - e of the chosen ones, whatever its direction. The M slabs cut B into finitely many pieces, so adding up over pieces gives the operator inequality

  (1/M) sum of N(D_u) >= (w - e) N(B).

Apply W. Some u does at least as well as the average. ∎

This covers superpositions of any number of networks, mixtures, and "states" with no wave function. What it needs is (i) positive counts, (ii) a single observable N(S) that all observers share, (iii) finite v. **Every escape below drops one of these.**

**Mean-link version (PROVED).** If the mean link vector, summed over an event's links, is finite and v > 0, it's a non-zero vector on or inside the light cone. An invariant state would need it to be the same after every boost, which is impossible.

**Discrete spectra don't help (PROVED).** Take independent links whose directions carry the usual quantum representation. N(S) then has values 0, 1, 2, ... in every frame. Theorem 2 still applies. Rotations are different because the rotation group is compact, so averaging over it gives a proper invariant state.

**Theorem 3 (PROVED): nearly invariant states are nearly always empty.** Suppose the N(S) commute with each other and the state is a wave function psi. Let m2 be the average of N(B)^2, and F the overlap |<psi|boosted psi>|. Averaged over boosts of rapidity h,

  F <= 1 - v^2 w^2 / (8 m2).

*Proof.* Choose phases so the overlap is positive. Then the change in the average of N(A) is Re<psi' - psi | N(A) | psi' + psi>, at most |psi' - psi| (|N(A)psi| + |N(A)psi'|). Commuting counts give N(A)^2 <= N(B)^2, and N(B) is unchanged by boosts, so this is at most 2 sqrt(m2) sqrt(2 - 2F). By Theorem 2's inequality, averaged over the sphere, v w <= 2 sqrt(m2) avg sqrt(2 - 2F) <= 2 sqrt(m2) sqrt(2 - 2 avg F). ∎

**So the network is nearly always empty (PROVED).** Let p be the chance that there's at least one link. The counts commute, so M(S) = N(S)/N(B) (and 0 when there are no links) is also a covariant positive count, with average total p and average square p. The theorem then gives avg F <= 1 - p w^2/8. Overlap close to 1 forces p close to 0. A mean of one link per event then has to come from rare branches with a huge number of links.

**Dirac's state (KNOWN pieces, PROVED here).** Dirac (Nature 168, 906, 1951) proposed a wave function that makes all velocities of an aether equally likely. Two later papers (arXiv:0708.0929, section on aether; arXiv:1110.3753) report that it can't be normalised but "can be approached indefinitely close". For a normalised wave function over velocities in 3+1, the average overlap with its copy boosted by h is at most h/sinh h. *Proof.* Overlap is at most the Bhattacharyya overlap of the two probability spreads. That's jointly concave, so averaging over rotations can only raise it. For a rotation-symmetric function it's a mixture of the spherical functions sin(kh)/(k sinh h), all at most h/sinh h, by the Plancherel theorem for hyperbolic space. ∎ At h = 1 that's 0.851. The best cut-off states at R = 30 gave 0.849. In 1+1 the overlap does tend to 1. So the approach is only local, near a fixed velocity, and the probability runs off to the speed of light.

## 3. What each escape drops

**(a) Negative or complex weights: no escape if they add up.** Let n be a complex measure on B with finite total size |n|(B). Averaged over boosts, half the size of (boosted n - n) is at least w|n|(B). *Proof.* |gn - n| >= | |gn| - |n| | set by set, and |gn| = g|n|. Apply Theorem A to |n|. ∎ PROVED. A sum over networks with complex amplitudes escapes only if the sizes don't add up to a finite number, or if no such measure exists.

**(b) Indefinite metrics: no escape with finite-dimensional tensors.** Let n be a finite measure on B with values in a finite-dimensional space where the Lorentz group acts, unitarily or not, and n(gS) = g n(S), in 3+1 dimensions. Then n = 0. PROVED:
- *Slower than light.* n has a smooth density f against hyperbolic volume, and f at the rest frame is a rotation-invariant vector c. A half turn swaps the boost weights l and -l and keeps c, so c has a part with l >= 0. So |f| doesn't shrink as rapidity grows, and hyperbolic volume is infinite.
- *Light rays.* n has a density F on the sphere. At the ray along **n**, a boost by t along **n** shrinks area by exp(-2t), so F must have boost weight -2. The null rotations fixing the ray also fix F, so F is a highest-weight vector, whose weight is at least 0. Contradiction. ∎

**(c) No normalisable state: v is infinite.** Theorem 2 shows a cut-off can't be removed smoothly. This is how the causal set works: v is infinite.

**(d) No shared record: a real escape.** Rovelli and Speziale (gr-qc/0205108) give each observer their own operator, with the same spectrum, that doesn't commute with the other's. They say the mean can contract, that "the theory as a whole is not Lorentz invariant", and that local invariance is a hypothesis about nearly flat states. They don't claim an invariant state with finite valence. Drop (ii) and one is easy: any positive local observable has the same finite, non-zero average in the ordinary quantum vacuum for every inertial observer's copy of it. (That's the standard fact that no such observable has zero vacuum average.) So **Claim A is false for "each observer's own count". It's true for "directions of the same links".**

How much must be dropped? Take one link, and let E_i be the yes/no question "no longer for b_i than for o". Theorem 1 makes them pairwise exclusive.
- If they're sharp (projections), pairwise exclusive means orthogonal, so the three probabilities add to at most 1. Invariance needs at least 3/2. **No escape, even without assuming a joint record.** PROVED. Orthogonality of exclusive sharp questions is known as Specker's principle.
- If they're only unsharp, E_i + E_j <= 1 allows a total of 3/2, just enough. An example is E_i = 1/2, a coin toss that ignores the link. PROVED.

So a quantum escape must make "did this link last longer for you or for me?" blurred, or meaningless.

**(e) Relational descriptions: the frame returns as a relative velocity.** If boosts are pure gauge, no absolute direction is observable, and a finite network breaks nothing by itself. Now add two observers. "Links with direction S as seen by observer i" is unchanged by an overall boost, so it survives. If observer 2's direction of motion is random and independent of the rest, as seen by observer 1, then the two expected spreads differ on average by at least v w, by Theorem A. PROVED. This drops nothing. It changes what's being claimed.

**(f) Deformed boosts.** Quantum cellular automata can keep a nonlinear version of the Lorentz group (arXiv:1310.6760, 1503.01017, abstracts read). This drops the assumption that boosts act on link vectors in the ordinary linear way.

## 4. A finite number of states per event

**Theorem 4 (PROVED).** Suppose an event has a finite-dimensional state space, and boosts about it act on that space, even just up to phase. Then they act trivially, and no direction can be recorded there: N(S) = 0 for every S, in 2+1 dimensions or more.

*Proof.* Let A be the matrix for a null rotation in the adjoint representation, which is unitary. In the double cover of the Lorentz group, a null rotation is conjugate to its own m-th power for every m >= 1. So the finite set of eigenvalues of A is unchanged by z -> z^m. An eigenvalue that isn't a root of unity would have infinitely many different powers, so all are roots of unity. Taking m to be a common multiple of their orders gives {1}. So A = 1. Null rotations generate the group, so everything acts trivially. Then N(S) = N(gS) as matrices, and the corollary of Theorem 1, applied in every state, gives N(B) = 0. ∎

That the Lorentz group has no non-trivial finite-dimensional unitary representation is KNOWN. The proof above doesn't assume continuity.

**Compared with T17-46.** That idea says baryon minus lepton number acting site by site has no anomaly. Here the situation is stricter, because boosts can't act event by event at all. Both leave the same way out: the symmetry moves things between sites, or appears only at large scale. In field theory a finite number of spin labels is fine, because boosts also move the event or momentum. In 1+1, Arrighi, Facchini and Forets (arXiv:1404.4499) have finite cells with an exact discrete Lorentz symmetry, but it changes the circuit.

## 5. The ruliad

**(a) A sum of finite rules that's exactly invariant (PROVED).** Scatter events at random with density rho. Rule k links each event to every later one within proper time T and rapidity k of a chosen frame.
- Each rule has finite valence, rho (T^4/4) pi (sinh 2k - 2k). Each changes by at least tanh(h/2) under an average boost.
- The union of all rules links each event to all later ones within proper time T. No frame is left, so it's exactly invariant. The price is infinite valence.
- **The symmetry isn't approached.** The change under a boost tends to tanh(h/2) as k grows, not to 0. *Proof.* A link at depth s below the cut-off has density 2 exp(-2s), and moves outwards by d = ln(cosh h + c sinh h). The part pushed out is the average of 1 - exp(-2d) over d > 0. That's the light-ray integral, which equals tanh(h/2). ∎ At h = 1 it's 0.4625 at k = 5 and 0.4621 at k = 20 and k = 100. In 1+1 it's h/2k, which does tend to 0.
- An observer who only sees links within rapidity d of their own motion finds exact symmetry at any speed up to rapidity k - d. So a finite rule can hide its frame from bounded experiments, at the price in Claim C.

**(b) Weights (PROVED).** Give rule k a weight. If the weighted valence is finite, Theorem 2 applies and the sum isn't invariant. In general, weights that add up to 1 can't be unchanged by a group that carries some weighted rule to infinitely many others. Weights by program length are of this kind.

**(c) "All rules at once" has every symmetry, so it explains none (PROVED).** If a collection contains the relabelled copy of each of its rules under a group, the whole collection is unchanged by that group. That's as true for Newton's boosts, or rotations in four dimensions, as for Lorentz boosts with rational entries. So the symmetry of the whole ruliad is no evidence for relativity. An embedded observer sees one place in it, and there Theorem A applies again.

**(d) Finite valence with exact symmetry (PROVED).** This is an explicit example for the third pair in Claim B. A node is an event a carrying a frame L. It has four links, to (a + L e0, L s), where s is nothing, a quarter turn about z or x, or a boost to 0.6c, and e0 is one tick of time. Let G be the group generated by these moves.
- *Valence* is 4 out and 4 in. The network is connected, because the moves generate G.
- *Symmetry.* G acts on the left, carries links to links, and takes any node to any other.
- *G is dense.* Two boosts to 0.6c at right angles leave a turn with cosine 40/41. It's rational and not 0, 1/2 or 1 in size, so by Niven's theorem the turn never repeats. Its closure is all turns about one axis, and the quarter turns give the other axes. The closure of G's Lorentz part so contains all rotations and a boost, hence every Lorentz transformation. Its translations form a group V carried to itself by the Lorentz part. If V's closure were discrete, the connected Lorentz group would have to fix each of its vectors, which is impossible. So the closure contains a line, and then, since Lorentz transformations mix all directions, all of spacetime.
- *Causal order.* Each link takes proper time 1, so n links span proper time at least n. There are no loops, and finitely many events lie between any two.
- *The price.* Every region of spacetime holds infinitely many events, and growth must be exponential by Theorem B. Exact counting gives a ratio near 2.9 per step up to step 10. Every node still has a frame. What's symmetric is the whole, and no fair average over it exists.

## 6. When the frame can't be seen

**Positive weights can't give a wave equation (PROVED).** If finite positive weights satisfy sum w x^m x^n = C times the Minkowski metric, then every x is 0. *Proof.* The time part gives C >= 0 and the space part gives -C >= 0. ∎ So a wave equation needs weights of both signs, and then links' directions no longer control the answer.

**Signed weights can (KNOWN).** With 2m + 1 points a second difference is right up to relative order (ka)^(2m). Our check at ka = 0.3 gives errors from 7.5e-3 (m = 1) to 3.5e-10 (m = 5). Exact invariance is still impossible for a finite sum, by 3(a).

**Free massless field (KNOWN).** On a cubic lattice of spacing a and time step a_t,

  speed = 1 - (k^2/8)(a^2 sum n_i^4 - a_t^2) + ...

where n is the direction of travel. Sum n_i^4 runs from 1/3 to 1, so the frame shows as speed changing with direction. Direct evaluation agrees.
- With a equal to the Planck length and 10 TeV light, the change is at most 8e-32.
- LHAASO (arXiv:2402.06009) finds a quadratic energy scale above 6.9e11 GeV. With a speed change of (3/2)(E/E_QG)^2, and a_t ignored, that means a < 1e-27 m, or 6e7 Planck lengths. **So this experiment can't see Claim A's frame in a free field.** Other models differ. Mlodinow and Brun (arXiv:2506.20136) report 5.8e-36 m for a quantum automaton.

**With interactions (KNOWN, not checked here).** Collins and co-authors (gr-qc/0403053) argue that loops turn a Planck-scale frame into effects of order g^2/(6 pi^2), around a percent, unless parameters are finely tuned. That's where a network's frame would matter.
