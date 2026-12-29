# Counterexample report: dark gravity that isn't the graviton law

**28 December 2026. AI work (Claude). No specialist has checked it, and no second agent has refereed it.**

## Verdict

**As worded, the core claim is FALSE if "same average" means the pulls and drags (readings C and D).** Darkness doesn't fix noise that needs two particles to be present. The law is

> **L(ρ) = L_graviton(ρ) - (λ/2) ∫ d⁴x [V_x, [V_x, ρ]], V_x = S_1(x) S_2(x)**

S_i(x) is the part of a scalar density of species i that only scatters particles already there. It never makes or absorbs any. λ ≥ 0 is a new constant, set to be of order G. In words: *when a particle of species 1 meets one of species 2, both get a random jolt whose average is zero.*

**If "same average" means every one-species observable (reading B), the claim holds, but darkness does none of the work.** Reading B already contains each species' own noise.

| Reading | Is L the graviton law? | Label |
| --- | --- | --- |
| A, every observable | Yes, but it's empty: L* is given | trivial |
| B, every one-species observable | Yes. Darkness isn't needed | PROVED for free bosons, else given (U) in section 2 |
| C, pulls and drags | **No.** The law above | PROVED at first order, for free massive matter |
| D, slow matter only | **No.** Same law. Average positions and momenta are *exactly* unchanged for slow matter | PROVED, slow limit |

**How good is the counterexample?** It's legal under the definitions in [QUESTION.md](../QUESTION.md), but it's cheap. It adds an unrelated dark process on top of gravity. Its causality comes at a price, and that's the interesting part:

- *Law 1, the one above:* causal only because it reads matter's **incoming** state, infinitely long ago. It ignores anything an experimenter does later.
- *Law 2 (section 4):* does react to what experimenters do. One event is shown to be exactly dark and causal. **That the sum over all events stays finite when somebody interferes is a CONJECTURE.**

**A narrower claim survives.** If kicks are built from local fields *at single points*, with any memory, darkness does force the joint noise to be that of a quantum field in its vacuum. Such joint kicks then always change the drag, so strict C excludes them (section 5, PROVED for the case there).

**Does it meet the bar?** No. It kills a wording and shows which extra assumption the claim needs.

## 1. Assumptions

Those of QUESTION.md. Matter is two free massive scalars, masses m_1 and m_2. "Dark" is about the total map L, with nobody interfering. Measure dμ(p) = d³p/((2π)³ 2E).

Reading C is used in this sense: L has the graviton law's pull and drag terms, and anything extra is noise with zero average. An extra term -(λ/2)[V,[V,ρ]] with V Hermitian is exactly a random energy term ξV, with <ξ> = 0.

## 2. Reading B leaves no freedom

For A, B on species 1, let Γ(A,B) = L*(A†B) - L*(A†)B - A†L*(B) + A†L*(1)B = Σ_a [V_a,A]†[V_a,B].

**Assumption (U).** The operators 1, T_i(c) are independent, and no non-constant combination of the T_i(c) is bounded. *True for free bosons:* the average of a normal-ordered quadratic in a coherent state α is a quadratic q(α). If it isn't zero somewhere, scaling α makes it as large as we like.

**Proposition 1 (PROVED given U, with the usual domain assumptions for unbounded T).** If L* = L*_graviton on every operator of species 1 alone and of species 2 alone, then L = L_graviton.

*Proof.* Write the graviton law's kicks as V'_c = T_1(c) + T_2(c). The label c is a lightlike future momentum plus a polarisation.

1. *An isometry.* Γ agrees, so [V'_c, A]ψ → [V_a, A]ψ keeps all inner products. It defines an isometry W. From [V,BA] = B[V,A] + [V,B]A, W commutes with every B on species 1. So W has entries W_ac in species 2 alone.
2. *First form.* [V_a - Σ_c W_ac T_1(c), A] = 0 for every A on species 1. So V_a = Σ_c W_ac T_1(c) + S_a, with S_a on species 2.
3. *Mirror form.* V_a = Σ_c X_ac T_2(c) + R_a, with X_ac and R_a on species 1.
4. *Compare.* Pick out the coefficient of T_1(c). Each W_ac is a combination of 1 and the T_2(c'). W is an isometry, so its entries are bounded. By (U) they are numbers. The same goes for X.
5. So V_a = Σ_c [w_ac T_1(c) + x_ac T_2(c)] + number. **No joint kicks.** Only future lightlike c appear.
6. *Cross noise.* Let m = w†x, and let h be the coupling in the direct force T_1(c)†T_2(c'). In L* on species 1 the two appear as h - im/2, and on species 2 as the conjugate of h + im/2. Both laws are given, so m and h are fixed. What's left of H commutes with both species, so it's a number. ∎

- **Your lead 1 is right**, and darkness is never used. The graviton law's kicks have only future c, so darkness comes free with "same average".
- **(U) is needed.** For two two-level sources, V = cos t (Z_1 + Z_2) + i sin t Z_1Z_2, plus a one-species energy term, has *exactly* the same one-species averages as Z_1 + Z_2. It is a joint kick. The mismatch is 2 × 10⁻¹⁵ (`reading_b.py`). With three or more levels in the source, one kick has no such freedom.

## 3. Law 1

**Definition.** S_i(x) = ∫∫ dμ(q) dμ(p) F((q-p)²) e^{i(p-q)x} a_i†(q) a_i(p). F is real and falls fast, such as exp(-(q-p)²/2Λ²). (q-p)² ≥ 0 on the mass shell. S_i(x) is Hermitian and a scalar. V_x = S_1(x) S_2(x).

**Theorem 1 (PROVED at first order).** L is positive to first order, keeps total probability, is unchanged by shifts and boosts, and:

1. *Exactly dark.* L_extra(ρ) = 0 for the vacuum, every single particle, and **every state in which either species is absent.** That includes superpositions with the vacuum.
2. *Same pulls and drags.* L_extra has no effect on either species when the other is empty, so self-drag is untouched. It has no matrix element between species 2's vacuum and an excited state, so the response that carries F_12 in the [parent proof](../../joining-up/no-entangling/PROOF.md) is untouched too. For slow matter S_i(x) → k(x̂_i - x), which commutes with position. Then the average mass density and momentum of each species don't change *in any state*.
3. *It's a joint kick*, and the noise differs. S_1S_2 isn't a sum of one-species terms.
4. *Finite.* For one particle of each species the total chance is at most λ G_1 G_2/(8π), where G_i = ∫ dμ(q) F². It's finite for any finite number of particles.

*Proof.* (1) S_i kills the vacuum of species i, so V_x ρ = ρ V_x = 0. (2) L_extra*(A_1) = -(λ/2) ∫ S_2² [S_1,[S_1,A_1]] for A_1 on species 1. S_2² kills the vacuum of species 2 on both sides. For V diagonal in position, [V,[V,x]] = 0 and [V,[V,p]] = 0. (4) S_i(x)² on one particle has kernel G_i(p',p) e^{i(p-p')x}, with |G_i(p',p)| ≤ G_i by Cauchy and Schwarz. G_i(p,p) is a scalar, so it's a number. Integrating over x gives (2π)⁴δ⁴(P'-P) G_1(p_1',p_1) G_2(p_2',p_2). At fixed total momentum its norm is at most G_1G_2 times the two-body phase space, |p*|/(4π√s) ≤ 1/(8π). For more particles, V_x² ≤ n_1n_2 Σ_ij S_i²S_j². ∎

**Causality, with people interfering (PROVED).** Take the graviton law with its usual time ordering, and apply the extra term once, at t = -∞, before every act. The extra term then only changes the incoming state. Everything after it is causal. So nothing done in M reaches a reader N outside M's future. The rule is still unchanged by shifts and boosts, because "before everything" is.

**What this costs.** The jolt depends on what the incoming particles *would* do. Particles made in a laboratory never set it off. S_i(x) isn't local, so applying it at the moment x would leak signals over about a Compton wavelength. That's why it's moved to t = -∞.

**The variant that heats (Law 3).** Replace V_x by b_2 W_±. Here b_2 tests for *two* particles of species 2 in given packets near x, and W_± = exp(±isφ_1(g)) is a local push on species 1 inside the future cone of x, with a random sign. It's dark for the vacuum and all single particles. The push really happens at x. It gives energy to species 1 even if species 1 was empty. Every kick is a product, so the extra term can't entangle.

## 4. Law 2: one that notices experimenters

**Definition.** f is a smooth, round one-particle packet at rest, one for each species. f_{x,u} is its copy at x with velocity u. Q_{x,u} is 1 if both species have at least one particle in f_{x,u}, and 0 otherwise. The kicks are Q_{x,u}, at a rate λ d⁴x du. It's dark, covariant and finite for the same reasons as Law 1. Law 3's b_2 is the same thing with two packets of one species.

*A blemish.* Law 2 has zero average as a random energy term, and it does nothing when a species is absent. But it does damp the average *relative* momentum of a pair at contact range. Law 1 doesn't, for slow matter. So Law 2 meets C only if C is about forces between separated matter and each species' self-drag.

**Lemma 2, exact swap inside the past cone (PROVED for a free massive field).** Let f be a packet and z an event. A memory (one oscillator) can swap its state with the mode f using a sequence of steps exp(iφ(e)⊗q), such that

- each e is real and lives in a bounded region of the open past cone of z
- every region lies wholly in the past of the next one
- the product converges to the **exact** swap.

*Proof.* φ(e) corresponds to a vector ê in the one-particle space. For a massive field, the ê with e real and supported in *any* open past cone are dense, as a real space ([Lemma 4](../../joining-up/causal-flashes/PROOF.md); without its weight it's KNOWN, see Buchholz and Roberts, [1304.2794](https://arxiv.org/abs/1304.2794), who say that cone algebras of massive theories are "generically irreducible").

- With exact vectors, steps like these and steps on the memory generate every linear canonical map of finitely many modes plus the memory: the commutator of φ(e)q with φ(e')p contains φ(e)φ(e'). So any such map D is a finite word in them.
- Start with D_0 = the swap. Replace each vector in its word by a close ê, earliest step deepest. Call the result A_1, and let D_1 = A_1⁻¹D_0. D_1 is a map of the same kind, as near the identity as we like.
- Repeat for D_1 using regions in the past of all those so far, and so on. Then D_0 = A_1A_2...A_nD_n with D_n → 1 and A_n → 1, both as fast as we like, in the norm that lets such maps act on the field's states (Hilbert-Schmidt; Shale's condition, from memory, unchecked). ∎

**Theorem 2 (PROVED for one event (x,u)).** Swap both packets into two memories, in the past cone of x. At x, look at whether both memories are occupied. (For Law 3, push species 1 now if they are.) Then swap back, using the mirror image of Lemma 2 in a future cone. The whole does Q_{x,u} or 1 - Q_{x,u} to matter and leaves the memories empty. It's exactly dark, and it's causal with any act M in the middle. It also *responds* to matter that M made.

*Proof.* If the test finds nothing, the swaps cancel exactly. If it finds both, Q results. For causality: during a step, q is fixed, so matter just feels a classical local source. What's learned (p) is used only in the next region, which is in the future of all of this one. So M's effect on the memory can only come out in M's future. The product converges with M inserted, because all but finitely many steps come before M or after it. ∎

**Weakest step. CONJECTURE.** The law needs infinitely many events. With M present, their far tails must add up. That needs the strength of the steps at depth T to fall faster than about T⁻⁴, and similarly for every velocity u. A [referee's sketch](../../joining-up/causal-flashes/PROOF.md) says faster than any power. The lattice agrees, but that isn't a proof.

**Between its two swaps the vacuum is disturbed for a while, and then put back exactly.** Gravitons do something similar: matter has a cloud of virtual ones. That isn't a quirk of the construction.

**Theorem 3 (PROVED). No disturbance ever means no reaction ever.** Suppose that a hidden device starts at a finite time in a state |c_0>, uncorrelated with matter. It acts by steps U_n, each built from matter's operators in a bounded region. If the vacuum is untouched after *every* step, the device never affects matter in any state, whatever experimenters do.

*Proof.* Untouched means U_n|c_{n-1}>|0> = |c_n>|0>. So U_n|c_{n-1}> - |c_n> is a vector of local operators, each of which kills the vacuum. By Reeh and Schlieder each is zero. So U_n|c_{n-1}>|ψ> = |c_n>|ψ> for every ψ. ∎

So there are two ways to be exactly dark: ignore what experimenters do (Law 1), or disturb empty space for a while and undo it (Law 2, and gravitons).

**Light.** For massless fields Lemma 2 fails. V^-(x) commutes with V^+(x), so no non-zero operator of the past cone kills the vacuum (KNOWN). Law 2 therefore needs massive matter. That doesn't save the claim: light can simply be left out of Q. Law 1 as written fails for light too, because G_i is infinite when the mass is zero. Law 2's kicks applied at t = -∞, as Law 1's are, should work for light (sketch only).

## 5. What does hold: kicks at single points

**Theorem 4 (PROVED for J = :φ_1²: :φ_2²: with free fields).** Let the kicks be linear in local fields J_i(x), joint ones allowed, with *any* shift-invariant positive kernel M_ij(x-y) and any memory. If J is among them and single particles of species 1 are exactly dark, then M_JJ carries only future momentum *out* of matter. It's then the vacuum two-point function of a generalised free quantum field.

*Proof.* Let k be the momentum gained by matter. J takes one particle p to p' plus a pair of species 2, with a constant, non-zero amplitude, whenever p + k has mass at least m_1 + 2m_2. That mass squared is m_1² + (mass² of k) + 2p·k (energies counted positive). For every k outside the closed past cone, 2p·k can be made as large as we like by the choice of p. So a packet that contains all momenta is dark only if M_JJ has no weight there. ∎

*This closes most of the light-cone gap in [BREAK.md](../../quiet-principle/BREAK.md) for joint kicks.* No atoms are needed.

**Corollary (PROVED, same setting).** Such joint kicks always add drag. With species 2 empty, species 1 feels noise with kernel M_JJ(x-y) <O_2(y)O_2(x)>. That's a positive measure on future momentum lost, not zero, above mass 2m_2. Positive drag can't be cancelled by other dark terms. So your lead 2(i) breaks strict C: the shift could vanish only if O_2|0> = 0, and then O_2 = 0. If C is read as a rule about T_i's response to T_j only, a hidden quantum field coupled to J passes, and is a third, dull counterexample.

**On the light-like shell (PROVED in this class).** One-species drag fixes M_11 and M_22 there, and the pulls fix M_12. For Einstein's response all three are equal, so |M_12|² = M_11M_22. There's no room at all.

## 6. Can part of the graviton noise be *replaced*?

**Lemma 5 (PROVED; standard polar decomposition).** L and L' have the same K exactly when V' = 𝒲V, where 𝒲 is an isometry on labels ⊗ matter. Then L' is dark whenever L is.

So **darkness never limits what happens to matter after an emission.** Example: V'_k = S (T_1(k) + T_2(k)), where S is any unitary on matter that's unchanged by shifts and boosts, such as the scattering operator of a contact force between 1 and 2. This L' is linear, positive, covariant, exactly dark and has the graviton law's K. It has joint kicks, and it isn't "graviton law + something positive". **PROVED as a map from start to finish.**

*Causal?* Only in a hollow way: let gravitons run as usual, detect them at t = +∞, and apply S then. Nobody at a finite time sees it. Try to do it at a finite time and Reeh and Schlieder bite: a detector for a *massless* graviton inside a past cone must sometimes click in empty space. So for replacing real gravitons, it's "glow a little" or "wait for ever" (PROVED for detectors made of local operators in the past cone of the push). **We have no replacement that's exactly dark, causal and visible at a finite time.** OPEN.

## 7. Is every dark law the shadow of a quantum field in its vacuum?

**No (PROVED).** Such a field can only take future momentum from matter, so matter's total energy can't rise at this order. Laws 1 and 3 raise it. In the slow limit Law 1 gives d<p²> > 0 for a close pair. V_x is summed over x with no phase, so its labels carry momentum of every kind.

**The assumption that would restore it** is stronger than darkness: *no state of matter ever gains total energy, in any frame.* That says directly that every kick takes out only future momentum. It's the spectrum condition put in by hand. Even then section 6's S survives, as a start-to-finish map.

## 8. Is it physically different?

- *When it shows:* only when two particles are close and moving relative to each other. One particle of each species for Laws 1 and 2, two of species 2 for Law 3.
- *Entangling:* Laws 1 and 2 entangle at first order, by joint loss of coherence. Law 3's extra term can't.
- *Heat:* all give energy to colliding matter, from nowhere. A single stable body in its ground state stays cold, if packets are built from its incoming states (needs a mass gap; not worked out).
- *Test:* unexplained heating, or loss of coherence, that grows as density squared and vanishes for isolated bodies. λ is free, so there's **no number to predict**, and the graviton law has no such term at order G.
- *Without joint kicks too.* b_2 alone, with no push, is a dark one-species law. So BREAK's step 3 also fails once kicks needn't be linear in T. **The gap isn't "joint kicks". It's "kicks that need two particles".**

## 9. Checks

| Script | What it tests | Result (NUMERICAL) |
| --- | --- | --- |
| `reading_b.py` | Section 2, two-level exception, cross noise | Same one-species averages to 2 × 10⁻¹⁵ with a joint kick. In a cold-mode model, any change of cross noise tried was seen by one species |
| `scatter_law.py` | Law 1 in 1+1 dimensions | Total chance 0.00157 by space-time sum and by momentum formula, at boosts 0, 0.5 and 1. Slow matter: d<p> = 4 × 10⁻¹⁷, d<p²> = 0.39. Entangles (-0.10) |
| `dark_kicks.py` | Laws 2 and 3 with a few modes | Exactly dark for vacuum, one particle, and superpositions. Law 2 entangles (-0.06), Law 3 doesn't |
| `cone_swap.py` | Lemma 2 and Theorem 2 on a lattice with a strict light cone | Quanta made from the vacuum by a three-step swap: 0.09, 9 × 10⁻⁵, 1 × 10⁻⁸, 0 at depths 20, 30, 40, 60. **Massless: 0.50 at every depth.** An act in mid-step changes spacelike readings by 10⁻¹⁶ and later ones by up to 0.1 |

The lattice covers s-waves only, and one round of Lemma 2, not the correction rounds. Gates and tests between the swaps weren't simulated.

## 10. Weakest steps

1. **Is Law 1 a "law"?** It's causal because its cause sits at t = -∞. Someone who asks that gravity should react to matter made in a laboratory will reject it. Then everything rests on Law 2.
2. **Law 2's sum over events with somebody interfering** isn't shown to be finite.
3. **What C means.** If C means that the averages of *all* parts of T_1 and T_2 match in every state, Laws 1 to 3 fail it, because they heat. Law 2 also damps relative motion at contact. That reading is most of the way to B. We haven't settled whether a dark law can pass it.
4. Free massive matter only. For interacting matter the start-to-finish law should follow by using incoming fields. Not worked out.
5. Theorem 4 is shown for one J.

## 11. What the claim should say instead

Any one of these repairs it, or may do:

- *Kicks are linear in local fields at single points* (section 5). Then darkness gives a quantum field in its vacuum, and strict C removes joint kicks.
- *Reading B.* True, but it puts the noise in by hand.
- *Matter never gains energy in any frame, the law visibly reacts to experimenters, and strict C holds.* CONJECTURE. Section 6 shows why the second part is needed, and section 5 why the third is.
