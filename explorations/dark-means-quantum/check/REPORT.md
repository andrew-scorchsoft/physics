# A hostile check of the six claims

**D196 · 28 December 2026 · Checker: a fresh Claude Opus agent that took no part in the work.**

## 0. What I decided before reading any proof

Written after reading only `QUESTION.md` and `CLAIMS.md`.

- **Claim 1: probably true, but nearly empty.** S_1S_2 needs one particle of each species, so the vacuum and all one-species states are dark. That's trivial. The danger points: (i) V_x at a sharp point sends a particle to every momentum equally, so the kick rate should diverge like (cut-off)^4 unless a form factor is added; (ii) the a†a part of a density isn't a local operator, so somebody acting in the middle could signal; (iii) "reads the incoming state only" means matter that a lab makes is never kicked.
- **Claim 3: the core is true, one sentence looks false.** For each ξ it's an ordinary local theory, so the average is causal. ∫φ_1²φ_2² kills the vacuum and single particles by energy conservation. But the second-order term also contains two particles of species 1 swapping a pair of species 2. That's an average force between 1 and 1, of order λ, with range 1/(2m_2). So "changes no average below threshold" should fail. If one atom holds both species, ξ shifts its mass by a random amount, and packets lose coherence.
- **Claim 5: false as written, repairable.** (i) For free matter, a one-species density has no matrix elements at timelike transfers with 0 < -p² < 4m², so darkness says nothing there. (ii) Fixed local contact terms are missing from the list. (iii) At p = 0, constants that multiply T itself should be excluded, because a random mass scrambles packets.
- **A simpler counterexample to the original claim.** Add a hidden quantum field χ in its vacuum, coupled as √λ χ φ_1²φ_2². It's a local quantum theory, dark for the same reason gravitons are, even on atoms holding both species. No random constant is needed.

My first guess on claim 3's last sentence, on claim 5's blind spot and fixed terms, and on the χ law all held up. (The blind solver had the χ law already.) My worry about claim 1's rate didn't: their law has a form factor.

## Verdict

| Claim | Label | In a sentence |
| --- | --- | --- |
| 1. Law 1 | **HOLDS WITH REPAIR** | The sums are right. But "causal if it reads the incoming state only" makes causality an empty word: *any* map passes, even a classical one with Newton's pull |
| 2. Law 2 | **HOLDS WITH REPAIR** | Right for one event. One event isn't a law, because it picks out a place. The law needs the sum, which is a CONJECTURE |
| 3. Law 4 | **HOLDS WITH REPAIR** | The core is right. The last sentence is FALSE, and an atom holding both species isn't dark |
| 4. Hole at p = 0 | **HOLDS** | The blind solver's p = 0 step covers T only |
| 5. Repaired theorem | **FALSE as worded. HOLDS WITH REPAIR** | It misses waves that nothing sees and fixed local terms. It also lets in random masses, which darkness forbids |
| 6. Reading B | **HOLDS WITH REPAIR** | Right, but the proof needs one more independence assumption, and for free matter the kicks it talks about are zero |

**The original claim is FALSE as worded.** The cleanest reason isn't Law 1 or Law 4. It's a hidden quantum field χ, in its vacuum, coupled to a joint product (section 7). **But none of the surviving counterexamples removes the graviton part.** Within kicks at single points, that part is forced (section 6).

"PROVED" below means a written proof at first order, at the level of rigour physicists use. Nobody has checked mine.

## 1. Claim 3 (Law 4)

Let J = :φ_1²::φ_2²: and V = ∫J d⁴x. For each ξ this is an ordinary local quantum theory, S = 1 - iξV - ξ²W + ..., with W the time-ordered second-order term. The average is ρ → ρ + λ(VρV - Wρ - ρW†), and W = ½V² + iR with R Hermitian.

**What's right (PROVED).**

- *Legal and causal.* It's an average over local theories. Each is causal whoever acts, so the average is.
- *Dark.* V conserves energy and momentum. V|0⟩ = 0, because four massive particles can't have zero energy. V|k⟩ = 0, because k → k' + pair isn't allowed. So the vacuum bubble has no real part: it's a pure phase, infinite but harmless.
- *Conserves energy and momentum* exactly, for each ξ.
- *Finite.* On pairs, V² is a two-body phase-space factor, which is bounded.
- *Exact runs agree.* I evolved a truncated 1+1 box with ξ = ±√λ, using no first-order formula (`law4_fock.py`). Chance of being changed, over λ: vacuum 10⁻¹², one particle 10⁻¹¹ to 10⁻¹⁰, one particle of each 1.04 (NUMERICAL).

**What needs saying.**

- *Infinities.* R has infinite parts: a mass and field-strength shift for each species, and local terms φ_1⁴, φ_2⁴ and φ_1²φ_2². Fixed terms of order λ absorb them. So the law has free finite constants too. Hold each mass at its measured value and packets stay dark.
- *A constant is a legal law with memory* under QUESTION.md: it's linear, positive and unchanged by shifts. But in any one world ξ has one value and there's no noise at all. **Each world is gravitons plus an ordinary contact force.** So Law 4 breaks the wording. It isn't a non-quantum gravity.

**What's FALSE: "below that it changes no average for one species when the other is absent."** Two particles of species 1 can swap a pair of species 2 at order ξ². That doesn't average to zero. For slow particles in 3+1 dimensions

  V(r) = -(λ/m_1²)∫dτ 2D(√(r²+τ²))², with D = m_2K_1(m_2R)/(4π²R)

That's -λ/(16π³m_1²r³) at r ≪ 1/m_2, and -λ√m_2 e^{-2m_2r}/(16π^{5/2}m_1²r^{5/2}) at r ≫ 1/m_2. It's an attraction, with range 1/(2m_2). Checked against the integral (`pair_force_and_atoms.py`). In the exact runs the phase between two states of two 1s changes by 0.0569λ, with species 2 absent and energy below threshold. A separate sum over states gives 0.0569λ. Most of that is self-energy, which a mass shift would absorb. The 1-1 interaction is -0.0086λ and -0.0085λ for the two states, so it isn't zero.

*This agrees with the counterexample report's own corollary (its section 5).* So Law 4 fails strict C.

**Atoms.**

- *Ground-state atoms made of species 1 only:* dark. V needs a pair of 2s.
- *An atom holding both species:* **not dark.** V|A,P⟩ = T c (M/E_P)|A,P⟩, with c = ⟨J⟩ in the atom and T the run time. So ξ gives the atom a random mass. A state of one momentum gets only a phase. A packet is changed with probability λc²T² Var(M/E). That grows as T², so the *rate* doesn't go to zero, which breaks the referee's repaired definition. For slow atoms Var is about v⁴/2: 5 × 10⁻¹³ at v = 10⁻³. The mass shift allowed in that definition is a fixed one. This one is random.
- *The graviton law on the same atom:* dark. A ground state can't give up a real graviton. The atom gets a fixed mass shift, no kicks.
- *A tuned version survives for a finite list of atoms (PROVED, linear algebra).* Swap J for a mix ΣκₐJₐ of local joint scalars whose average is zero in each listed atom. With N kinds of atom you need N + 1 operators that don't all act trivially. Kicks on scattering states remain (checked on a lattice). It's contrived, and for endless kinds of atom it's OPEN.

**The exact text to use instead of claim 3's last three sentences:**

> Its kick kernel is a constant, so it has no commutator, and the response of T_i to T_j is unchanged. It does change other averages at order λ. Pairs of 1 turn into pairs of 2 above threshold. Particles of 1 and 2 that meet scatter. And two particles of 1 attract with range 1/(2m_2) even when species 2 is absent. So it passes only the loose version of C. The local terms φ_1⁴, φ_2⁴ and φ_1²φ_2² must be fixed by hand at order λ, and masses held at their measured values. A bound state holding both species gets a random mass, so its packets aren't dark unless J is tuned to have zero average in it.

## 2. Claim 4

**HOLDS.** Theorem 2's condition 4 covers p *outside* the closed cone, and p = 0 is in the cone. Its separate p = 0 paragraph rules out only a random metric, which multiplies T. For J, p = 0 kills every one-species state without being zero. Law 4 also meets condition 2 as they define force, since Im w = 0. The same goes for "the vacuum of a quantum field" in their Theorem 3 and the counterexample's Theorem 4: a kernel on the closed cone may carry a lump at p = 0. That lump is a random number, not a quantum field.

## 3. Claim 1 (Law 1)

**The sums hold.** I checked darkness (S_i kills any state without species i), the rate bound G_1G_2/(8π), covariance, and the slow-matter statement. The form factor F makes G_i finite. Without it, the rate would be infinite.

*My own run in 1+1 (`law1_check.py`), per unit λ:*

| Packets (p_1, p_2) | Chance | d⟨p_1⟩ | d⟨E_1⟩ | d⟨E_2⟩ |
| --- | --- | --- | --- | --- |
| 0, 0 | 0.00428 | 0 | +0.00061 | +0.00037 |
| 0.8, -0.8 | 0.00085 | +0.00007 | +0.00014 | +0.00008 |
| 1.5, 0 | 0.00075 | +0.00005 | +0.00010 | +0.00007 |

So it always heats here, and for fast matter it also drags. "Same pulls and drags" is exact only for slow matter, or for one species while the other is absent.

**Causality is the weak point, and it's worse than the report says.** S_i(x) isn't local: its commutator with φ_i a distance y away, at equal times, is 0.10 at y = 1 and 0.006 at y = 4. The report avoids a leak by applying the kick at t = -∞. But *every* positive, linear, shift-invariant map is causal by that test. So the test excludes nothing.

**Proposition A (PROVED).** Under Law 1's notion of causality, even "gravity must entangle" fails. *Proof by example.* Let Π = 1 when both species are present. Keep each species' own graviton terms. Replace the terms between species by Π(measure-and-push)Π, a classical law with the right average pull and enough noise (with a short-distance cut-off, or its noise is infinite). It's dark on the vacuum and on every state where a species is absent. It's applied at t = -∞, so it's "causal". It never entangles. ∎ *Three-level check (`gated_classical.py`):* pull unchanged, no effect on one-species states, and least eigenvalue of the partial transpose 0.0000 over 4000 product inputs with definite particle numbers, against -1.0 with the noise removed.

If Π acts in real time, someone could signal by making a distant particle of 2. That's exactly what a fair causality test should catch. **So QUESTION.md's "causal" must mean: with people making matter and acting at any time. Law 1 fails that.** Its kicks act only on matter that nobody ever made.

*Atoms with both species.* If S_i acts on the constituents, the atom is kicked and heats. If S_i is built from incoming stable objects, the atom is an object of its own and stays dark. That needs a mass gap, so not real atoms with light.

> **Repair:** Law 1 is a legal, exactly dark, covariant and finite *start-to-finish map* that isn't L_g. It leaves the response of T_i to T_j alone, and every average of one species while the other is absent. It heats colliding matter. It isn't a law that reacts to experimenters, and it isn't causal in the sense of QUESTION.md if they make the matter.

## 4. Claim 2 (Law 2)

**Lemma 2: I found no break.** The commutators do generate all linear canonical maps, a connected group is reached by finite words, and the correction rounds converge because each error can be made as small as we like before going deeper. It rests on the massive field's cone algebra being irreducible. I know this as KNOWN (from memory, not opened; it fails for massless fields). One slip: acting by a source spread over time also gives a phase in q². That's an operation on the memory alone, so undo it there.

**Theorem 2: HOLDS for one event.** The memory is read only at x, and each step lies in the next one's past.

**But one event isn't enough.** A law on one event at one place isn't unchanged by shifts, which QUESTION.md requires. So the sum over x and u is needed. With somebody acting, it's a CONJECTURE that it's finite. I couldn't settle it. So **there's no proved law here yet**, only a proved building block. It's also free matter only: with atoms holding both species, a packet test on the constituents would kick a ground state, and making it conserve energy spoils the finite-time swap. OPEN.

> **Repair:** add "One event isn't shift-invariant, so it isn't a law. The law is the sum over events, whose finiteness with somebody interfering is a CONJECTURE. Free massive matter only."

## 5. Claim 5

**FALSE as worded, three ways.**

1. *Waves nothing can see.* Let H = ξ(x):φ_1²:, with ξ a random **classical** wave of mass μ < 2m_1. Its own kicks have 0 < -p² < 4m_1². Free matter can't absorb that: a lone particle needs spacelike p, a pair needs -p² ≥ 4m_1². So it's exactly dark, and isn't on the list (a) or (b). *Exact runs (`blind_spot.py`), over ε²:* pairs made 10⁻¹¹ to 10⁻⁸ and kicks 10⁻⁵ below threshold, 1350 pairs just above. Cut the run half-way and it shows up: 2.3 pairs. So it does nothing if nobody interferes, but it isn't nothing. Excitable atoms at all velocities rule it out in real matter.
2. *Fixed local terms*, such as -iλ[∫J, ρ]. No noise, dark, causal.
3. *Too generous at p = 0.* See next.

**p = 0, done carefully.** Positivity makes the kernel a measure, so it can hold a lump C_IJ at p = 0 but no derivatives of one.

- *C is real and symmetric.* Causality makes Im w(z) vanish at spacelike z. Average over a large spacelike region: only the lump survives. So Im C = 0, and it's a set of ordinary random numbers with covariance C.
- *Random masses and random metrics are excluded.* On a particle, a constant times O acts as g(k)/E_k, with g(k) = ⟨k|O|k⟩. Packets are dark only if that's constant. For a scalar O that forces g = 0. For v^{ab}T_ab it forces v = 0 (m > 0). The one exception is a conserved charge, which acts as a pure phase inside a charge sector.
- *Cross terms between T and J.* C_TT = 0, and positivity gives |C_TJ|² ≤ C_TT C_JJ = 0. They vanish.

**Theorem B, the repair (PROVED at first order, formal).** *Text:*

> Matter: two free massive scalars. Kicks linear in finitely many normal-ordered local fields O_I, joint ones allowed, any memory, unchanged by shifts, causal with people acting at any time. Suppose that the vacuum and every one-particle packet stay unkicked, with masses held at their measured values. Then, up to kicks that act as zero on all matter when nobody interferes, the law is what's left from (a) a generalised free quantum field in its vacuum coupled to the O_I, (b) random constants multiplying operators whose average is zero in every dark state, so random couplings but never random masses, and (c) fixed local terms. For interacting matter, add the assumption that some dark state sees every non-zero O_I(p) with p outside the closed "matter gives up energy" cone.

*Proof.* Kick rate from a dark packet is ∫Tr[w(p)R(p)] with both positive, so w kills everything that dark states reach. Let p be outside the closed cone of energy given up. *Degree 3 or more, or joint:* take k → k' + others. Its threshold is met, since -2k·p can be made as large as we like by choice of k. If the amplitude is zero for all k, it's a polynomial that vanishes on the whole mass-shell surface, so by continuation it vanishes in the other channels too. Then the operator is zero there. (For J the amplitude is a constant, so this is immediate. In general it needs that surface to be in one piece, which I assumed.) *Degree 2, one species:* spacelike p is seen by k → k', and -p² ≥ 4m² by pairs. In between it's zero on all states. So w sits on the closed cone, plus invisible parts. The lump at p = 0 is dealt with above. The rest is a positive measure with a commutator that vanishes at spacelike distances, so it's a generalised free field's vacuum two-point function (KNOWN, from memory). Causality fixes the ordering (blind report, Lemma 2) up to local terms. ∎

## 6. Is the graviton part forced?

**Theorem C (PROVED at first order, formal).** *Assume:* kicks linear in T_1, T_2 and any other local fields J_α that are independent of them; positivity; causality with people acting; the T_i-T_j response is Einstein's for all i, j including the drags; the vacuum, stable particles and ground-state atoms are dark at all velocities and in packets; and they see every part of T outside the cone that isn't zero. *Then:*

1. The T-T block of the kick kernel is exactly the graviton one, and so is the direct force between species, up to local terms. **It can't be made smaller, or classical.**
2. If also T has no response to J, then L = L_g + L_J + local terms, where L_J is dark, causal and legal by itself.

*Proof.* Take the vectors reached by one-species dark states. Their J-parts may or may not vanish, but w kills the whole vector. States reached with no other species made have T-part t and joint J-part zero, so w_TT t = 0. (For one-species J_α, use visibility for the pair.) So w_TT lives on the cone. Its antisymmetric part is Einstein's, and the two cones don't overlap, so w_TT is fixed. At p = 0, C_TT = 0. If T has no response to J, w_TJ(p) - w_JT(-p) = 0, so w_TJ = 0 for p ≠ 0, and C_TJ = 0 by positivity. ∎

**Strict C closes it (PROVED, same assumptions).** *Suppose also that, while either species is absent, the other's law is the graviton one.* Then no joint kicks are left: L = L_g + local terms. *Proof.* With species 2 empty, a kick O_1O_2 acts on species 1 with kernel w_JJ(x-y)⟨O_2(x)O_2(y)⟩. In momentum space that's one positive measure spread by another. It's zero only if w_JJ is, since a local O_2 that kills the vacuum is zero (Reeh-Schlieder, from memory). All other terms are positive, so none can cancel it. If O_1 is T_1 itself, the pulls force w_11 to be at least the graviton value, so there's no room either. ∎ This covers p = 0, so it kills Law 4 and the χ law.

**Entangling (ARGUMENT, not a proof).** Keep the two bodies slow and far apart. At order G the graviton law gives the pair an amplitude with a phase of order Gm_1m_2T/r. Slow bodies emit almost nothing, so a product state's partial transpose goes negative. L_J reaches across a distance only by swapping massive pairs, which falls exponentially if those are massive. So every law in Theorem C should entangle. If the partner particles are massless, or J_α is one-species and has its own long-range field, this needs redoing.

**Outside the class it isn't true that the graviton part is forced,** if hollow causality is allowed (Proposition A, and section 6 of the counterexample report). With people acting and kicks not at single points, it's OPEN. That's the real gap.

## 7. Which law passes what

*Loose C:* T's response to T is Einstein's. *Strict C:* also, each species alone behaves as under L_g. *Full C:* also, ⟨T_1⟩ and ⟨T_2⟩ match L_g in every state.

| Law | B | Full C | Strict C | Loose C | D | Causal with people acting | Atom with both species |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | fails | fails (heats) | passes | passes | passes | **no**, unless they come after | dark only if "atom" is its own incoming object |
| 2 | fails | fails, even for slow matter | passes | passes | passes, for separated matter | one event yes, sum OPEN | not shown |
| 3 | fails | fails (heats 1) | **fails**: b_2 disturbs species 2 with species 1 absent | passes | passes | as Law 2 | not shown |
| 4 | fails | fails | **fails** | passes | passes, beyond 1/(2m_2) | **yes** | **no**, unless tuned |
| χ in its vacuum, coupled to √λJ | fails | fails | fails | passes | passes, beyond 1/(2m_2) | **yes** | **yes** |

- **The χ law is the best counterexample to loose C.** It's the blind solver's. It's a local quantum theory with joint kicks. It's dark even on an atom holding both species, for the same reason as gravitons: a ground state has no energy to give. No tuning, no random number, one real law. But χ is quantum. So what fails is "the law is *only* gravitons", not "the law is quantum".
- **Laws 1 and 2 are the only ones here that pass strict C.** Law 1 isn't causal in the full sense. Law 2 isn't shown to exist.

**What each does to ⟨T_1⟩ and ⟨T_2⟩.** Laws 1 and 2 heat both species where they meet. Law 3 heats species 1. Law 4 moves energy and momentum between them, and conserves the total. The χ law takes energy out.

**Does heating clash with a conserved source?** Not at this order. The missing energy is of order λ ~ G, so its own field is of order G². The graviton law's matter also fails to conserve energy by itself at order G. But there's a debt. At the next order, Einstein's equations need a conserved total source. Law 4 and χ have one. Laws 1 to 3 would need something else to carry the energy, and nobody has written it down.

**A repair by darkness alone?** Ask that a particle of 1 *with* a particle of 2 also stays unkicked. That kills Laws 1, 2, 4 and χ, and free matter under L_g passes. But real particles that collide do radiate gravitons, so L_g itself would fail. It works only for free matter.

## 8. Claim 6 (reading B)

**Theorem 1 (blind): HOLDS** for bounded kicks with a smallest energy step. I followed the isometry, the ground-state step giving |s| = 1, and the energy-raising step.

**Proposition 1 (counterexample report): HOLDS WITH REPAIR.**

- *Step 6 needs more than (U).* I get the coefficients i(h ∓ im/2), as they do. To read off h and m separately you need T_2(c) and T_2(c)† to be independent. That's true here because gravitons only take energy out. It fails for Hermitian kicks: [T_1+T_2,[T_1+T_2,ρ]] and [T_1,[T_1,ρ]] + [T_2,[T_2,ρ]] have the same one-species averages.
- *"PROVED for free bosons" is about kicks that are zero.* For free massive matter T_i(c) = 0 at every lightlike c ≠ 0, so {1, T_i(c)} isn't independent. The result still holds there, trivially: every V_a commutes with everything. The real case needs people acting, or interactions, and then the proof is formal.

> **Repair to (U):** "The operators 1, T_i(c), T_i(c)† are independent, and no non-constant combination of the T_i(c) is bounded. For free massive matter with nobody interfering, T_i(c) = 0 and the result is trivial."

*"Never uses darkness"* is right as logic. But the given averages already say that each species only ever loses energy, so darkness is in the input.

## 9. What's left of the original claim

**Best statement, at first order in G (Theorems B and C):** *if gravity's kicks happen at single points, react causally to people, and leave the vacuum, stable particles and ground-state atoms dark, and if stress responds to stress as Einstein says, then the graviton noise and force are there in full. Anything extra is another quantum field in its vacuum, a random coupling, or an ordinary contact term. If each species alone also behaves as under gravitons, there's nothing extra but contact terms.*

It's mostly the spectrum condition, positivity and fluctuation-dissipation, all KNOWN. **It doesn't meet the bar.**

**Weakest steps.**

1. *Kicks at single points.* This is assumed, and it does the work. The blind solver's Lemma 4 tries to derive it for joint kicks, by asking that the law can be cut down to any set of kick places. Law 2's many-step swaps don't obey that.
2. *Visibility* for real matter, between atomic energies and pair creation.
3. *The full drags F_11 and F_22* at every momentum are assumed. Nobody has measured them.
4. My Theorem B assumes that the mass-shell surface is in one piece for general operators.

**OPEN, and worth doing:** does Law 2 or 3's sum over events converge with somebody acting? If yes, there's a dark, causal law that isn't a quantum field's shadow. If no, the single-point assumption might be derivable.

## 10. Scripts and sources

| Script | Tests |
| --- | --- |
| `law4_fock.py` | Law 4 by exact evolution in a truncated box, and energy shifts by a separate sum |
| `pair_force_and_atoms.py` | The 1-1 force in 3+1 dimensions, tuned J in a bound state, random mass on a packet |
| `law1_check.py` | Law 1's rate, heating, drag and non-locality in 1+1 dimensions |
| `gated_classical.py` | Proposition A |
| `blind_spot.py` | Classical waves below the pair threshold |

All are my own code and share nothing with the other agents' scripts. They're small models: they back up the hand arguments and prove nothing about 3+1 dimensions. **From memory, not opened:** irreducible cone algebras for massive fields, Bochner-Schwartz, Reeh-Schlieder, reconstruction of generalised free fields. I made no literature search.
