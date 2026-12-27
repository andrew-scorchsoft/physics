# Proof: kicks on both species at once

**27 December 2026. AI work. No specialist has checked it.** [One AI referee](../REFEREE-2.md) read it. They passed the inequalities, the counterexample, Lemma 2, the packet count and the theorem with assumption 3. They found one false statement and some loose wording, repaired here.

**Changed since the referee read it:** the excess-heat version in section 4 (assumption 3'), which is the referee's own argument; the statement about what every observer sees; the way out in section 3; and the wording of section 7. *The excess-heat version was checked by the author, not by a second referee.* Our search is in [PRIOR-WORK.md](PRIOR-WORK.md).

| Part | Label |
| --- | --- |
| Section 2: the two exact inequalities | PROVED. **The first is KNOWN** ([Rahaman, Jaques and Paulsen](https://arxiv.org/abs/1801.05542)). The second is the same one-line argument, so treat it as known too |
| Section 3: "the same response at every boost means infinitely many particles" | **FALSE for bosons**, by a joint-kick example in a model of separate modes |
| Section 4: the theorem that survives, with assumption 3 | PROVED, given the assumptions there. Refereed by one AI |
| Section 4: the same with only the *excess* heat bounded, 3' | PROVED, given the assumptions there. The referee's argument, checked by the author, not by a second referee |
| "It's enough that the average of the two-point function looks the same to every observer, and nothing is assumed about noise" | **FALSE as we first put it.** See section 4 |
| Section 5: long times and weak coupling | PROVED for modes with a closed average law. Not shown for fields |
| Section 6: a local theory can't be exactly dark | PROVED, but weak |
| Section 7: flash models | PROVED for the cases listed. The relativistic versions are only sketched |

Units hbar = c = 1. "Parent" means [../PROOF.md](../PROOF.md).

## 1. What "average response" means here

Gravity acts inside a box of space and time, then stops. Phi is the exact change of the state of both species. *Nothing is said about kicks, noise, drag or weak coupling.*

Species 1 starts in its vacuum |0>. E takes the state of species 2 to the final state of species 1. In the other picture, E*(X) = <0|Phi*(X ⊗ 1)|0>, with both vacuum states those of species 1. That's an operator on species 2 alone.

**Packets.** X = ∫∫ phi(p,q) a(p) b(q) destroys one pair of species 1, where phi is a smooth packet whose total momentum P is timelike and close to P_0. If phi(p,q) is proportional to f(p+q) <0|T_1|p,q>, then X is just T_1 smeared so that it only lowers energy. |chi> is a matching state of one pair in species 2.

**The response** is

  **r = <0| E*(X) |chi>.**

It's a real average, and it could be measured. Put species 2 in (|0> + e^{iu}|chi>)/sqrt(2) and look at the averages of X + X⁺ and i(X⁺ - X) in species 1. The part that turns with u is r. It's a combination of ordinary averages of T_1.

**How it relates to the usual average law.**

- *At lowest order it's the same law.* Up to a phase, r = ∫∫ F_12(x-y) <0|X T_1(x)|0> <0|T_2(y)|chi> d⁴x d⁴y. F_12 is the parent's pull on 1 due to 2, at timelike P. If F_12 is linear, causal and relativistic, it can't vanish on any range of s (parent, section 4), so some packet has r ≠ 0.
- *It isn't the pull on planets.* That's F_12 at spacelike P. A causal, relativistic law ties the two together by analyticity. Without those assumptions nothing does, and flash models show it (section 7).
- *Beyond lowest order it contains everything.* Drag on either species, loss of coherence through noise, and saturation all change r. So "r is the same at every boost" is much stronger than "F_12 is relativistic". The parent's example 5.2 has a perfectly relativistic F_12, but its drag wipes out r for fast packets (`other_models.py`, part 1).

## 2. Two exact inequalities

**Assumption N.** If species 2 starts entangled with a helper system that nothing touches, species 1 doesn't end up entangled with the helper. We need only the partial transpose test, and a helper with two levels.

**Lemma 1 (PROVED).** For any operators A, B on species 1 and any states u, v of species 2,

  **|<u|E*(B⁺A)|v>|² <= <u|E*(A⁺A)|u> <v|E*(B⁺B)|v>.**  (1)

*Proof.* Start species 2 and the helper in |u>|0> + |v>|1>, not normalised. The output has blocks E(|u><u|), E(|u><v|), E(|v><u|) and E(|v><v|). Transposing the helper swaps the two off-diagonal blocks. So the matrix [[E(|u><u|), E(|v><u|)], [E(|u><v|), E(|v><v|)]] is positive. For a positive block matrix M, |Tr(A M_01 B⁺)|² <= Tr(A M_00 A⁺) Tr(B M_11 B⁺). Here Tr(A E(|v><u|) B⁺) = <u|E*(B⁺A)|v>. ∎

(Quantum mechanics alone gives the same rule with u and v swapped on the right. That one says nothing about the vacuum.)

It also holds for lists: replace B⁺A by Σ B_j⁺A_j, and likewise on the right.

**Two uses.** Take u = 0, the vacuum of species 2, and v = chi.

- *B = 1, A = X.* Then <0|E*(X⁺X)|0> >= |r|². This is the parent's exact inequality.
- *Split the pair.* Write phi = Σ sigma_j u_j v_j, its singular value form, so X = Σ sigma_j a_j b_j. Take A_j = sqrt(sigma_j) a_j and B_j = sqrt(sigma_j) b_j⁺. Then

  **|r|² <= nu (S + H) for bosons, and |r|² <= nu S for fermions.**  (2)

  S = Σ sigma_j. **nu** = Σ sigma_j <0|E*(a_j⁺a_j)|0> is how many particles are made from the vacuum in the packet's own modes. **H** = Σ sigma_j <chi|E*(b_j⁺b_j)|chi> is how many are there when the matter chi is present: the heat it causes. For fermions b b⁺ <= 1, so H isn't needed. (If a and b are the same field, phi is symmetric or antisymmetric and the same split works.)

S is finite, because phi is smooth with compact support, so it's trace class. It's the same at every boost, because a boost is unitary on one-particle states.

*Is (2) the best possible?* For bosons, yes: section 3 meets it exactly. For one two-level species and one pair, a convex programme over every non-entangling channel gives a least glow of (1 - sqrt(1 - 4r²))/2, which is r² + r⁴ + ... (NUMERICAL).

## 3. The idea as first put is FALSE for bosons

**The claim:** if r is the same for infinitely many boosted, orthogonal packets, then infinitely many particles are made.

What's true is that <X_k⁺X_k> >= |r|² for each packet k. But X⁺X counts *pairs of particles*, not particles made. For orthonormal packets Σ X_k⁺X_k <= N(N-1)/2. So we learn that the average of N² is infinite. Rare, huge bursts can do that while the average of N stays finite.

**The counterexample.** Treat each packet k as its own system. Let d_k be small, x_k = R/d_k, and v_u = d_k|0> + e^{iu}|chi_k>, for three or more evenly spaced angles u.

- *With species 2 in v_u,* a flash happens. It puts species 2 in its vacuum and squeezes species 1's modes a_k, b_k by S(u), so that <a b> = x_k with a phase set by u. The Kraus operators are proportional to |0><v_u| ⊗ S(u). **Each acts on both species at once.**
- *Otherwise nothing happens.* The last Kraus operator is sqrt(1 - d_k²) |0><0| ⊗ 1.

Every Kraus operator is a product, so it can't entangle anything, helpers and excited matter included. Then, exactly:

| Quantity | Value | At fast boosts, d_k → 0 |
| --- | --- | --- |
| Response r | d_k x_k = R | The same at every boost |
| <X⁺X> made from the vacuum | d_k² n(2n+1) | At least R², then 2R² |
| **Particles made from the vacuum** | **d_k² n, about d_k R** | **As small as you like** |
| Heat with matter present, n | about R/d_k | Grows without limit |
| What's left of species 2's own pair amplitude | 0 | The same at every boost |
| Species 1's own pair amplitude | times 1 + d_k² n | Unchanged in the limit |

Here n = (sqrt(1 + 4x²) - 1)/2, so x² = n(n+1), and (2) holds as an equality. With d_k = 1/(2 gamma⁵) the total number and energy per unit volume are both finite (`rare_flashes.py`).

**With a small chance p of using this kick at all, it's a first-order model too.** Everything above that changes the state is multiplied by p. So *in a model of separate modes, the parent's main theorem fails if joint kicks are simply allowed*, even with a relativistic pull and the same drag at every boost. (Species 1's own drag differs from zero by p d_k² n, which dies away at high boost.)

**What it doesn't show.** The flashes act on whole packets. We haven't made it from local fields, or shown that its average law is causal. The parent's 5.2 does better there.

**There may be a stronger one.** The referee sketches a flash model in the full space of a free field ([REFEREE-2.md](../REFEREE-2.md), section 4). There, they say, the pull on an empty receiver is exactly linear and relativistic for every state of species 2, not just for no pair or one pair, and everything that happens to species 2 is relativistic too. The glow is still finite. It also lacks local kicks and a causal law. *Nobody has refereed it, and nothing here relies on it.*

**The way out has a price you can see.** The extra heat that a fast pair of species 2 causes in species 1 must grow with its speed, even as seen from its own frame. So a different average does pick a frame: not that of the pair amplitude ab, but that of the number a⁺a.

**Two traps on the way.**

- *Choosing X = |0><pair k| instead.* It's bounded, and then Σ X_k⁺X_k <= 1. But then Σ|r_k|² <= 1 as well, so "the same r for infinitely many packets" is impossible, and the theorem is empty.
- *Counting packets at different times as independent.* Pairs made at different times are orthogonal as pairs, but the same one-particle modes can hold them. So time adds nothing to the count below. For fermions it can't.

## 4. The theorem that survives

**Setting.** Species 1 is a free field with mass m > 0. The box has volume V and lasts for time T, and is as large as we like. |phi_0| is the one-particle weight Σ sigma_j |v_j><v_j|, or the like for the other partner.

**Packets, boosted and shifted.** Let phi_0's one-particle momenta lie within rapidity rho of rest. Let D > 2 rho, and pick boosts whose directions on the mass shell are at least D apart, packed as tightly as possible, up to a top boost Gamma. For each boost u, shift the packets in the lab at equal times, on a lattice with step l/gamma along the boost and l across it, where l = pi/(m e^rho).

One-particle states are normalised with the measure d³p/((2 pi)³ 2E).

**Lemma 2 (PROVED).** The one-particle weights of all these packets add up to at most C, times the identity. C doesn't depend on the boost, Gamma or the box.

*Proof.* Packets with different boosts have separate momenta, so they don't overlap. Fix one boost and go to its frame. A lab shift by (n/gamma, m') l multiplies the wave function by exp(i l (n k_z + m'·k_perp)) with k_z = p_z + vE. The map from p to (k_perp, k_z) is one-to-one, with Jacobian 1 + v p_z/E >= 1 - tanh rho. Its image lies in a cube of side 2 pi/l = 2 m e^rho. The phases are a Fourier basis on that cube. By Parseval, the sum over shifts of |<shifted v, g>|² is at most l⁻³ sup[|v(p)|²/(2E(1 - tanh rho))] |g|². Add over j with weights sigma_j. This gives C = l⁻³ sup[|phi_0|(p,p)/(2E(1 - tanh rho))], which is finite. ∎

`packets.py` checks this in one space dimension: the largest eigenvalue levels off at 1.66 as the boost grows.

**How many packets?** The density of shifts is gamma/l³. The boosts are packed on the hyperbolic space of velocities, so they number at least its volume over the volume B_D of a ball of radius D. Together, per unit volume of the lab, there are at least

  K(Gamma) = e^{-D} (4 pi/3) (Gamma² - 1)^{3/2} / (B_D l³).  (3)

A packet with boost gamma lasts gamma times longer. Call t_0 the time it needs at rest, plus its size. All of them fit if T >= Gamma t_0.

**Theorem (PROVED. Refereed by one AI).** Suppose that

1. the change of state is linear, and gravity can't entangle, in the sense of assumption N
2. every packet that fits in the box, up to boost Gamma, has |r_k| >= r > 0
3. *bosons only:* the heat H_k is at most h, for the same packets.

Then the vacuum ends up with at least

  **(r²/(S + h)) K(Gamma)/C particles of species 1 per unit volume** (bosons), or (r²/S) K(Gamma)/C (fermions).  (4)

That grows as Gamma³. The energy per unit volume grows at least as Gamma⁴. If 2 and 3 hold at every boost that fits in the run, the density after time T grows at least as T³. **So a finite rate plus a finite cost of switching is ruled out.** *(Corrected 27 December 2026. We first wrote "there's no steady, finite rate". That's FALSE as worded: the T³ includes particles made by switching on and off. See [the exact theorem](../../exact/PROOF.md), section 4.)*

*Proof.* By (2), each packet has nu_k >= r²/(S + h). By Lemma 2, C N >= Σ dGamma(|phi_k|), so C <N> >= Σ nu_k. Count with (3). For the energy, each mode in packet k has at least gamma_k m e^{-rho}, and the sum of gamma² over the packets' velocities goes as Gamma⁴. Finally, take Gamma = T/t_0. A finite rate R would give at most RT. ∎

### Only the extra heat matters

*The argument is the referee's. Checked by the author, not by a second referee.*

H_k counts everything in the partner modes b when the matter chi_k is there. Some of that is glow that would be there anyway. Let nu'_k = Σ sigma_j <0|E*(b_j⁺b_j)|0> be that part. Replace assumption 3 with

> 3'. *bosons only:* the **excess** heat, H_k - nu'_k, is at most h, with h >= 0, for the same packets.

**Theorem' (PROVED).** With 1, 2 and 3', species 1's vacuum ends up with at least **mu K(Gamma)/C** particles per unit volume, partners a and b together, where

  mu = [sqrt((S + h)² + 4r²) - (S + h)]/2 > 0,  (5)

and C is large enough for both partners' weights in Lemma 2. For weak r, mu is about r²/(S + h).

*Proof.* By (2), nu_k (S + h + nu'_k) >= r². Let m_k be the larger of nu_k and nu'_k. Then m_k (S + h + m_k) >= r², because the left side only went up. So m_k >= mu. Lemma 2 works for either partner, so C(<N_a> + <N_b>) >= Σ (nu_k + nu'_k) >= Σ m_k. Count with (3). If a and b are the same field, nu = nu' and the count is of N itself. ∎

The energy bound and the T³ growth follow as before. The flashes in section 3 meet (5) exactly: there nu = nu' = d²n, S = 1 and h = n(1 - d²). They break 3', because h grows with the boost. So 3' is the right condition.

### What each assumption means

- *Assumption 2 is what "causal and relativistic average response" buys us.* If the response looks the same to a moving observer, r_k is one number. The lowest-order law makes it non-zero. But we've had to assume that this holds for the exact r.
- *Assumption 3'* follows if the change that species 2 makes in the average number a⁺a, b⁺b is also the same at every boost, and finite. Both ab and a⁺a are parts of one thing, the average of phi_1(x) phi_1(y). T_1 alone isn't enough for bosons.
- **So the clean statement is: what species 2's state *changes* in the average of species 1's two-point function looks the same to every observer.** In symbols, E*(Y) - <0|E*(Y)|0> transforms like Y, for Y = phi_1(x) phi_1(y).
- *Nothing is assumed about kicks,* joint or not. Nor is the noise in the empty vacuum assumed to look the same in every frame: that's the part we subtract. For bosons, though, the *extra* noise that matter causes must be bounded as in 3'.

**What we got wrong.** We first wrote that the average itself, not just its change, looks the same to every observer, and also that nothing is assumed about noise. Those can't both hold. The average with species 2 in its vacuum *is* the glow. If that looks the same to everyone, the noise is relativistic by assumption, and "nothing or infinite" follows in the old way. The other reading, where only the change is relativistic, doesn't give assumption 3, because H contains the vacuum's own noise. Assumption 3' mends it.

**If assumption 3' fails, how badly?** As above, m_k (S + h_k + m_k) >= r², with h_k the excess heat. For the number made per unit volume to stay finite, h_k must grow faster than about gamma³, on average over packets. For the energy, faster than about gamma⁴.

**If relativity is only known up to a boost Gamma,** (4) is a finite floor, and the average rate over a time Gamma t_0 is at least of order (r²/(S + h)) Gamma²/(C l³ t_0).

**For weak gravity,** let r = ε r_0 + O(ε²). For any *fixed* Gamma the packets in the box are of finitely many kinds, so for small enough ε the floor is about ε² r_0² Gamma³. To say "infinite" at a fixed ε, the error must be uniform in the boost. We haven't proved that for any theory. The floor is second order in Newton's constant, so it's much weaker than the parent's first-order one, packet by packet.

**Are the assumptions ever true together?** Yes, in one simple case (PROVED). Let T_1 and T_2 be generalised free fields, which have a spread of masses but no interactions. Let T_2' be a mirror copy with the opposite commutator. T_2 + T_2' then commutes with itself, so it's a classical record of T_2 plus noise. Add c times that record to T_1:

  T_1 → T_1 + c (T_2 + T_2').

This keeps T_1's commutators, so it's a legal change of state. It's "measure 2, then push 1", so it can't entangle. The average law is c T_2(x): local, causal and exactly relativistic. In each mode the glow equals |r|². So there are infinitely many particles, and the state is still well defined for smeared fields. *We have no such example with ordinary particles that interact.*

**Without a helper the theorem is false** (PROVED). Swap the two species. Products stay products, r = 1 at every boost, and the vacuum stays dark. With a helper beside species 2 it's as entangling as can be. A swap is one sudden, large step, so small steps may still be constrained without helpers, as in the parent.

**The parent's counterexamples fit.** 5.1 acts only on particles already there, so r = 0. 5.2 has an exact r that dies at high boost.

## 5. Long times and weak coupling

Lemma 1 is empty as ε → 0 at a fixed time, since r² is second order. It bites at long times.

**Corollary (PROVED for modes).** Let b_1 and b_2 be pair modes with a closed average law, d<b_2>/dt = -D_2<b_2> and d<b_1>/dt = -D_1<b_1> + F<b_2>. Let D > 0 be at least as large as D_1 and D_2. If the kicks can't entangle, *joint or not*, the average rate at which species 1's vacuum makes pairs, over the first 1/(2D), is at least **|F|²/(2eD)**.

*Proof.* |r(t)| = |F| ∫ exp(-D_1(t-t') - D_2 t') dt' >= |F| t e^{-Dt}. The number made is at least r², so its average rate is at least |F|² t e^{-2Dt}. Put t = 1/(2D). ∎

So if pull and drag are both first order, so is the glow, even with joint kicks. The floor holds at every boost if F and D do. For real pairs X = ab, "number" here means <X⁺X>, so section 3's escape is still open for bosons. Without drag the average rate can't stay finite at all: it's at least |F|² t.

## 6. A local theory can't be exactly dark

**Proposition (PROVED).** Suppose the Kraus operators of Phi, joint ones included, are built from local operators of both species in a bounded region. If species 1's vacuum is exactly unchanged when species 2 is in its vacuum, then species 2 never affects species 1 at all.

*Proof.* Unchanged means K|00> = |0>|k'> for every Kraus operator K. Let k = <0|K|0>, taken in species 1. It's a local operator of species 2, and (K - 1 ⊗ k)|00> = 0. By the Reeh-Schlieder theorem, a local operator that destroys the vacuum is zero. So K = 1 ⊗ k. ∎

This needs no entangling condition. **It's also weak.** Ordinary forces that are switched on and off in a box don't leave the vacuum exactly dark either. They can come as close as you like if switched slowly. Section 4 is the version with numbers.

## 7. Flash models in this light

**Slow matter.** We opened three.

- Tilloy, [1709.03809](https://arxiv.org/abs/1709.03809), equations 7 and 8: a particle flashes, and an instant unitary step pulls all the particles towards the flash.
- Carney and Taylor, [2301.08378](https://arxiv.org/abs/2301.08378), equation 5: E_i(x) = P_i(x) Π U_ij(x - x_j), "each Lindblad operator is separable". Each jump measures particle i and kicks the others. That's a joint kick. They call their model non-relativistic.
- Piccione, [2602.19377](https://arxiv.org/abs/2602.19377): flashes of a smeared mass density. "To the absence of mass corresponds an exactly (i.e., non-fluctuating) vanishing gravitational field", which "may be relevant for a relativistic extension". The paper calls such an extension "obviously very challenging".

Slow matter comes in fixed numbers, so no operator in these models turns a vacuum into a pair. **Then r = 0 and the glow is 0. The inequality says 0 <= 0.** The pull on matter is real, but it's a different matrix element. `other_models.py`, part 3, shows a joint flash with a real pull on matter and no response of the vacuum at all. So these models don't contradict the theorem, and they don't test it.

**A relativistic one without gravity.** Piccione's flash model for quantum fields, [2610.10980](https://arxiv.org/abs/2610.10980), keeps the vacuum stable by "dynamical vacuum subtraction". By its abstract, the map is then "linear and trace-preserving but not positive on the full set of standard density operators". That's outside our assumptions, so there's no conflict. It has no pull: section IX says the proposal "would likely require further modifications" to couple matter to classical gravity.

**Some ways to give such models a relativistic pull.** These are sketches, not models, and the list isn't complete.

| Way | What happens |
| --- | --- |
| Flashes measure only particles already there, so no mass means no flash | r = 0 and dark. By section 6 the operators can't be local. The parent's 5.1 leaks over about a Compton wavelength |
| Flashes measure a local density, such as smeared T_2 | They must sometimes fire in the vacuum (Reeh and Schlieder). If what species 2 changes in species 1's two-point function is relativistic and reaches pairs (r ≠ 0), section 4 gives a glow without limit. For fermions the change in ab is enough |
| Flashes that are rarer but more violent for faster matter (section 3) | A finite number of bosons, a relativistic pair response, and extra heat from matter that picks a frame. Not shown to be causal |

So **"no mass, no field" and "local" pull against each other.** If a flash model is linear, positive and can't entangle, and its exact response reaches pairs, it has to give up something: local kicks, a finite glow, or an average law that looks the same to every observer, heat included.

## 8. Weakest steps

1. **Assumption 2 is about the exact response.** That a lowest-order relativistic law carries over at every boost isn't proved. Drag with a frame shows that it can fail.
2. **Assumption 3 or 3', for bosons.** Without one of them the result is false in the mode model. The version with 3' has had no second referee. Section 4 also asks for a mass, so light isn't covered.
3. **The helper.** Nature might not entangle products, yet swap them.
4. **The floor is tiny:** second order in Newton's constant at fixed packet size.
5. The packet count has been read by one AI referee, who found it right, and by no specialist.

Scripts: `small_systems.py`, `rare_flashes.py`, `other_models.py`, `packets.py`. Together they take under a minute. `scripts/outputs.txt` has the last run.
