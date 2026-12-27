# Referee's report: if it can't entangle, and its effect looks the same to everyone

**27 December 2026. One AI referee, who wrote none of it. No specialist has checked this.** I read [README](README.md), [PROOF](PROOF.md) and [DEAD-ENDS](DEAD-ENDS.md). My code is in [referee-code](referee-code) and shares nothing with `scripts/`. **Anything marked [mine] is a new argument that nobody has refereed.**

## 1. Verdicts

| Item | Verdict |
| --- | --- |
| Lemma 1, and the credit to Verch and Werner | **STANDS.** One row of its table, single fermions, is empty |
| Lemma 2, the count | **STANDS** for m > 0, and for m = 0 in two or three dimensions. **Fails** for m = 0 in one dimension if the pair flies apart |
| Assumption (iii) | **STANDS WITH CHANGES.** It isn't circular, but it must include the packets' supports |
| Theorem 1 | **STANDS**, with those supports |
| Theorem 2(a) | **STANDS**, but it undersells local laws, where the number is usually infinite after *any* run [mine] |
| Theorem 2(b), as mathematics | **STANDS** |
| Theorem 2(b), as "the steady rate is infinite in every dimension" | **FALSE as worded.** R isn't the long-run rate. Counterexamples below |
| Table: "No finite average rate in 1 dimension for boson pairs: OPEN" | **Answered, no,** under (iii) as written [mine]. Open only if the response holds at every place in the run |
| Theorem 3 and equation (7) | **STANDS**, with the same warning about R |
| Section 5: edges, late responses, drag | **STANDS** |
| Lemma 4 | **STANDS WITH CHANGES.** It needs more about species 2 than section 1 gives |
| Section 6's counterexample | **STANDS**, and it obeys (i) to (iii) in full. Say so |
| Section 7's example | **STANDS.** Its infinite number doesn't come from *sharp* switching |
| Proposition 5, one-point and fermion pairs | **STANDS.** It's the strongest result here for bosons, and it's buried |
| "Fermions: r² <= n(1 - n), NUMERICAL" | **Upgrade to PROVED** [mine], four lines |
| Item 6: "a classical gravity that each kind of matter couples to locally can't entangle two species" | **FALSE as worded.** True with one more condition |

**Bar.** This doesn't meet the project's bar. The page says so too.

## 2. The most useful finding: what "steady" hides

Theorem 2(b) assumes n_T(k) <= R(k) T + e(k), for every T, then shows ∫R is infinite. That's right. But any mode that fills and then stops also obeys it, with R set by its *early* filling. So R is a ceiling, not the long-run rate, lim n_T(k)/T. Three cases:

**(a) Fermions.** n <= 1, so the long-run rate of *every* fermion mode is zero, for every law, in every dimension. "Fills steadily" can't be true of a fermion for long. So the README's bold sentence can't be about fermions at all.

**(b) A boson law with (i) to (iii) and a finite average rate in one dimension [mine].** Take section 7's example. Let species 1 also leak into an empty bath, so that each amplitude falls as exp(-κt/2E).

- *(i):* the leak acts on species 1 alone.
- *(ii), and the same for everyone:* κt/E is proper time.
- *(iii):* put the cell near the end of the run. `saturating_law.py` gives a response of 0.3131 at rest and 0.3085 at boosts of 30 to 300. It's the same for longer runs.
- *The glow:* each mode fills to about 0.14 and stops. In one dimension **N/T = 0.0262 for T = 300, 3,000 and 30,000.** Without the leak it grows as log T, from 0.175 to 0.328.
- *Pairs:* use the coin of section 7. Nothing else changes, and the excess heat stays bounded.

This doesn't contradict Theorem 2(a), which gives only N >= CT there. It doesn't contradict Proposition 5 either: a cell deep inside the run has lost its response (0.001). *I don't claim that this leak is strictly local, and (i) to (iii) don't ask for it.* Letting species 1 decay into a dark field should give a local version. I haven't worked that out.

**(c) A law with (i) to (iii) and no steady filling at all.** That's section 6's own example. I checked (iii) for it: a cell near the start responds with 0.1198, 0.1168, 0.1165 and 0.1165 at boosts 3, 10, 100 and 1,000 (`edge_only_law.py`, in one dimension; the integral is of the same kind in others). So **(i) to (iii) allow a zero steady rate in every dimension.** All the work is done by "switching adds at most mu/4", which nobody can check without knowing the glow.

**What no law can escape.** In two or three dimensions, (a) alone says N/T can't stay bounded, however modes fill, empty, saturate, wander or remember. I went through memory, bursts, noise with long correlations, wandering rates and mixtures of laws, on paper. None helps, because (iii) fixes the level at the end of *every* run. The one thing you can't tell from (a) is whether the particles come from switching.

**Repair text for the README** (replace "If each mode also fills steadily ..."):

> *In two and three dimensions the number made per unit time therefore grows without limit as the run gets longer. That counts particles made by switching on and off. If instead the response of single particles (boson one-point responses) is the same for cells placed anywhere in the run, each mode k fills in proportion to T/E, and that isn't switching. Then the rate is infinite in every dimension.*

**Repair text for Theorem 2(b):**

> Suppose that n_T(k) <= R(k) T + e(k) for every T, with e at most mu/4 on average over each Λg and Λh. Then ∫ d^dk/(2 pi)^d R(k) is infinite for every d >= 1. *R bounds how fast a mode fills. It equals the long-run rate only if modes never fill up. Fermion modes always do. Bosons can too, and then the average rate can be finite in one dimension.*

Change the table row to "PROVED: no finite R". Mark the claim "the steady rate is infinite in every dimension" FALSE without that rider. **Move Proposition 5 forward.** For one-point responses it needs no steadiness and no guess about switching.

**What stays open.** For boson pairs whose response holds at every place in the run, can n(k) stay bounded? (iii)'s heat condition won't settle it [mine]. In a model of separate modes, take M cells in a row sharing h, a flash with v = O/M + e^{iu} Σψ_b/√M, and squeezing of h with Σg_b/√M such that <aa> = rM². Every cell responds with r, the heat in each g_b is about r, and n_h is about r, whatever M is. The heat in h does grow with M.

## 3. Lemma 1

- **Signs and order: right.** I rebuilt the blocks. R = L(|v><u|) sits at the lower left, and the transpose moves it to the upper right. (1) and (2) both follow.
- **Unbounded operators: fine for this use.** Define <u|L*(B⁺A)|v> as Tr(A R B⁺). It's a product of two Hilbert-Schmidt operators if the right side is finite. Add that definition. Normality on finitely many packets is all that's used, so an infinite total number does no harm.
- **Credit: right.** Verch and Werner's Definition 3.1 is Σ ω(A_β A_α* B_α* B_β) >= 0. With the page's choice, the 2 × 2 matrix is <ζ_β|L*(B_α* B_β)|ζ_α>, and its determinant is (1). Their Lemma 3.5 is the same thing in matrix form. Cite it too.
- **Fermion pairs: right, with one line missing.** Y is even, so psi and O have the same parity, and an ordinary qubit helper is legal. A and B are odd, but every product used is even. *Add:* "Extend the state by zero on odd operators. It stays positive, and so does its partial transpose."
- **Single fermions: the row is empty.** <O|L*(a_h)|psi> links states of opposite parity. No qubit can be entangled that way. With a fermion helper, a mixture of products of legal states has <a_h c> = 0, so a law that can't entangle has r = 0. **Write "one-point responses of bosons" everywhere.** That's the a_h and a_h⁺ rows, Theorem 1, section 5 and the README table.

**r² <= n(1 - n) for fermion pairs, PROVED [mine].** Let x = <a_h⁺a_h>_O and y = <a_g⁺a_g>_psi. With A = a_h, B = a_g⁺, (1) gives r² <= x(1 - y). Write Y = -a_h a_g. With A = a_g, B = a_h⁺, (2) gives r² <= (1 - x) y. If y >= x the first is at most x(1 - x). If y <= x the second is. ∎ A convex solver meets it to five figures at x = 0.02, 0.2, 0.35, 0.5 and 0.7.

## 4. Lemma 2

I rederived it by fixing k and adding up over boosts and turns, not by a test function. At a single momentum q = 0 it's an identity: dM = cosh η × (volume of velocity space), and both sides equal (2 pi)^d m^{-d} N. For other packets my direct sums give F between 0 and 0.93 of the bound, for d = 1, 2, 3, m = 0 and 1, and |k| from 0.5 to 100. The Jacobian k_z, the factor |k|^{d-2} and V_1 = 1 are right. A singular n(k) is fine, because F is continuous.

**Changes:**

1. **One dimension, no mass.** If g and h move in opposite ways, no axis works. The count then fails: n = mu for |k| < 2 and zero above gives n_g + n_h >= mu at *every* boost, with a finite density (`count_and_fermions.py`). The page admits d >= 2 in one place, but the table, Theorem 2 and "every dimension" don't. *Write:* "m > 0, or d >= 2, or both packets moving the same way."
2. **"Cut both into small pieces" doesn't work from (iii) alone.** Which piece responds can depend on the boost, and a piece's excess heat isn't bounded by the whole packet's. Drop the argument. Put the supports into (iii).
3. **Spin.** Boosts mix spin states. *Add:* "For a field with spin, n(k) is the sum over spins. The packet's occupation is then at most ∫dmu |h(Λ⁻¹k)|² n(k), and nothing changes."
4. "Checks F at every momentum" should be "at 60 bins of momentum up to 60 m".

## 5. Assumption (iii) and Theorem 1

- **Not circular.** (iii) speaks of a change, and never of the vacuum's own occupation. Without "can't entangle" it holds for a dark law (two equal fields that mix). Section 7 shows that it can hold with "can't entangle".
- **The table: every row is right,** with d for g or h as stated, and (3) and (4) follow for every boson pair. The rows with a_g⁺a_h⁺ need g and h swapped, as the page says.
- **Overlap of g and h does no harm.** Only a_g a_g⁺ = 1 + a_g⁺a_g is used, for one packet. g = h is allowed.
- **"The same to every observer" is more than (iii) says, and less.** (iii) needs one cell, a floor on r and a ceiling on d. That's weaker, which is good. Say so.

**Repair text for (iii):**

> **(iii)** There's one cell c, with r > 0 and d finite, and a time t_0. Its packets are continuous with compact support. If m = 0, there's an axis z such that both supports stay away from a cone round -z. For every T and every boosted, turned cell Λc with gamma t_0 <= T, some shift in time puts Λc in the slab with response at least r and excess heat at most d.

**A stronger remark on 2(a) [mine].** A cell that doesn't fit usually still responds, with r about T/gamma: the page's own table shows it (0.054, 0.108, 0.216). Put that in Theorem 3's first line. The sum over boosts of (T/gamma)² diverges for d >= 2. So such a law makes an *infinite* density after a run of any length. **Smooth switching doesn't help.** With a sin² window of length 32 the density below K is 7.6, 92, 933 and 9,345 for K = 32 to 32,000. So:

- Section 5's "a sharp slab makes an infinite density at any T" should read "any switching, however smooth".
- "Density/T³" in sections 6 and 7 is the density *with |k| < T*. Say so in the text, not only in the scripts.

## 6. Theorem 3

(7) is right. (1 + n_2 + d)/(1 + d) <= 1 + n_2, then split at n_2 = 1. The powers are right: a > d - 1 for number and a > d for energy. R is again the ceiling, not the long-run rate, and e = 0 is a strong assumption. State both beside the README's "must be finite".

## 7. The rest

- **Edges, late responses, drag:** right. A_c is absolutely integrable in section 7's example, because a smooth spread of masses makes <O|T_2(x)|psi> fall fast in every direction. For a single mass equal to m it isn't. Say that this rules out an ordinary field mixing with one of equal mass.
- **Lemma 4:** the algebra is right. But section 1 says that species 2 "needn't be free", and asks only for a vacuum and a group action. Reeh-Schlieder also needs local fields or local algebras and positive energy. *Add:* "In this section species 2 is a quantum field theory with local algebras and positive energy." Fewster and Rejzner's Theorem 26 is quoted correctly.
- **"The pull of a planet has a shadow in empty space":** cut it. The next paragraph says the shadow may be an edge effect.
- **Section 7's example:** legal, can't entangle, causal, local. J's parts commute, so there's a joint probability for its values, and the map is "measure, then push". I rederived n(k), its limit pi c² rho(m²) T/E, and the pair numbers. For pairs, d = c² N_g holds up to edges.
- **Proposition 5:** right, including the grid argument for fermions. The sum's last part is positive by complete positivity, and the entrywise product bound holds. (8) is an equality in the example with T for T/2, as claimed: I checked it by hand.
- **Quotes:** Myrvold's "cannot be kept finite" and Piccione's "either zero or infinite" are right. Myrvold cites Pearle's papers of 1999 and 2015 there. The README says "known since 1990", but the page hasn't opened the 1990 source. Write "known since at least 1999", or open it.
- **Section 11, and "What it says about gravity" in the README:** add "in two or more dimensions, counting particles made by switching".

## 8. The claim to add: classical gravity and two species

> *"A theory in which gravity is a classical field that each kind of matter couples to locally (a classical record plus noise, linear in the quantum state) can't entangle two species, provided matter has no other direct link between species."*

**FALSE as worded.** The trouble is the *shared loss of coherence*. If the field responds to the total, T_1 + T_2, it can watch the sum without watching either part. That's one joint measurement on both species, even at a single point.

**A small exact example [mine]** (`hybrid_two_species.py`). Two oscillators each couple to one classical oscillator and never to each other. The noise is the least the rules allow. The two species entangle, *even after the classical field is forgotten*: least partial-transpose eigenvalue -0.054 at the first setting tried, and -0.72 in a search. The map from species 2 to species 1 also entangles a helper (-0.22), so assumption (i) fails. If each species loses coherence on its own, 40,000 random settings give no violation.

**It's known for separate masses.** [2411.02287](https://arxiv.org/abs/2411.02287): the Diósi-Penrose model "can entangle". [2501.16253](https://arxiv.org/abs/2501.16253) puts it down to "some underlying non-locality". [2612.39828](https://arxiv.org/abs/2612.39828), section V: the measurement is "generically of the form Z_A + Z_B" when the kernel is non-local and the noise least, while a theory with diagonal D_0, D_1 and D_2 "does not generate entanglement". [2302.07283](https://arxiv.org/abs/2302.07283), equations 28 to 30, prove no entangling between two separate *regions*, if the action splits into a part for each.

**What's different for species:** two species fill the same space. So a noise kernel that's perfectly local, δ(x - y), still has a cross term T_1(x) T_2(x). "Local" isn't enough here. *I searched only these papers for that point.*

**What's true [mine; the diagonal, continuous case is close to 2612.39828 and 2302.07283].** Take the general memoryless classical-quantum law ([2203.01332](https://arxiv.org/abs/2203.01332), equation 6), with rates W^{μν}(z|z') and operators 1, L_a (species 1 only) and M_b (species 2 only). If

1. W has no entries between the L's and the M's (**no shared loss of coherence**)
2. the Hamiltonian is H_1(z) + H_2(z)
3. the species and the field start uncorrelated

then the law never entangles species 1 with species 2 plus any helper, even if you know the field's whole history.

*Proof.* For a step from z' to z, W has w = W^{00} in the corner, rows u and v beside it, and blocks A and B with nothing between them. W >= 0 means w >= uA⁻¹u⁺ + vB⁻¹v⁺ (pseudo-inverses if needed). So w splits as w_1 + w_2, and W is a sum of two positive matrices. One holds only 1 and the L's, the other only 1 and the M's. Every jump then acts on one species. What happens between jumps is generated by a species-1 term plus a species-2 term. So each history acts by a product operator. The continuous case is the limit: D_2 >= Σ_i D_1^i (D_0^{ii})⁻¹ D_1^{i⁺} splits the field's noise in two, one part for each species' own record. ∎

**Correlated noise.** Two kinds need telling apart.

- *Random pushes shared by both species:* harmless. For each value of the random force, the species evolve separately. Its shared dephasing can be added on top of a law obeying 1 to 3.
- *Shared loss of coherence because the field watches the sum:* harmful, unless there's enough extra noise. For Hermitian couplings with real coefficients, the partial transpose flips the sign of the cross terms in D_0. So the law passes our test (i) if the trade-off still holds *with that sign flipped*. (Proved as a sufficient condition. Not shown to be necessary.)

**Memory:** the proof covers it only if each history still acts by a product operator. Assume that directly.

**Two more cautions.** In gravity the field is tied to matter at the start by a constraint, so assumption 3 isn't automatic. And even then the theorem needs (ii) and (iii) as well.

**Repair text:**

> *A classical field satisfies (i) if, for each history of the field, each species evolves by its own operation. For memoryless classical-quantum laws that holds when the species start uncorrelated with the field and each other, have no direct link, and don't share their loss of coherence. Shared random pushes are allowed. It isn't automatic: a field that responds only to the total stress, with the least noise, can entangle two species, just as the Diósi-Penrose model can entangle two masses. For those models our theorem says nothing.*

## 9. Wording, and what a reader would trip over

- **Title and first line:** "glows without limit" is right for the number made in d >= 2 as T grows. Say "number", and say that switching counts.
- README, assumption 3 asks for "every packet". The theorem needs one cell. Use the weaker one.
- README, "Nothing is assumed about the noise": for boson pairs, the extra heat *is* noise. Write "about the vacuum's own noise".
- README, "Mass isn't needed": add "in two or more dimensions".
- README, "adding little" hides the key number, mu/4. Give it.
- PROOF, section 2 uses g and h with swapped roles in three rows. A column "whose heat" would help.
- PROOF, "cell", "slab", "edges" and "layer" come thick and fast. One picture of a boosted cell in a slab would replace a page.
- "PROVED" on Theorem 2(b) next to "in any dimension" will be read as the FALSE claim in section 2 above.
- PROOF, section 8, "Those are the ones that a law running steadily in time has": true at weak coupling only. Say so.

## 10. The statement I'd let into print

> **Theorem.** Let species 1 be a free field in d space dimensions, with mass m > 0, or with m = 0 and d >= 2. Let it start in its vacuum, and let L_T be the map from the initial state of species 2 to the state of species 1 after a time T. Suppose that (i) L_T is linear, completely positive and trace-preserving, and its output has a positive partial transpose with any qubit that starts entangled with species 2; (ii) L_T commutes with shifts in space, and species 2's vacuum doesn't change under them; (iii) as in section 5 above. Then the number of species-1 particles made from the joint vacuum, per unit volume, is at least C(T² - t_0²)^{d/2}, with C > 0 given by r, d and the packets. For d >= 2 the number made per unit time is therefore unbounded as T grows. *The count includes particles made by switching the interaction on and off.*
>
> **Proposition.** For bosons, suppose that a one-point response is the same for cells placed at every time in half of the run, for every boost and turn that fits, and that species 2's state has a bounded density in energy and momentum. Then n(k) >= const × T/E(k) for E up to const × T, so no finite steady rate is possible in any dimension. *(Proposition 5's proof. I checked it, but no second referee has.)*

