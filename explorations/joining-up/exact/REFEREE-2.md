# Second referee's report: the parts nobody else had checked

**27 December 2026. One AI referee, who wrote none of this. No specialist has checked it.** I read [PROOF](PROOF.md) and formed a view, then read [the first report](REFEREE.md). My code is in [referee-2-code](referee-2-code). **Anything marked [mine] is a new argument that nobody has refereed.**

## 1. Verdicts, worst first

| Item | Verdict |
| --- | --- |
| Section 9's pair model, as printed | **FALSE.** The phase has the wrong sign, and every cell's response is exactly zero. One sign repairs it |
| The same model, repaired | **STANDS WITH CHANGES.** It's legal, and it can't entangle. It refutes a mode-by-mode statement, not one about fields |
| Section 4: "For pairs of bosons this is FALSE in general" | **CAN'T TELL.** Nobody has a law of fields that does it. Say "open for fields" |
| "Switching can't fake it", "Turning the law on and off ... can't explain" it | **FALSE as worded.** A law with memory can make every particle at switch-off |
| Proposition 5 | **STANDS WITH CHANGES.** The proof is right. But the assumption is an exact equality, and section 7's own example doesn't meet it in any finite run |
| The Corollary | **STANDS WITH CHANGES.** The number is right. It needs c to be continuous |
| Leaky bosons: finite N/T in 1 dimension | **STANDS.** Reproduced by another method, and the limit is exact |
| Proposition 6 | **STANDS WITH CHANGES.** The proof is right. The many-level helper isn't in the statement |
| Section 12: the sufficient condition | **STANDS**, read for each jump z' → z. As "no shared loss of coherence" it's **FALSE** |
| Its proof | **STANDS WITH CHANGES.** The pseudo-inverse step is right for z ≠ z'. The continuous limit is only asserted. A shorter proof below covers both |
| "The referee's argument", with no earlier credit | **Partly KNOWN.** The continuous two-qubit case is in 2612.39828, and the core idea is in 2302.07283 |
| A field that watches T_1 + T_2 can entangle | **STANDS.** So does "(i) itself fails", with species 1 in its vacuum, and one qubit is enough |
| Quotes in section 12 | **Accurate.** I opened all five papers |

**Bar.** Nothing here meets the project's bar.

## 2. Proposition 5

**The proof.** I redid each step.

- (1) with B = 1 gives |<O|D(a_h)|chi>|² <= n_h for every unit chi, so ‖J_h‖² <= n_h. Right.
- The measure of <chi|psi_b> in energy and momentum obeys |f|² <= w_max w_chi. A singular part of chi does no harm, because psi has none. The bound doesn't change under boosts, since d^{d+1}p doesn't. Right.
- Parseval gives ∫d^dx |∫dmu h* c e^{ik·x}|² = ∫dmu |h c|²/(2E). So (8) has the right powers of 2 pi.
- "It holds for all h" gives n_T(k) for almost every k. That's a valid way from packets to a fixed k, except on a set of measure zero.
- Section 7's equality, pi c² rho(m²) T/E, follows by hand.

**The gap: "suppose that this holds".** The formula ∫dmu h* c is asked for *exactly*, in half of a finite run. In section 7's example it's never exact. <O|T_2(x)|psi> has positive energy, so it can't vanish outside the slab. My numbers: the response falls short by 0.38, 0.12, 0.04 and 0.005 (out of 1.46) at 5, 10, 20 and 40 from the end. So as written, the proposition doesn't cover the example that's said to meet it.

**Repair [mine].** The assumption isn't needed. By (ii), a shift in space only adds a phase. So for any psi and any run, the response to the copy put at time t is ∫dmu h* c_T(k; t, Λ) e^{-ik·x}, *exactly*. The same proof then gives:

> **Proposition 5.** Assume (i) and (ii), and let psi's distribution in energy and momentum have a density at most w_max. Write the response to psi, moved by Λ and put at time t and place x, as ∫dmu h* c_T(k; t, Λ) e^{-ik·x}. Then for almost every k
>
> n_T(k) >= ∫dt |c_T(k; t, Λ)|² / [2E_k (2 pi)^{d+1} w_max].  (8)
>
> In particular, if |c_T(k; t, Λ)| >= |c(Λ⁻¹k)|/2 for all t in half of the run, then n_T(k) >= (T/8) |c(Λ⁻¹k)|²/[2E_k (2 pi)^{d+1} w_max].

It needs no covariance, and it explains the other cases too. A leaky law has c_T falling as e^{-κ(T-t)/2E}, so the integral stops growing, and so may n. In section 7's example, for the slow part of the glow (the term with E - E_s), it's an equality when psi's density is flat wherever rho isn't zero. That's by hand, leak included.

*Say as well:* a one-particle state of a single mass has no such density, so w_max is infinite there. psi needs a spread of masses, or several particles.

## 3. The Corollary

**Tried and survived.** For fixed k, one Λ serves every T >= gamma t_0. The constant over E_k is the same for all k, because c(Λ⁻¹k) = c(q). The sum over |k| < K gives K^{d-1}, and log K for d = 1. Every K is allowed, so N_T/T has no limit in 1 dimension either. The massless case in 1 dimension is handled. Fast or slow k just wait longer.

**Change 1.** "Every momentum" needs c to be continuous at q. Then one Λ serves a whole neighbourhood of k, the same for every T, and countably many of these cover momentum space.

**Change 2: switching.** (i) to (iii) and Proposition 5 speak only of the map from start to finish. *Counterexample [mine]:* take section 7's law. Let nature store the classical record J, leave species 1 alone, and at the last instant apply the whole push. L_T is the same map. So every assumption holds, (8) holds, and n_T grows as T. Yet no particle exists until switch-off. This needs memory, which section 1 allows. So the end-to-end map can't tell a glow from a stored burst.

**Repair text.** Replace "Turning the law on and off at fixed K can't explain a number that keeps growing with T at every momentum" by:

> *An edge effect whose size at each momentum stays bounded as T grows can't explain this. A law with memory could: it could store everything and release it at the end. Our assumptions are about the map from start to finish, so they can't tell when the particles were made. N_T/T grows without limit either way.*

In the table, "Switching can't fake it" should be "A switching effect that stays bounded at each momentum can't fake it". In section 13, "a long-run rate" should be "a long-run rate, N_T/T at the end of ever longer runs".

> **Corollary.** Suppose also that c is continuous, c(q) ≠ 0, and the lower bound on c_T holds for every Λ with gamma t_0 <= T. Then there's a constant C > 0 such that, for almost every k (on q's side if d = 1 and m = 0), n_T(k) >= C T/E_k once T >= gamma(k) t_0. So N_T/T grows without limit, in every dimension.

## 4. Leaky bosons

`leaky_bosons.py` uses closed forms in energy, keeps both frequency terms, and takes packets with *compact* support, as (iii) asks. The author's were Gaussian.

| T | 30 | 100 | 300 | 1,000 | 3,000 | limit |
| --- | --- | --- | --- | --- | --- | --- |
| N/T, κ = 0.5 | 0.02618 | 0.02623 | 0.02623 | 0.02622 | 0.02622 | **0.02622** |
| N/T, no leak | 0.0992 | 0.1389 | 0.1752 | 0.2151 | 0.2515 | none |

- **The limit is exact [mine].** With E = xT, N/T → (c²/pi) ∫dx ∫ds rho(s) |1 - e^{(iδ-κ)/2x}|²/(δ² + κ²), δ = m² - s. It's finite. So this isn't only a number seen at large T.
- **(i) and (ii):** the solution is (leaked start) + (vacuum noise) + (a number read off J). That's "measure, then push", so it's legal and can't entangle. The leak rate depends on |k| alone.
- **(iii):** a compact cell 6 gamma before the end responds with 0.257 to 0.283 in a run of 12 gamma, and 0.290 to 0.295 in a run of 100 gamma, at boosts from 1 to 3,000. So t_0 = 12 works. At 60 gamma it's 0.002.

No change needed.

## 5. Proposition 6

**The proof is right.** I checked the order in the list inequality, both entrywise products, the diagonals (n_{Λg} doesn't change under shifts in space *or* time), the average over the lattice's start, and (10).

**Changes**

1. **The helper.** (i) asks only about one qubit. (9) uses one helper level per cell. So add to the statement: *"Assume that L_T can't entangle a helper of any size."* The same goes for the fermion pairs. The table should say so.
2. S must be the same for every T, as well as every boost.
3. The assumption is again an exact equality. Use c_T(k; t, Λ), as in section 2.
4. (10) bounds a *product*, n_h [G(1 + n_g) + S]. So the table's "makes modes fill at least as the square root of T" should be "makes the fuller of the two packets fill at least as the square root of T".

## 6. The pair model

**The sign.** The page has v = sqrt(q) O + e^{iu} sqrt(p) psi and <a_g a_h> = e^{-iu} sqrt(n(n+1)). Then <O|L*(a_g a_h)|psi> is the average of <O|v><v|psi><a_g a_h>, which goes as e^{-iu} e^{-iu}. Over three even angles that's **zero.** I built the channel in Fock space for M = 2, 3 and 4: as printed the response is 0.0000, and with e^{+iu} it's 0.3000 in every cell. The script's "direct check" multiplies sizes and never uses the phase, so it couldn't notice.

**Repair text:** "<a_g a_h> = e^{+iu} sqrt(n(n+1))".

**With that sign, it stands as a model of modes.**

- *Legal:* the effects add up to at most M²q (0.5 here). The rest is "do nothing".
- *Can't entangle:* every Kraus operator is a product.
- *Numbers:* n_h, r, zero heat in the cell's own modes, and zero terms between cells are all confirmed. It meets (10) with S = 0, up to a constant, so (10) can't be improved.
- *Shifts:* the page claims none. On a ring of modes it commutes with (i, j) → (i + a, j + b) [mine]. That isn't (ii), which is about fields.

**What it doesn't show.** The zero heat has a cause that the page leaves out. In the state psi_ij, *every other cell stops firing.* The modes that cell ij doesn't touch lose their whole glow, M q n each. So putting one quantum in one place turns off the vacuum's bursts everywhere, however far. No law built from separate places does that.

**With separate cells the growth is linear [mine].** Let each cell be its own system, let the vacuum be a product over cells, and let the pushes from different cells add up independently. Then n_h = Σ n_h(cell), and other cells don't react to psi_ij. So d is that cell's own excess heat, and (4) holds cell by cell: n_h(cell) + n_g(cell) >= mu(r, d). Adding up, the average mode has n >= M mu/2, in proportion to M. So the square root needs either distant cells that know about each other, memory, or heat that grows. *This covers additive, independent cells only. The question for fields stays OPEN.*

**Repair text for section 4** (in place of "For pairs of bosons this is FALSE in general"):

> *For pairs of bosons this proof doesn't carry over. What we can prove is Proposition 6. The step from "every cell responds, with no extra heat" to "each mode fills in proportion to T" is FALSE in a model of separate modes (section 9). In that model a quantum in one cell switches off the bursts in all the others, and the law depends on the length of the run. For a law of fields the question is open.*

**Repair text for the table:** "'A pair response in every cell, with no extra heat, forces a steady long-run rate': **FALSE** for separate modes. OPEN for fields." Change the heading "a counterexample to a steady rate" to "a counterexample for separate modes".

## 7. Section 12: the sufficient condition

**Tried to break it.** 60 random laws that pass (two qubits, a helper, a field with three values) never entangled anything, with the field's end value known or not. 60 laws whose jumps act on L + M did.

**The pseudo-inverse step is right for z ≠ z'.** W >= 0 puts u in the range of A and v in the range of B. The inverse of a block-diagonal matrix is block-diagonal, so w >= uA⁻¹u⁺ + vB⁻¹v⁺. Both parts are positive, zero modes included (4,000 random cases). With infinitely many operators, use w_1 = sup |u·f|²/(f⁺Af), and pseudo-inverses aren't needed.

**For z = z' it isn't true as written.** There, positivity doesn't tie u to A: a Hamiltonian linear in L has u ≠ 0 with A = 0. 2203.01332 says so below its equation 8. No harm comes of it, since that part is a Hamiltonian for one species. The proof should say it.

**The heading is wrong: "no shared loss of coherence" isn't enough [mine].** The condition must hold for *each* jump z' → z. The loss of coherence adds up over z, and shared parts can cancel. *Counterexample:* two qubits start in |00>. With equal rates the field jumps to z = 1 with a_1⁺ + a_2⁺, or to z = 2 with a_1⁺ - a_2⁺. The total loss of coherence is exactly that of separate a_1⁺ and a_2⁺, with nothing shared. Yet each outcome leaves a Bell state. Then let H_1(z) turn qubit 1 when z = 2. The final state is a Bell state *with the field forgotten* (least eigenvalue -0.5).

**It isn't necessary either,** and the page's own bullet shows it. Random pushes shared by both species *do* give W entries between L and M, once the pushes are averaged over. So the bullet contradicts condition 1, unless the pushes count as part of the field.

**The continuous limit.** "Take the limit" isn't a proof. It does go through [mine]:

> *Proof.* W splits into W_1 + W_2, each legal by itself. For jumps that's the corner argument. For continuous noise D_0 is block-diagonal, so D_2 >= Σ_i D_1^i (D_0^i)⁻¹ (D_1^i)⁺, and D_2 splits the same way. Anything left over is classical noise, and goes in either part. So the generator is G = G_1 + G_2, where G_i is a legal classical-quantum law for the field and species i alone, with H_i in it. By Trotter's formula, the law is the limit of many short steps, e^{sG_1} and e^{sG_2} in turn. Each step maps ρ(z') to a sum of (a completely positive map on one species) applied to ρ(z'). So if ρ(z') is separable for every z', then ρ(z) is too. Separable states form a closed set, so the limit is separable. Reading z along the way changes nothing. ∎

It needs a generator for which Trotter's formula holds. Bounded rates and finite systems are fine. **For quantum fields, with their divergences, it's a formal argument, and the page should say so.** It also weakens condition 3: it's enough that species 1 is separable from species 2 plus the helper *for each value of the field*.

**Repair text for the conditions:**

> 1. for every pair z', z, W^{μν}(z|z') has no entries between the L's and the M's, and no operator acts on both species. *(No shared loss of coherence in total isn't enough.)*
> 2. the Hamiltonian is H_1(z) + H_2(z)
> 3. for each value of the field, species 1 starts separable from species 2 and the helper.
>
> *Random pushes shared by both species, made at a rate that doesn't depend on their state, can be added. They aren't covered by condition 1, but for each value of the push the species evolve separately.*

## 8. Is it already published? Partly

I opened the page's five papers, plus [2611.05044](https://arxiv.org/abs/2611.05044), and ran three web searches on 27 December 2026. *That isn't a full search.*

- **[2302.07283](https://arxiv.org/abs/2302.07283), equations 28 to 30.** If the action splits, each field history acts by L_A ⊗ L_B, "a statistical mixture of product states, which is a separable state". That's the heart of section 12's proof. They write it for regions. Nothing in the algebra depends on that.
- **[2612.39828](https://arxiv.org/abs/2612.39828)** has more than the page says. Equation 16: for a classical field, the rate of entangling two qubits *with the field known* is at most 2|(D_0)_AB|. So no shared loss of coherence means none, even with the field known. That's the page's result for continuous noise and two qubits. Its equation D12 is a *weaker* condition that still suffices: a diagonal M with D_0 - M >= 0 and [[M, D_1ᵀ], [D_1, D_2]] >= 0. It allows shared classical noise.
- **2611.05044** gives an exact test for a two-qubit law with the field forgotten: separable if and only if λ² + Γ_AB² <= Γ_A Γ_B.
- We found no earlier statement of the version with jumps, or of the point that two *species* share a cross term T_1(x) T_2(x) even with a perfectly local kernel.

**Repair text for the credit:** "*The argument is close to known ones. Oppenheim and Weller-Davies have the step from product operators to no entangling, for two regions. Layton and Panella have the continuous case for two qubits (equation 16), and a weaker condition that's still enough (D12). What we add is the general memoryless law, with jumps, any helper, and two species in the same place.*"

**The quotes** ("can entangle", "some underlying non-locality", "generically of the form", "a local classical theory does not generate entanglement") are word for word, and fair. 2203.01332's equation 6 is as described. The three quotes in section 10 (Myrvold, Piccione, Pearle) are right too.

## 9. The field that watches the total

- My exact solution gives 0.4728 and 0.8722, the page's numbers. With the field's path known they're 0.3369 and 0.5918 (0.5 is the line).
- **"(i) itself fails" is right, but the evidence was thin.** At the page's own setting the map from species 2 to 1 passes the helper test. The first report's failing case came from a search that also squeezed species 1 at the start, while section 1 starts it in its vacuum. I searched with the vacuum and found a failure: least symplectic value 0.473, 0.410 and 0.371 for helper squeezing 0.3, 0.8 and 1.5 (`helper_search.py`, `classical_fields.py`). With separate losses no failure turned up.
- **One qubit is enough [mine].** Take B = 1, u = |0>, v = |1> of species 2's oscillator in any squeezed basis, and A linear in species 1's q and p. Then (1) *is* the condition Y + iJ + iXJXᵀ >= 0. So wherever the Gaussian test fails, (i) fails as written.

**Add:** "at some settings", since most settings pass.

## 10. What a paper could safely print

1. The leaky-boson example, as it is.
2. Proposition 5 in the form of my section 2, and the Corollary in the form of section 3, *after a fresh check of the new wording.* Never "switching can't fake it".
3. Proposition 6, with the helper of any size in the statement.
4. The pair model, with the sign repaired, as "a model of separate modes", with its nonlocal switch-off stated.
5. The counterexample with T_1 + T_2.
6. Section 12's condition, stated for each jump, with the credits above, and as a formal argument for fields.

**Not to be printed:** "FALSE in general" for boson pairs, "switching can't fake it", and "no shared loss of coherence" as the condition.
