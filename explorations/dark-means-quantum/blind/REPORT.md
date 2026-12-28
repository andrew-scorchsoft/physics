# Blind solver's report

28 December 2026 · Claude Opus 5.6, working only from `QUESTION.md`. **Nobody has refereed this.**

## Verdicts

| Reading | Is L forced to be the graviton law, joint kicks included? | Status |
|---|---|---|
| **(A)** every average, both species | Yes, but it's trivial. The averages of all joint observables *are* L. No physics is used. | PROVED |
| **(B)** every one-species average, every joint input | **Yes, and for an unexpectedly cheap reason.** You don't need to assume that L is dark or causal, or that kicks are linear in T. Complete positivity is enough, because the graviton law's own one-species averages only ever take energy out of matter. | PROVED for bounded kicks. The field theory version is formal (domains and infinite volume not controlled). |
| **(C)** pulls and drags, F_ij | **Yes**, if "the average force is φ_i = Σ F_ij∗T_j" means that's *all* the average force, and "dark" covers something that can be excited. **No**, if it only fixes the T–T part of the force: extra dark channels, joint ones included, can be added. | PROVED (formal) with the listed assumptions. The counterexample to the loose version is explicit. |
| **(D)** slow matter, static fields only | **No.** A massless quantum scalar coupled to the trace of T, or any mix of it with gravitons, gives the same Newtonian pull and is just as dark. But the slow-matter part of the joint law *is* forced, and some quantum emission can't be avoided. | FALSE as a claim about the whole law. The weaker statements are PROVED (formal). |

**Is a dark causal law always what some quantum field in its vacuum would give?** Yes for every law whose kicks are linear in local fields (joint products at one point count as local fields): Theorem 3. For arbitrary non-local kicks it's a CONJECTURE, supported by Lemma 4.

So the only laws I could build that aren't the graviton law are still those of a *quantum* field in its vacuum. I found no exactly dark, causal law that isn't.

## Notation

- L(ρ) = Σ V_a ρ V_a† − Kρ − ρK†, with K = ½ΣV_a†V_a + iH and H Hermitian. A constant can be moved from V_a into H.
- L† is L acting on observables.
- I write the graviton law's kicks as V = Σ_b A_b ⊗ k_b + Σ_c B_c ⊗ l_c. Here A_b acts on species 1, B_c on species 2, and k_b, l_c are vectors in the label space of a. The overlaps M_bc = ⟨k_b, l_c⟩ carry the correlation between the two species' kicks. For gravitons A_b = T_1(k), B_c = T_2(k) and the overlap is full.
- In the graviton law, a kick emits a real graviton, so each A_b and B_c strictly lowers the energy of its own species. I call that "one-sided".

**Lemma 0 (PROVED).** If a pure state Φ is dark then V_aΦ = c_aΦ for every a. *Proof.* Put P = |Φ⟩⟨Φ|. Sandwich L(P) = 0 between 1−P on both sides: Σ (1−P)V_a P V_a†(1−P) = 0. It's a sum of positive terms, so each is zero. ∎

## Reading (A)

L is linear and Tr[O L(ρ)] is given for all O and ρ, so L is given. That's all there is to it.

## Reading (B)

**Theorem 1.** Let L be as above, with {1, A_b} linearly independent, {1, B_c} linearly independent, and at least one species, say 2, one-sided (each B_c lowers the energy of species 2). Let L′ be any completely positive, probability-keeping generator with Tr_2 L′(ρ) = Tr_2 L(ρ) and Tr_1 L′(ρ) = Tr_1 L(ρ) for every joint ρ. Then L′ = L.

Nothing is assumed about the kicks of L′. They may be joint, non-linear, non-local or unitary.

*Proof.*

**Step 1, the kicks of L′ contain at most one power of each A_b.** For X, Y observables of species 1, the combination L†(X†Y) − L†(X†)Y − X†L†(Y) equals Σ_a [V_a, X]†[V_a, Y]. By assumption it's the same for L′. So the map

  U: [V, X]ψ → [V′, X]ψ, for all X on species 1 and all ψ,

is well defined and keeps lengths. Since Z[V,X] = [V,ZX] − [V,Z]X, the span of such vectors is carried into itself by species-1 operators Z, and U commutes with them. For L, [V,X] = Σ_b[A_b,X]⊗k_b also commutes with species-2 operators, so the span is H_1⊗H_2⊗(label space); it's all of the label space of the k_b because the A_b and 1 are independent. So U is an isometry W acting on species 2 and the label only, and [V′ − WΣA_b k_b, X] = 0 for all X. Therefore

  V′ = Σ_b A_b ⊗ W_b + 1 ⊗ B′, with W_b†W_b′ = ⟨k_b,k_b′⟩.  (1)

**Step 2, no non-linear joint kicks.** Doing the same with the species swapped shows V′ lies in the span of {1, B_c} on species 2. So W_b = s_b + X_b with s_b a constant vector and X_b = Σ_c B_c ⊗ x_bc. Take any unit combination of the b's, and call it b. Then (1) reads

  X†X + Y + Y† = 1 − |s|², Y = Σ_c B_c⟨s, x_c⟩.  (2)

Y lowers energy. On the lowest-energy state of species 2 (which B_c kills), (2) gives |s| = 1. Now let ψ be any state with energy spread less than the smallest energy step of the B_c. Then ⟨ψ,Yψ⟩ = 0, so ‖Xψ‖² = 0. Such ψ span the space, so X = 0. (If steps go down to zero, as they do for gravitons, split a state of energy range R into R/δ windows: ‖X‖² ≤ 2(R/δ)‖Y_{<δ}‖, where Y_{<δ} is the part with steps under δ. This goes to 0 if ‖Y_{<δ}‖ = o(δ). For gravitons Y_{<δ} = ∫_{k<δ}d³k k^{-1/2} y(k)T(k) with y square-integrable, so Cauchy–Schwarz gives δ × ‖y restricted to k<δ‖ = o(δ), before any suppression from T. That's an estimate, not a controlled bound, as T is unbounded.)

So V′ = Σ A_b k′_b + Σ B_c l′_c, with the same single-species overlaps as L. Only the cross overlap M′ can differ.

**Step 3, the cross overlap is fixed.** Put ΔM = M′ − M, ΔH = H′ − H and Z = Σ ΔM*_bc A_b B_c†. Write out L†(X) for X on species 1, then species 2. The two conditions become:

  ½(Z − Z†) − iΔH acts on species 2 only, and ½(Z − Z†) + iΔH acts on species 1 only.

Adding, Z − Z† = a⊗1 + 1⊗b. Z raises the energy of species 2 and Z† lowers it, while a⊗1 leaves it alone. So Z equals the energy-raising part of 1⊗b, which has no species-1 operator in it. As {1, A_b} are independent, ΔM = 0. Then ΔH acts on both one species only and the other only, so it's a constant, and L′ = L. ∎

**What was used.** Complete positivity, and one-sidedness of the *graviton law's* kicks on *one* species. **Not used:** darkness of L′ (it follows), causality, locality of T, linearity in T, shift invariance, a mass gap.

**Where it fails without one-sidedness.** If both species get unitary kicks, separate kicks A and B at equal rates and joint kicks A⊗B at the same rate have identical one-species averages. So (B) isn't trivial like (A). (PROVED, by that example.)

**Finite time windows (formal).** If L is only followed for a finite time, kicks aren't strictly one-sided. Step 2 still works: the vacuum average of (2) gives XΩ = 0 if ⟨T⟩ = 0, and a local operator that kills the vacuum is zero (Reeh–Schlieder, from memory). Step 3 needs the positive- and negative-frequency smearings of T_1T_2 to be independent, which holds for generic timelike momenta. I haven't written this out fully.

## Reading (C)

**Class of laws.** V_a = Σ_I ∫ v_aI(x) O_I(x) with O_I local fields: T_1, T_2, and if you like any other local field of species 1, of species 2, or a product of both *at one point*. K is quadratic in the same fields. Lemma 4 says why same-point products are the only joint non-linear kicks worth allowing. Shift invariance makes the kick kernel

  ΣV_aρV_a† = Σ_IJ ∫∫ w_IJ(x−y) O_J(y) ρ O_I(x), with O_I Hermitian.

Positivity says that w_IJ(p) is a positive matrix-valued measure (Bochner–Schwartz, from memory). I use p for the four-momentum *given up* by matter.

**Lemma 2 (causality fixes K; formal proof).** Let a measurement M act between y (earlier) and x (later). Kicks after a measurement can't change its outcome. The terms that involve both x and y are w Tr[M O(y)ρM†O(x)] from VρV† and −k Tr[O(x)M O(y)ρM†] from K, and they're equal traces. So k = w when x is later than y, and the wrong-order term in K is zero. Hence K = ∫∫ θ(x⁰−y⁰) w_IJ(x−y) O_I(x)O_J(y) + contact terms. For spacelike x−y the order depends on the frame, so Im w = 0 there. Reading off the average force (up to a sign convention) and the double-commutator noise:

  F_IJ(z) = 2θ(z⁰) Im w_IJ(z) + contact, noise N_IJ = Re w_IJ. ∎

(For two different species, K's ordering doesn't matter, as T_1 and T_2 commute. A direct calculation gives Im w_12(z) = ½[F_12(z) − F_21(−z)] with no use of causality.)

So **the averages fix Im w, and Re w (the noise, including the joint kicks) is free until darkness is used.** That's the whole gap.

**Theorem 2.** Suppose:
1. L is in the class above;
2. F_IJ is Einstein's for the T's, and there's no other average force;
3. the listed states are dark, including superpositions of momentum;
4. *no blind spots*: if a component of O_I(p), for p outside the past-pointing "matter gives up energy" cone, kills every listed state, then it's zero.

Then L is the graviton law, joint kicks included.

*Proof.* By Lemma 0, kicks act on each dark state as a number. A kick with p ≠ 0 changes its momentum, so it must kill it. By (4), the diagonal w_II(p) is zero unless p is in the closed forward cone V⁺ (matter gives up P future). p = 0 is ruled out separately below. A positive matrix with a zero on the diagonal has zeros along that row, so |w_IJ(p)|² ≤ w_II(p)w_JJ(p) = 0: **the joint kicks vanish there too.** Now 2i Im w has Fourier transform w_IJ(p) − w_JI(−p). The first term lives in V⁺ and the second in −V⁺. They don't overlap away from p = 0, so

  w_IJ(p) = 1_{V⁺}(p) · FT[2i Im w_IJ] (p),

and Im w comes from F. So w, then K by Lemma 2, are fixed. The graviton law is one solution, so it's the only one. ∎

**p = 0.** A lump of w at exactly p = 0 is a random constant metric over all spacetime. It acts on a particle as v_μν p^μp^ν/E, which isn't constant on the mass shell for any v ≠ 0, so it dephases superpositions of momentum. If only *plane waves* had to be dark, this lump would survive as a counterexample.

**Is "no blind spots" true for T?**
- *p spacelike.* A single particle is kicked elastically, with ⟨p′|T|p⟩ ∝ A(q²)P^μP^ν + C(q²)(q^μq^ν − ηq²). A(0) = 1 and it's analytic near 0, so it can vanish only at isolated q². A kernel sitting exactly on such a shell would slip through. This isn't silly: for a free scalar the trace part is q² − 2m², which vanishes on the spacelike shell q² = 2m². For free fields the operator is then zero, so nothing is lost. For real matter it would need the same zero in every particle and atom. I assume that away.
- *p null or below pair threshold, energy going into matter.* **The vacuum and a structureless particle can't see this at all**: they can't absorb a real graviton. So a thermal graviton bath is dark to first order for the vacuum and for single free particles. It's the *ground-state atoms* that rule it out: for each q some moving atom has an excited state at the right energy. If the matter had no excitable states, and no other inelastic response, L wouldn't notice the difference either.

**What was used.** Darkness: yes, and for the joint kicks darkness of *one* species is enough, since w_11 = 0 already forces w_12 = 0. Positivity: essential. Causality: only to order K within one species, and it's already inside "retarded F". Locality of T: for the class and Lemma 2. Mass gap: not needed, given (4). Lorentz invariance: not needed.

**Dropping each one (PROVED by example).**
- No darkness: add N_IJ = any positive real noise. Same F, different law.
- No positivity: put joint noise at spacelike p with no single-species noise. A particle of one species beside the other's vacuum stays dark, and F is unchanged. But with a particle of *each* species, some outcomes get negative probabilities.
- Nearly dark: with upward or spacelike rates w_ii ≤ ε_i, joint noise can be off by at most √(ε_1ε_2) at each momentum, and that bound can be reached.

**If (C) only fixes the pull between species (F_12 and F_21).** The joint kicks are still forced. Each species' own emission can then be larger than the graviton amount, but not smaller than positivity allows.

### The loose version of (C) fails

Suppose (C) fixes only the T–T force and says nothing of other forces. Couple a massive quantum field χ, in its vacuum, to J(x) = :φ_1²(x)::φ_2²(x):, with strength² of order G. At first order this adds kicks V = ∫e^{ikx}J(x).
- They're joint: J is a product of the two species, not a sum.
- They're causal: J is local and χ is a local field.
- They're dark on every listed state. The vacuum can't emit. A single stable particle or ground-state atom of species 1 could only emit χ by also creating species-2 quanta, which energy and momentum forbid (J is neutral, so the species-1 state left behind can't be lighter).
- F_TT is untouched.

So L isn't the graviton law. (PROVED, formal.) Two remarks. It has extra average forces of its own, so it isn't a counterexample to (B) or strict (C). And it's still a quantum field in its vacuum. If *products* of dark states (a particle of each species) must be dark too, this one is ruled out, because J contains spacelike kicks to each particle. The graviton law does pass that stronger test at first order.

**Lemma 4 (joint non-linear kicks happen at one point; formal proof).** Take V_a = ∫∫ f_a(x,y)O_1(x)O_2(y), and suppose the law can be restricted to any set of kick locations. If x₀ ≠ y₀, one of them, say y₀, isn't in the past of the other. Take A on species 1 just after x₀. The dissipative part gives Σ_a|∫∫f_a[O_1(x),A]O_2(y)|², a sum of positive terms, so H can't cancel it. Acting on species 2 near y₀ to give it a large classical amplitude λ makes this grow like λ² to some power unless f_a = 0 there. But that would be a signal. So f_a(x,y) = 0 for x ≠ y. ∎ This is proved for polynomials in free fields only.

### Theorem 3: dark and causal means a quantum field in its vacuum

For any law in the class that's causal and dark with no blind spots: w is a positive matrix measure on V⁺, and Im w vanishes at spacelike separation. These are the conditions for w to be the two-point function ⟨h_I(x)h_J(y)⟩ of a generalised free field in its vacuum (reconstruction theorem: KNOWN, from memory). By Lemma 2, K is its time-ordered product plus contact terms. So L is exactly what's left after coupling matter by ∫h_I O_I and ignoring h. (PROVED, formal, given the reconstruction theorem.)

**Corollary.** [h_I(x),h_J(y)] = 2i Im w. If this vanished everywhere the force would be a contact force. So a dark force with any reach needs a mediator that doesn't commute with itself. That's the plain reason why "dark" implies "quantum" within this class. It's the usual link between the spectrum condition, commutators and retarded response, so I'd expect much of it to be known.

## Reading (D)

**Counterexample (PROVED, formal).** Replace the graviton by a massless scalar coupled to T^μ_μ with the same Newton constant, or take a share a of graviton and 1−a of scalar. Slow matter only has T⁰⁰, so the static pull is identical. The scalar's kicks are emissions of real quanta, so it's causal and as dark as the graviton. But its joint kicks have the wrong tensor form. It bends light by a × Einstein's value, and a circular binary radiates a + (1−a)/6 of the graviton power at leading order. Those observations exclude it in practice. (D) doesn't include them.

**What (D) does force.**
- *Slow matter's exchange is unitary (PROVED, formal).* At spacelike p darkness gives w = 0, so what's left is −i[H_N, ρ] with H_N the Newton interaction. The entangling part is fixed, with no joint kicks.
- *Some emission is unavoidable (PROVED, formal).* If w were zero, F would be a contact term, and its static limit a polynomial in k. Newton's is 1/k². So w ≠ 0, with ∫dω w(ω,k)/ω tied to 4πG/k², up to a polynomial.
- *With Lorentz invariance only the graviton/scalar mix is left (PROVED, formal, for kicks linear in T).* The static pull is ∫ρ(μ²)/(k²+μ²) with ρ ≥ 0. Massive spin-2 and spin-0 both add positively, and the integral determines ρ. So if Newton's law held *exactly at every distance*, ρ would sit at μ = 0. The spin-2 and spin-0 strengths are positive matrices in the species labels that add up to G times the all-ones matrix, which has rank one. So each is a multiple of it, and a is the same for all species. If Newton's law is only tested over some distances, there's more room.

## Numerical checks

All in `scripts/`, with outputs beside them.

| Script | What it does | Result |
|---|---|---|
| `b_sdp.py` | Reading (B). Semidefinite programme over *all* legal generators L′ with exactly the same one-species averages. Positivity is relaxed by δ, then δ → 0. | See below |
| `c_bath.py` | Reading (C). Rebuilds the whole law from retarded F alone, using one-sidedness, then compares it with an exact unitary run of two three-level systems and a three-mode bath. | Kernel error 1×10⁻⁶, law error 2×10⁻⁵ relative. The gap to the exact run falls from 2.7×10⁻² to 2.4×10⁻³ when the coupling falls by 3.3, as second-order theory needs. |
| `small_checks.py` | Positivity of the graviton kernel, the √(ε₁ε₂) bound, the A⊗B kick, the free scalar's zero, scalar radiation. | All as stated. Radiation ratio 0.1665 against 1/6. |

`b_sdp.py`, largest ‖L′ − L‖ found (random directions, so a lower bound on the true maximum):

| Law L | δ = 10⁻² | 10⁻⁴ | 10⁻⁶ | Reading |
|---|---|---|---|---|
| Two qubits, both lowering, overlap 0 | 0.80 | 0.079 | 0.017 | unique |
| Same, overlap 0.5 | 0.69 | 0.083 | 0.012 | unique |
| Same, overlap 1 (the graviton-like case) | 0.21 | 0.002 | 0.000 | unique |
| Only species 2 lowering, species 1 gets unitary kicks | 1.32 | 0.16 | 0.034 | unique: one dark species is enough |
| Qutrit and qubit, both lowering, overlap 0.6 | 1.04 | 0.10 | 0.011 | unique |
| Neither lowering (unitary kicks) | 7.8 | 8.0 | 8.0 | **not unique** |
| Thermal glow n = 0.01 | 0.30 | 0.12 | 0.15 | not unique, spread about 14n |
| Thermal glow n = 0.1 | 1.2 | 1.4 | 1.4 | not unique, spread about 14n |

The unique cases shrink towards zero, roughly as √δ, as expected when the legal set is a single point. The others don't. A second solver on the qutrit case (`b_qutrit.py`) gives 1.13, 0.29 and 0.084 at δ = 10⁻², 10⁻³, 10⁻⁴, and about 16.5 for a case where neither species is lowering. NUMERICAL.

## Weakest steps

1. **What "same average" means in (C).** Uniqueness needs "no other average force". The loose version has explicit counterexamples.
2. **No blind spots.** I assume it. Structureless particles and the vacuum *are* blind to incoming real gravitons, so the claim rests on excitable atoms.
3. **Rigour in field theory.** Theorem 1 is a real proof for bounded kicks. For smeared T, which is unbounded, and for infinite total rates, I've only argued formally. The bound on small energy steps in Step 2 is an estimate.
4. **The class in (C).** Fully non-local kicks within one species (V = ∫∫f T_1(x)T_1(y)) aren't covered. I'd expect Lemma 4's argument to rule them out: CONJECTURE.
5. **First order only.** Nothing here says anything about order G² or about self-coupling.

(B) is the cleanest result, but its input is very strong. Knowing every average for one species, for every joint input, already tells you that species only ever loses energy. Most of the physics is in that assumption.

## What this leaves open

- Can Theorem 1 be made rigorous for smeared stress tensors in infinite volume?
- Is there a local, interacting theory with a stable particle whose T has a blind spot at spacelike q that all its bound states share?
- Can Lemma 4 be proved for general local fields, using only that spacelike operations can't signal?

## What I was given and opened

- **Given:** the task text, which asked whether the law is forced for readings (A) to (D), listed the assumptions to track, and told me not to assume yes.
- **Also in my context, not asked for:** the coordinator's copy of the user's request. It states the core claim as a conjecture, says a no-joint-kicks argument exists and rests on "the standard spectrum condition", says joint kicks are the gap, and says some joint-kick laws with a finite glow exist. It also contains the project's `CLAUDE.md`. **So this wasn't perfectly blind.** I knew what answer was hoped for and which piece was thought hard. I didn't see any proof.
- **Opened in the repo:** only `explorations/dark-means-quantum/QUESTION.md`.
- **Web:** nothing opened or searched. Every theorem named above (Bochner–Schwartz, Reeh–Schlieder, reconstruction of generalised free fields, uniqueness of Stieltjes transforms) is cited from memory.
- **Installed:** `cvxpy`, for the semidefinite programme.
