# Referee's report: does darkness fix the whole first-order law when there are no joint kicks?

**28 December 2026. Hostile AI referee (Claude Opus 5.6). No specialist has checked this, and nobody has refereed the new parts written here.** Target: "Step 3, derived" in [BREAK.md](../../quiet-principle/BREAK.md), and the two claims that lean on it. I didn't read the counterexample, blind or search folders.

## Verdict

**The heart of the argument is right. "PROVED here" is too strong, and three statements are FALSE as written.** With repairs, there's a clean theorem ([below](#the-strongest-theorem-i-can-prove)).

- **HOLDS:** darkness and the average law fix every random kick, and the direct force between the species. They're the graviton ones.
- **FALSE:** "the average law fixes the *whole* first-order map". A law can add a purely one-species term, such as Gλ∫φ₁⁴. It stays dark, causal and has the same pulls and drags. Causality cuts this freedom down to local terms, but doesn't remove it.
- **FALSE:** the sign in n(P) = iq(P), in the convention that BREAK.md says it uses. Taken literally it gives gravitons that couple to T₁ - T₂.
- **FALSE:** "makes every extra Yukawa term attractive". It needs the extra force to couple equally to both species.
- The light-cone gap is real but wrongly described. A lone electron *can* absorb a lightlike kick, by shining.

It's the spectrum condition plus the zero-temperature fluctuation-dissipation relation. Both are KNOWN (from memory). The repairs don't change that. **It doesn't meet the bar.**

## Conventions

As in [the no-entangling proof](../../joining-up/no-entangling/PROOF.md): signature (-,+,+,+), kicks Σ_ij ∫∫ M_ij(x-y) T_i(x) ρ T_j(y), and M(x) = ∫ d⁴P/(2π)⁴ e^{iP·x} M(P). Since ∫ e^{iP·x} T(x) adds momentum P:

- **M_ii(P), P future, puts energy into matter.** For the graviton law M(x-y) = ⟨h(y)h(x)⟩, so M lives on the *backward* cone.
- BREAK.md calls emission M_ii(-P), the opposite. That's allowed, but then n + iq isn't "as in the no-entangling proof".

T is conserved, so only polarisations modulo P_a ξ_b count: six at each P. "Seen" means that e·T(P) has a non-zero matrix element.

## Line by line

| # | Line in BREAK.md | Label |
| --- | --- | --- |
| 1 | Absorption minus emission is 2 Im F | **HOLDS.** For matrices, Im means the anti-Hermitian part |
| 2 | Dark means M_ii vanishes on one cone | **HOLDS WITH REPAIR:** only for polarisations that a listed state sees |
| 3 | If single particles aren't kicked, M_ii vanishes at spacelike P | **HOLDS WITH REPAIR:** same proviso, plus P = 0, which needs superpositions |
| 4 | Positivity kills M_12 there | **HOLDS.** One dark species is enough |
| 5 | M lives on one cone, M_ii = 2 Im F_ii | **HOLDS**, given 2 and 3. It needs the drags F_11 and F_22, not only the pulls |
| 6 | n(P) = iq(P) | **FALSE as written.** It's n(P) = -iq(P) |
| 7 | The pulls fix q and the direct force | **HOLDS** |
| 8 | So the average law fixes the whole map | **FALSE as worded.** One-species term left over |
| 9 | W(P) - W(-P) = 2 Im χ(P) | **HOLDS**, KNOWN |
| 10 | Light-cone gap: bath c·δ(P²) | **HOLDS WITH REPAIR.** The reason given fails for charged particles |
| 11 | Ghost emits at least 2\|Im F\| | **HOLDS**, where matter sees that s |
| 12 | Every extra Yukawa term is attractive | **FALSE as worded**, holds for equal couplings |
| 13 | "Exact darkness closes joint flashes" | **HOLDS** for its narrow class. The heading oversells it |

### 1. The light cone

**The response is safe.** 1/P² with P⁰ → P⁰ + i0 is PV(1/P²) + iπ sgn(P⁰) δ(P²). It's homogeneous of degree -2, above -4, so it extends to the tip in one way only. Any other choice differs by a solution of the wave equation supported in the future cone, and that's zero. So a causal response leaves no room for an extra c·δ(P²) in F.

**The tensor part is safe too**, if you use the constant numerator T·T - ½T². Splitting into spin 2 and spin 0 introduces 1/s² and hides a cancellation. At lightlike P with P·T = 0 the form has rank 2: the two helicities, both positive (`5_yukawa.py`, eigenvalues 0, 0, 0, 0, ½, 1).

**No delta-derivatives.** M is a positive measure (Bochner-Schwartz, from memory), and |M_12|² ≤ M_11 M_22 makes M_12 one as well.

**The bath c·δ(P²).** Which states see it?

- *Vacuum:* no. *Free particle:* no, since (k+P)² = -m² needs k·P = 0.
- *Free matter in any state:* no. A bath that nothing sees isn't in the map, so **for free matter there's no gap at all.**
- *A lone charged particle:* **yes**, by e + kick → e + photon. The amplitude is non-zero at order e and passes both gauge checks (`4_charged_particle.py`). So "a lone stable particle can't absorb a lightlike kick" is FALSE with light in the matter.
- *Ground-state atom:* **yes, all six polarisations.** At long wavelength ∫T^ij = -½ω² I^ij, and the rest follow by conservation. From 1s, the s-wave continuum gives δ_ij and the d-wave gives the five others. The radial integrals of r² are non-zero throughout, by two methods (`3_atom.py`). Just above threshold they're 4.31 and 8.65.
- *Soft kicks:* an atom at rest doesn't see energies below its first excitation. An atom moving fast enough does. **So the listed atoms must include every velocity.** Nothing survives at small P.

So the gap is real only if you leave out radiation, or don't count order-e² chances. In size it's tiny. One graviton in every mode up to 41 eV ionises hydrogen at about 4 × 10⁻³⁷ per second. The same code gives 5.7 × 10⁻⁴⁰ per second for 3d → 1s, the published figure as I remember it. *"Exactly dark" is far beyond any experiment here.*

**P = 0.** A point mass at the tip is a random constant metric. It gives |k⟩ only a phase, so plane waves can't see it. It dephases packets, and grows as run length squared. On a massive particle e^{ab}k_a k_b/E is constant only if e = 0. For massless ones the trace is left, and it's zero as an operator. **So "single particles" must include superpositions of momenta.**

### 2. Spacelike P

For a scalar, ⟨k'|T|k⟩ is built from K_a K_b and P_a P_b - ηP², with K = k + k'. As k varies, K covers a whole hyperboloid at right angles to P. So the elements span all six dimensions, with exceptions (`2_what_is_seen.py`):

| One-particle states | Seen, out of 6 |
| --- | --- |
| Scalar, general P | 6 |
| Scalar at P² = 2m²/(1-6ξ) | **5.** The trace element vanishes on this shell |
| Spin half | 6 |
| Light, or a massless scalar with ξ = 1/6 | 5. The trace is zero as an operator |

None of these hurts for free matter. T is quadratic, so what one-particle states and the vacuum don't see is zero on every state. For interacting matter a noise spike exactly on such a shell would need inelastic channels to see it. That's an assumption (V below), not a theorem.

The same applies at **timelike P below the pair threshold**, 0 < s < 4m². The vacuum sees nothing there, so darkness of the vacuum doesn't make M_ii vanish. For free matter T(P) is zero there and it doesn't matter. For bound matter the atoms must do the work.

*Contact terms:* two species commute, so M_12 and K_12 have none. All of them sit in the one-species part. *Gauge parts:* they drop out inside the box, and matter only at its edges.

### 3. Is the graviton law itself dark?

**Only with a careful definition.** It never kicks the vacuum, a stable particle or a ground-state atom at a steady rate, because each would need to lose energy at a lightlike P ≠ 0. But three things aren't zero:

- **Switching.** Turn gravity on and off smoothly over T. A moving particle then emits soft gravitons with total probability

  (G/4π²)(p⁴/E²) ∫dΩ sin⁴θ/(1 - v cosθ)² ∫x|f̂(x)|²dx,

  with f̂(x) = ∫f(u)e^{ixu}du and u time in units of T. T has cancelled (by hand, not simulated). So the total isn't zero, but the *rate* falls as 1/T.
- **Energy shifts.** L changes an atom's mass by its own binding, -G m_e m_p⟨1/r⟩. That's a phase for one momentum, but not for a packet, since the phase depends on E(p). So "apart from a phase" as written in [QUESTION.md](../QUESTION.md) would make **the graviton law itself fail to be dark**.
- **A single particle's self-energy.** It's removed only if m is defined as the measured mass.

**Repair.** *Dark* means that the chance of being kicked, per unit time (and volume, for the vacuum), goes to zero as the box grows, for every packet. What's left may be a function of total momentum: a shift in rest mass.

### 4. Time ordering and the one-species part

The cross part is fine: K_12 = n + ih exactly. For one species, a full simulation of small systems coupled to a quantum bath (`1_map.py`) gives

  **K_ii = ½ΣV†V + (i/2)∫∫ h_ii T T + ½∫∫ n_ii(x-y) sgn(x⁰-y⁰)/2 · [T_i(x), T_i(y)] + iH_i.**

- **The third term is missing from BREAK.md.** It comes from the noise, not from F, like a Lamb shift. Without it the error is 1.6 and 13 for the two systems. With it, 10⁻¹⁴.
- It isn't optional. Without it, kicks at y change an observable outside y's light cone (0.32 against 10⁻¹⁵, on a circuit with a strict light cone).
- **H_i is free.** *Counterexample:* add -iG[λ∫:φ₁⁴:d⁴x, ρ] to the graviton law. It's local, so it's causal. It leaves the vacuum and single particles alone at first order. M, all F_ij and h are unchanged. But two particles of species 1 now scatter differently.

Reading the average law as "every average of one species" (reading B in QUESTION.md) removes H_i. **But then the claim is nearly empty.** (B) already contains M_11, M_22, K_ii, h and q, and darkness is needed only for the shared noise n. Under (A) nothing is left to prove. *Reading (C) is the only one with content.*

### 5. Signs

Changes in averages, worked out afresh: δ⟨O_2⟩ = i(h+q)⟨T_1[T_2,O_2]⟩ and δ⟨O_1⟩ = i(h-q)⟨T_2[T_1,O_1]⟩, as in the no-entangling proof. A field felt through H = -φT then gives h + q = -F_21*, h - q = -F_12. **Correct.**

But M_12(P) = 0 at future P means **n(P) = -iq(P)**. The no-entangling proof says the same for a cold bath, and the simulation gives n/(iq) = -1. BREAK.md mixes its own flipped P with that proof's n and q. If you follow it literally, M_12 = -2 Im F while M_ii = +2 Im F. That's positive, so nothing warns you, but it's gravitons emitted by T_1 - T_2. *Harmless once corrected.*

### 6. Is it the graviton law?

**Yes, for conserved sources, up to H_i.** Einstein's Im F vanishes off the light cone, so all kicks sit there, with helicity ±2 only. All M_ij are equal, so kicks act through T_1 + T_2. The direct force is -Re F, which includes Newton's. Contact terms aren't fixed, and all of them are in H_i.

### 7. The Yukawa sign

**Correct statement.** Suppose that each F_ij is causal, relativistic, grows no faster than a power, couples only to stress, and that matter sees every s > 0 in both spin parts. Then the matrix Im F_ij is positive for s > 0. For slow masses the spin-2 part gives ⅔ρ² and the spin-0 part ⅓ρ², both attractive. So at r > 0,

  V_ij(r) = -(m_i m_j/4πr) ∫ dμ_ij(s) e^{-√s r}, with μ_ij a **positive matrix**.

| Point | Finding |
| --- | --- |
| Two species | μ_12 may be **negative**. A healthy scalar coupled to T_1 - T_2 is dark, causal and couples only to stress, yet **repels** 1 from 2 |
| Two bodies | Bodies of the same make-up always attract. In general μ_AB² ≤ μ_AA μ_BB |
| Subtractions | They add polynomials in P², so only delta functions at r = 0. Harmless |
| Wrong-sign trace part of Einstein's exchange | It lives only at s = 0, where the test is b ≥ -a/2 for aT·T + bT². Einstein saturates it. An extra massless scalar adds attraction |
| Massive spin 2 | ⅔ against ½, so 4/3. Attractive |
| Growth bound | **Needed.** e^{-k²L²}/k² has the same Im F and is weaker at short range |
| "Couples only to stress" | **Needed.** A vector field coupled to baryon number is dark and repels |
| "Matter sees every s" | At the ranges tested, s is about (meV)². Free light doesn't see the spin-0 part, and electron pairs can't be made. So fast-moving *atoms* do the work, not the vacuum |

With equal couplings, "stronger, never weaker" holds, and r² times the force never rises with r. It's the Källén-Lehmann statement: **KNOWN** (from memory). The prediction worth registering is for *equal couplings*, or for bodies of the same make-up.

### 8. "Exact darkness closes joint flashes"

With no glow, every kick k_j⊗U_j that can fire in the vacuum leaves both vacua alone. Then ⟨U_j0|X|U_j0⟩ = 0 term by term, and so is the pull. **HOLDS.** But look at what it covers: pure product kicks, *no direct force*, and only the receiver's vacuum-to-pair response. Sums of products, or a law with a direct force, aren't touched. BREAK.md's text admits the class. The bullet's lead doesn't.

## The strongest theorem I can prove

**Assumptions.**

1. *Matter.* Two species that commute, each with a conserved, local, symmetric T_i and ⟨T_i⟩ = 0 in the vacuum.
2. *Law.* L_f(ρ) = Σ_ij ∫∫ f(x)f(y) M_ij(x-y) T_i(x)ρT_j(y) - Kρ - ρK†, with f the box, M_ij a positive kernel and total chance kept. Between species, K holds a direct force ∫∫ h T_1 T_2. Within one species its Hermitian part is free.
3. *Average.* Species i feels φ_i = Σ_j F_ij * T_j, with each F_ij a given causal response.
4. *Dark*, as repaired in section 3: the vacuum, stable particles and ground-state atoms, all with every velocity and in superpositions, while the other species is empty.
5. *(V) Visibility.* At every P outside the closed backward cone, and at P = 0, a polarisation of T_i(P) that no dark state sees is zero as an operator.

**Theorem (PROVED at first order, given 1 to 5).** For P in the closed future cone, apart from P = 0:

- (a) M_ij(P) = 0, and M_ij = 0 at spacelike P and at P = 0
- (b) M_ij(-P)ᵀ = -i[F_ji(P) - F_ij(P)†]. In particular M_ii(-P)ᵀ = 2 Im F_ii(P)
- (c) h = -½(F_12 + F_21*)
- (d) such a law exists only if the matrix in (b) is positive
- (e) two such laws with the same F differ only by -i[H_1 + H_2, ρ], with H_i acting on species i alone.

*(a) means "up to parts that act as zero". In (b), T and † swap the spin indices. It makes no difference for Einstein's F, which is symmetric.*

**Corollary (PROVED).** With Einstein's F, L is the graviton law plus -i[H_1 + H_2, ρ].

**Proof.**

*Step 1, what darkness says.* Write the kicks as V_a. They're fixed only up to V_a → V_a + c_a. For a pure state ψ, L(|ψ⟩⟨ψ|) tested on vectors at right angles to ψ gives Σ_a ‖(1-|ψ⟩⟨ψ|)V_aψ‖², which must have zero rate. For P ≠ 0 the subtracted part is Σ_a|⟨ψ|V_aψ⟩|² = ∫M(P)|⟨T(P)⟩_ψ|². For a packet of a massive particle or atom, ⟨T(P)⟩ is an ordinary function of P, so this stays bounded as the run T grows, once a small ball round P = 0 is left out. (That's allowed: the loss is linear in M and never negative, so each piece of M must vanish by itself. Then shrink the ball. For the vacuum the term is zero. For light, use the free-matter argument below.) The full sum grows as T, at the rate ∫ dM_ii^{AB}(P) R_AB(P). Here R(P) ≥ 0 is the density of final states reached by T_i(P). The other species adds nothing negative, and cross terms vanish because its ⟨T⟩ is zero. So the integral is zero.

*Step 2.* M_ii and R are positive matrices, so their product has zero trace only if M_ii has no weight on polarisations with R ≠ 0. By (V) what's left acts as zero. At P = 0 a point mass acts on a particle as e^{ab}k_a k_b/E times the run. Its variance over every packet is zero only if that's constant on the mass shell. For m > 0 that needs e = 0: compare k with -k, then small and large |k|. For m = 0 it leaves the trace. This gives (a) for i = j.

*Step 3.* The block matrix (M_ij) is a positive matrix-valued measure, so |M_12(e,e')|² ≤ M_11(e,e) M_22(e',e') on every patch. That gives (a) for M_12.

*Step 4.* Write M_12 = n + iq with n, q real in position space, so n(-P) = n(P)*, and the same for q. From (a), n(P) = -iq(P) at future P. Hence n(-P) = iq(-P) and M_12(-P) = 2iq(-P). Keeping total chance fixes K_12 = n + ih. Then h + q = -F_21(y-x) and h - q = -F_12(x-y), as in section 5. So 2q(x-y) = F_12(x-y) - F_21(y-x), which gives (b), and the sum gives (c). For i = j, M_ii(-P) - M_ii(P) = 2 Im F_ii(P), and the second term is zero. Positivity of M is (d).

*Step 5.* M, h and total chance fix everything but the Hermitian one-species part of K. That's (e).

*Step 6, Einstein.* F_ij = (8πG/P²)(T·T - ½T²), retarded, is the same for all i, j. So M_ij(-P) = 16π²G δ(P²)(T·T - ½T²) on the future cone, and h is the principal part. Second-order perturbation theory for H = -½∫h_ab(T_1 + T_2)^ab, with h in its vacuum, gives the same M_ij and the same K_12: its commutator is this F, and its spectrum is the future cone. (KNOWN.) By (e) the two differ only by H_1 + H_2. ∎

**Free matter needs neither (V) nor atoms (PROVED).** Each V_a is a sum of terms α (a†a), β (a†a†) and γ (aa). A dark vacuum gives β = 0. Dark one-particle packets make α a multiple of the number operator, which only P = 0 could supply, and Step 2 excludes that. *So only γ survives, which removes pairs.* Then use Steps 3 to 6.

**What causality adds (PROVED, given Haag duality, the time-slice property and D_f quadratic in f. New here and not refereed).** Suppose that observables in a region R don't change when f changes outside R's past, for f that vanishes in R's future. Let D_f be the difference of the two laws' Hermitian parts, for one species. *Then D_f = ∫f(x) Σ_α O_α(x) ∫k_α(x-y)f(y): a local operator with a retarded weight.* In an endless box, if the k_α can be integrated, that's ∫ΣC_α O_α(x)d⁴x, a change in matter's own masses and couplings.

*Proof.* Split D_f into pairs of bumps, at x and y.

- *y in the past of x.* Take a Cauchy surface through x that passes later than y, and remove a ball round x. What's left contains neither point in its future, and x isn't in its past. So this part of D commutes with everything there. By duality it's local at x.
- *x and y spacelike.* The same argument with either point removed makes it commute with everything. It's a number. ∎

So darkness of single particles then sets their mass shift to zero, once m means the measured mass. It leaves couplings such as λ free. **To get "the whole map", assume also that matter's own parameters are the measured ones.**

**Other kicks (PROVED, same proof).** Let one-species kicks use any local operators O_i^α, with (V) for them. Then M is again fixed by the full table of responses F_ij^{αβ}. If only the T-T entries are non-zero, the extra kicks vanish.

**Nearly dark (PROVED, same steps).** Let g_i(P) = M_ii(P) be the glow strength at future P. Then M_ii(-P) exceeds 2 Im F_ii(P) by exactly g_i, and M_12 differs from its dark value by at most √(g_1 g_2), at P and at -P. *So the distance from graviton noise is no more than the glow itself.* That's a clean start for Stage 2, track A.

## What's KNOWN

All from memory; I opened no papers.

- (a) and (b) are the spectrum condition and the zero-temperature fluctuation-dissipation relation (Callen and Welton).
- The Yukawa sign is Källén-Lehmann positivity.
- The noise term in K_ii is the usual Lamb-shift term of open-system theory.
- *Possibly not written down before:* that dark vacuum and one-particle states do it without assuming a mediator. The search agent must check that.

## The weakest steps

1. **(V) for interacting matter.** Checked for hydrogen at long wavelength and for charged particles at one momentum type. It's an ARGUMENT elsewhere, above all at isolated shells and at s between atomic energies and 4m².
2. **The input is large.** Einstein's response is assumed at every P, including the drags F_11 and F_22, which nobody has measured.
3. **"Exactly dark" for atoms** is an idealisation of about 10⁻³⁷ per second.

## Fixes needed in BREAK.md

1. n(P) = iq(P) → n(P) = -iq(P), or define n and q for flipped P.
2. "Fixes the whole first-order map" → "fixes every kick and the force between the species. A term on one species alone is left over, and causality makes it local".
3. Replace the lone-particle sentence: *free* or neutral, at lowest order. Charged ones do absorb, by shining.
4. Say that dark states include all velocities and superpositions, and that mass shifts are allowed.
5. "Every extra Yukawa term attractive" → "between bodies of the same make-up, or if the extra force couples equally to all matter".
6. "PROVED here" → "PROVED at first order, given visibility. Refereed once by an AI agent, repairs not refereed".

## Scripts

| File | What it tests |
| --- | --- |
| [1_map.py](scripts/1_map.py) | The full map against exact evolution, signs, the missing term, causality. The error falls by 4 when the coupling is halved, as it should |
| [2_what_is_seen.py](scripts/2_what_is_seen.py) | Polarisations seen at spacelike P and P = 0 |
| [3_atom.py](scripts/3_atom.py) | Hydrogen's integrals by two methods, and rates |
| [4_charged_particle.py](scripts/4_charged_particle.py) | e + kick → e + photon, with gauge checks |
| [5_yukawa.py](scripts/5_yukawa.py) | The Yukawa claims |
