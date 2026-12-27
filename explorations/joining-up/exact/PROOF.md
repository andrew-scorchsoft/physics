# Proof: if it can't entangle and its effect looks the same to everyone, the particles made from empty space grow without limit

**27 December 2026. AI work. No specialist has checked it.** It joins two earlier pages: [joint-kicks](../no-entangling/joint-kicks/PROOF.md) and a [blind solver's report](../causal-flashes/blind/REPORT.md). The proofs are written out here, so they don't lean on either.

**How it was checked.** [One AI referee](REFEREE.md) read the page before this version. They passed the core and found two headlines false as worded. Section 14 lists what changed since. *The referee's own arguments, and everything that changed, were checked by the author, not by a second referee.*

| Part | Label |
| --- | --- |
| Lemma 1: response against glow | PROVED here. **KNOWN**: it's a case of Verch and Werner's PPT condition |
| Lemma 2: the count | PROVED for m > 0, for m = 0 in 2 or more dimensions, and for m = 0 in 1 if both packets move the same way. **FALSE** if they fly apart there |
| Theorem 1: a floor after one run of length T | PROVED. Refereed by one AI |
| **Theorem 2(a): the number made in a run of length T is at least C(T² - t_0²)^{d/2}** | PROVED. Refereed by one AI. Switching on and off is counted |
| **Proposition 5: one-point responses of bosons that hold deep inside the run. No finite long-run rate, in any dimension** | PROVED. Refereed by one AI, except for its corollary. Switching can't fake it |
| Theorem 2(b): there's no finite *ceiling* on how fast the modes fill | PROVED. Refereed by one AI |
| "The steady rate is infinite in every dimension" | **FALSE as worded.** Modes can fill up and stop |
| "The T³ alone proves that a steady glow is infinite" | **FALSE.** Switching can make it |
| "A pair response that holds deep inside the run gives the same long-run rate" | **FALSE** in a model of separate modes (section 9) |
| Proposition 6: such a pair response makes modes fill at least as the square root of T | PROVED, with one more assumption. Unrefereed |
| Theorem 3: how badly relativity must fail | PROVED. Refereed by one AI |
| Lemma 4: a local effect of any kind shows up in empty space | PROVED, for a field theory. It isn't enough on its own |
| Fermion pairs: response² at most n(1 - n) | PROVED. The referee's argument |
| Section 12: which memoryless classical laws can't entangle two species | PROVED as a sufficient condition. The referee's argument |

Units hbar = c = 1. Space has d dimensions. Species 2 pushes and species 1 receives.

## 1. Setting

**Species 1** ends up as a free field of mass m >= 0, a boson or a fermion. dmu(k) = d^dk/((2 pi)^d 2E_k). A packet h is a function with ∫dmu |h|² = 1, and a_h = ∫dmu h(k)* a(k) removes a particle from it.

**Species 2** has a Hilbert space with a unitary action U of shifts, turns and boosts, and a vacuum O that they leave alone. *It needn't be free, or have any particular mass.* Lemma 4 asks for more.

**The law.** Start species 1 in its vacuum. Whatever happens for a time T, L_T takes the state of species 2 at the start to the state of species 1 at the end. L_T* takes an observable of species 1 to one of species 2. Fix a dense domain of species 2, containing O, on which the products used below make sense.

- **(i) Linear, and can't entangle.** L_T is linear, completely positive and keeps total chance. If species 2 starts entangled with a helper qubit, the final state of species 1 and the qubit has a positive partial transpose. *(True if the law never entangles species 1 with "species 2 plus one qubit", since a separable state passes that test.)*
- **(ii) Unchanged by shifts in space.** L_T commutes with them.
- On any finite set of packets, L_T gives ordinary density operators.

*Nothing is said about kicks, noise, memory, strength, or species 2's own fate.*

**The glow.** Start species 2 in O too. By (ii) the final state has occupations n(k) >= 0, defined by <a_h⁺a_h>_O = ∫dmu |h|² n. (If n is a measure and not a function, nothing below changes. For a field with spin, n is the sum over spins. Boosts mix spin states, but a packet's occupation is then at most ∫dmu |h(Λ⁻¹k)|² n(k), so nothing changes either.) The number per unit volume is

  N = ∫ d^dk/(2 pi)^d n(k) = ∫dmu 2E n.

**What species 2's state changes.** D_T(X) = L_T*(X) - <O|L_T*(X)|O>. The part taken away is the glow and its noise.

**A cell** c is a normalised state psi of species 2 at right angles to O, one or two packets g, h of species 1, and one product Y from the table below. Its *response* and *excess heat* are

  r(c) = |<O|D_T(Y)|psi>|, d(c) = the larger of 0 and <psi|D_T(a_g⁺a_g)|psi>.

r can be measured: put species 2 in (O + e^{iu} psi)/sqrt(2) and watch what turns with u. (If Y = a_g⁺a_h⁺, swap g and h in what follows.) For a shift, turn or boost Λ, Λc is the cell with everything moved by Λ. Since O ⊥ psi, D can be replaced by L* in r.

- **(iii) The response holds at every speed.** There's one cell c, with r > 0 and d finite, and a time t_0. Its packets are continuous, with compact support. If m = 0, there's an axis z such that both supports stay away from a cone round -z. For every T and every boosted, turned cell Λc with gamma t_0 <= T, some shift in time puts Λc in the slab with response at least r and excess heat at most d.

If what species 2 changes looks the same to every inertial observer, apart from the edges of the run, (iii) follows from one such cell. (iii) itself asks for less: one cell, a floor on r and a ceiling on d. It never mentions the vacuum's own occupation. A law with no "can't entangle" can obey it and stay dark (section 7), so it isn't circular.

*Words.* The **slab** is the run, 0 < t < T, over all of space. Its **edges** are the times when the law is switched on and off. A cell **fits** if gamma t_0 <= T: a boosted cell takes gamma times longer.

Section 5 says when a law does this. For one-point responses of bosons, and for pairs of fermions, drop the condition on d.

## 2. The inequality

**Lemma 1 (PROVED here; KNOWN).** For A and B that are sums of a's and a⁺'s, or the number 1, and states u, v of species 2, write <X>_u = <u|L*(X)|u>. Then

- if L can't entangle a qubit, |<u|L*(B⁺A)|v>|² <= <A⁺A>_u <B⁺B>_v  (1)
- if L is any legal quantum map, |<u|L*(B⁺A)|v>|² <= <B⁺B>_u <A⁺A>_v.  (2)

*Proof.* Let P = L(|u><u|), Q = L(|v><v|), R = L(|v><u|). Feed in u⊗|0> + v⊗|1>. The output has blocks [[P, R⁺], [R, Q]] in the qubit. Transposing the qubit swaps the corners: [[P, R], [R⁺, Q]] >= 0. So R = P^{1/2} W Q^{1/2} with ‖W‖ <= 1. Then <u|L*(B⁺A)|v> = Tr(A R B⁺) = Tr[(A P^{1/2}) W (B Q^{1/2})⁺]. By Cauchy and Schwarz its square is at most Tr(P A⁺A) Tr(Q B⁺B). That's (1). Without the transpose, R = Q^{1/2} W P^{1/2}, which gives (2). For unbounded A and B we *define* <u|L*(B⁺A)|v> as Tr(A R B⁺). It makes sense if the right-hand side is finite, because then A P^{1/2} and B Q^{1/2} are Hilbert-Schmidt. ∎

**Credit.** Verch and Werner ([quant-ph/0403089](https://arxiv.org/abs/quant-ph/0403089), Definition 3.1) say that a state ω of two commuting sets of observables has the "ppt property" if Σ ω(A_β A_α* B_α* B_β) >= 0 for all finite choices. (1) follows from it with two terms. Let the state be the output for ζ = u⊗|0> + v⊗|1>. Let their A_α be z_α|α><0| on the qubit, for any numbers z_α, and their B_0, B_1 be our A, B. The sum becomes Σ z_β z_α* <ζ_β|L*(B_α* B_β)|ζ_α> with ζ_0 = u, ζ_1 = v. It's never negative for any z, so a 2 × 2 matrix is positive, and its determinant is (1). Their Lemma 3.5 says the same in matrix form. *Two small points.* They work with bounded operators; the trace argument handles ours. For fermion pairs, Y is even, so psi and O have the same parity. A and B are odd, but every product used is even. Extend the state by zero on odd operators: it stays positive, and so does its partial transpose. The one-operator case (B = 1) is older; see [SEARCH.md](../paper/SEARCH.md).

**What each response costs.** Take u = O and v = psi. Write n_h for the vacuum's <a_h⁺a_h>_O.

| Y | r² is at most | d is the excess heat of | What's used |
| --- | --- | --- | --- |
| **a_g a_h, bosons** | n_h (1 + n_g + d) | g | **can't entangle** (A = a_h, B = a_g⁺) |
| a_g a_h, fermions | n_h (1 - n_h) | not needed | can't entangle |
| a_h, bosons | n_h | not needed | can't entangle (B = 1) |
| a_h⁺, bosons | n_h | not needed | quantum mechanics alone |
| a_g⁺ a_h, bosons | n_h (n_g + d) | g | can't entangle |
| the same | n_g (n_h + d) | h | quantum mechanics alone |
| a_g⁺ a_h⁺, bosons | n_g (1 + n_h + d) | h | quantum mechanics alone |

*Single fermions have no row.* <O|L*(a_h)|psi> links states of opposite parity, so there's nothing to respond.

**The fermion row (PROVED; the referee's argument, checked by the author, not by a second referee).** Let x = <a_h⁺a_h>_O and y = <a_g⁺a_g>_psi. (1) with A = a_h, B = a_g⁺ gives r² <= x(1 - y). Write Y = -a_h a_g. Then (2) with A = a_g, B = a_h⁺ gives r² <= (1 - x)y. If y >= x, the first is at most x(1 - x). If y <= x, the second is. ∎

For bosons a_g a_g⁺ = 1 + a_g⁺a_g, and <a_g⁺a_g>_psi <= n_g + d. So every bosonic pair response obeys

  **r² <= n_1 (1 + n_2 + d)**, with n_1, n_2 the vacuum occupations of the two packets.  (3)

Let n_* be the larger of n_1, n_2. Then n_*(1 + n_* + d) >= r², so

  **n_* >= mu = [sqrt((1 + d)² + 4r²) - (1 + d)]/2.**  (4)

For one-point responses of bosons and for fermion pairs, n_h >= r², and we put mu = r².

`1_inequality.py` asks a convex solver for the *worst legal map*, so it isn't a random test. It never beats (1) and reaches it: ratios 0.9999 to 1.0000 for weak glow. With quantum mechanics alone it breaks the bound at once: response 1 from a dark vacuum. For fermion pairs the worst case is n(1 - n).

## 3. The count

**The family.** Pick an axis z. For a rapidity η >= 0 and a rotation S let Λ = S B_η, a boost along z and then a turn. Weight the family by

  dM = |S^{d-1}| sinh^{d-1}η cosh η dη dS (dS of total weight 1, |S⁰| = 1), so M(gamma <= Γ) = V_d (Γ² - 1)^{d/2}.

V_d is the volume of the unit ball (2, pi, 4 pi/3), but **V_1 = 1**, as there we boost one way only. The factor cosh η is the number of boosted packets that fit in a unit of lab volume. The rest is the volume of velocity space.

**Lemma 2 (PROVED).** Let the packet h be continuous, with compact support in {p_z >= 0}, and away from p = 0 if m = 0. Let n >= 0 be any occupation. Then

  ∫dM(Λ) ∫dmu |h(Λ⁻¹k)|² n(k) <= (2 pi)^d <E^{-d}>_h N,

where <E^{-d}>_h = ∫dmu |h|² E^{-d}, at most m^{-d}.

*Proof.* Swap the integrals. We need F(k) = ∫dM |h(Λ⁻¹k)|² <= 2E_k (2 pi)^d <E^{-d}>_h. F depends only on |k|, because of the average over turns. Test it against a function phi(E_k) >= 0. dmu is unchanged by Λ, so

  ∫dmu F phi = ∫dmu(q) |h(q)|² ∫dη w(η) phi(E(η)), with E(η) = E_q cosh η + q_z sinh η and w = |S^{d-1}| sinh^{d-1}η cosh η.

Here dE/dη = q_z cosh η + E_q sinh η, which is k_z, the boosted momentum along z. It's positive because q_z >= 0. Change variable from η to E. On the left, dmu = |S^{d-1}| |k|^{d-2} dE/(2 (2 pi)^d) for functions of |k|. So

  F = 2 (2 pi)^d ∫dmu(q) |h|² sinh^{d-1}η cosh η /(|k|^{d-2} k_z), at the η where E(η) = E_k.

(η >= 0 cuts off low energies, which only lowers F. F is continuous, so "for almost every energy" becomes "for every".) Since |k| >= k_z >= E_q sinh η, the fraction is at most cosh η / E_q^{d-1} for d >= 2. Since E_k >= E_q cosh η, that's at most E_k/E_q^d. For d = 1 change variable from η to q directly: F = ∫dq |h|² cosh η/E_q <= E_k ∫dq |h|²/E_q², the same bound. ∎

**With energy.** With weight dM cosh η the same steps give ∫ ... <= (2 pi)^d <E^{-d-1}>_h ε, where ε is the energy per unit volume.

`2_count.py` checks F in 60 bins of momentum up to 60 m, for d = 1, 2, 3, m = 0 and 1 and three shapes. F depends on |k| alone, so that covers every n(k), however spiky. The largest ratio to the bound is 0.998. The referee rederived the lemma by fixing k and adding up over boosts, and their sums agree.

*This replaces the lattice of packets in joint-kicks. It's explicit and it doesn't need a mass.* The blind solver's version, over the whole Lorentz group, does need one: for massless particles infinitely many boosts leave k alone, and the integral diverges. The family above avoids them.

**Getting p_z >= 0.** If m > 0, one fixed boost along z gives any compact support p_z >= 0. If m = 0 the same works when the support avoids a cone round -z, which is why (iii) asks for that. The boosted cell obeys (iii) too, with t_0 larger by a fixed factor. From here on, c is that cell.

**Where it fails: no mass, 1 dimension, packets flying apart (FALSE there; the referee's example).** Then no axis works for both. Let n(k) = mu for |k| < 2 and zero above. Take packets with |p| between 1 and 1.5, one moving each way. Any boost slows one of them, so n_g + n_h >= mu at every boost, with a finite density.

## 4. The theorems

**Theorem 1 (PROVED). A floor after one run.** Assume (i), (ii), and that for every Λ in the family with gamma <= Γ some shift of Λc has response at least r and excess heat at most d. Let g and h obey the conditions of Lemma 2. Then

  **N >= mu V_d (Γ² - 1)^{d/2} / [(2 pi)^d (<E^{-d}>_g + <E^{-d}>_h)].**  (5)

For one-point responses drop the g term. *For fermion pairs you can too.*

*Proof.* Shifts multiply packets by phases, so occupations don't notice them. By (4), n_{Λg} + n_{Λh} >= mu for each Λ. Integrate over dM up to Γ. The left side is at most (2 pi)^d (<E^{-d}>_g + <E^{-d}>_h) N by Lemma 2. ∎

*In words:* the vacuum fills a ball of momentum up to about m Γ with about mu particles per mode. The energy per unit volume is at least

  mu V_d d (Γ² - 1)^{(d+1)/2} / [(d + 1)(2 pi)^d (<E^{-d-1}>_g + <E^{-d-1}>_h)] (V_1 d = 1).

If the change is the same at *every* boost for some fixed T, then N is infinite.

Write Σ = (2 pi)^d (<E^{-d}>_g + <E^{-d}>_h).

**Theorem 2(a) (PROVED). The number made in a run.** Assume (i), (ii) and (iii). If m = 0, let d >= 2, or let both packets move the same way. Then after a run of length T >= t_0

  **N >= C (T² - t_0²)^{d/2}, C = mu V_d/(Σ t_0^d) > 0.**

*Proof.* Put Γ = T/t_0 in Theorem 1. ∎

So N/T grows without limit in 2 or more dimensions, at least as T^{d-1}. In 1 dimension it needn't. **N counts everything there at the end, including particles made by switching the law on and off.** It holds however the modes fill, empty, saturate or remember, because (iii) fixes the level at the end of *every* run.

*What it rules out, and what it doesn't.* For d >= 2 it rules out N <= R T + S with finite R and S: a finite rate plus a finite cost of switching. But for local laws the cost of switching is usually infinite by itself (section 7). So (a) can't say which of the two is to blame.

### A long-run rate that switching can't fake

**Proposition 5 (PROVED). One-point responses of bosons.** Let psi's distribution in energy and momentum have a density at most w_max. Write <O|D(a_h)|psi> = ∫dmu h* c(k). Suppose that this holds, moved along, for *every* packet h and for copies of psi *placed at every time in half of the run*, for every boost and turn with gamma t_0 <= T. Then for each such Λ

  **n_T(k) >= (T/2) |c(Λ⁻¹k)|² / [2E_k (2 pi)^{d+1} w_max].**  (8)

*Proof.* By (1) with B = 1, n_h >= ‖J_h‖², where J_h is the part of L*(a_h)⁺O at right angles to O. Let psi_b be Λpsi shifted by b. For any chi, <chi|psi_b> is the Fourier transform of a function f with |f|² <= w_max w_chi, so ∫db |<chi|psi_b>|² <= (2 pi)^{d+1} w_max ‖chi‖². Put chi = J_h and keep only shifts in the slab. By Parseval in space at each time, the left side is (T/2) ∫dmu |h c(Λ⁻¹k)|²/(2E). It holds for all h. ∎

**Corollary (PROVED).** Pick q with c(q) ≠ 0, and for each k a Λ with Λq = k (for d = 1 and m = 0, k on q's side). Then at *every fixed momentum* k, n_T(k)/T stays above a constant over E_k as T grows. So the long-run rate of particles with |k| < K is at least of order K^{d-1}, or log K for d = 1. **It has no finite total in any dimension.** Turning the law on and off at fixed K can't explain a number that keeps growing with T at every momentum. The one-mass law of section 6 has c = 0 on real particles, so it drops out, as it should.

In section 7's example (8) is an equality, with the full T in place of T/2, for the best shape of psi. In one dimension N/T rises by 0.0759 and 0.0762 per tenfold increase in T, against 0.0762 predicted.

*For pairs of bosons this is FALSE in general.* Section 9 has a model of separate modes where the response holds throughout, and each mode's long-run rate is zero.

### A ceiling, and why it isn't the rate

**Theorem 2(b) (PROVED).** Assume (i) to (iii), with m and d as in (a). Suppose that n_T(k) <= R(k) T + e(k) for every T, with e at most mu/4 on average over each Λg and Λh. Then ∫ d^dk/(2 pi)^d R(k) is infinite for every d >= 1. If (iii) holds only up to boost Γ = cosh η_Γ,

  ∫ d^dk/(2 pi)^d R(k) >= (mu/2 t_0) |S^{d-1}| ∫_0^{η_Γ} sinh^{d-1}η dη / Σ.  (6)

*Proof.* Take one Λ, and a run of length T = gamma t_0, just long enough for it. Let ρ_h = ∫dmu |h(Λ⁻¹k)|² R(k). By (4), mu <= n_{Λg} + n_{Λh} <= gamma t_0 (ρ_g + ρ_h) + mu/2. So ρ_g + ρ_h >= mu/(2 gamma t_0). Integrate over dM and use Lemma 2 for R(k) in place of n(k). The factor 1/gamma turns dM into the plain volume of velocity space, which is endless in every dimension. ∎

***R bounds how fast a mode fills. It equals the long-run rate, lim n_T(k)/T, only if modes never fill up.*** Three cases show the difference. All are the referee's.

- *Fermions.* n <= 1, so every fermion mode has long-run rate zero, for every law.
- *Leaky bosons, 1 dimension: a finite N/T.* Take section 7's example, and let species 1 leak into an empty bath, so that amplitudes fall as exp(-κt/2E). The leak acts on species 1 alone, and κt/E is proper time, so (i) and (ii) hold. Put cells near the end of the run and (iii) holds too. Modes fill and stop. We checked it with our own code, working in time and not in energy (`7_after_the_referee.py`): with κ = 0.5, **N/T = 0.0261, 0.0262 and 0.0262 for T = 30, 300 and 3,000**, against 0.099, 0.175 and 0.251 without the leak. A cell near the end responds with 0.313, 0.309, 0.309 and 0.309 at boosts 1, 3, 30 and 300. *Deep inside the run it responds with 0.001,* so Proposition 5 doesn't apply. With section 7's coin the same works for boson pairs. We haven't shown that this leak is strictly local, and (i) to (iii) don't ask for it.
- *The one-mass law of section 6.* It obeys (i) to (iii), through cells near the edges. Its steady rate is zero at every momentum, in every dimension.

So "the steady rate is infinite in every dimension", our earlier headline, is **FALSE as worded.**

**Theorem 3 (PROVED). How badly must relativity fail?** Now let r and d depend on Λ, and assume only (i) and (ii). After any run, ∫dM mu(r, d) <= Σ N, *over all boosts, whether or not the cell fits.* Now suppose that n_T(k) <= R(k) T for every T, a strong assumption, and write R for the total ceiling, ∫ d^dk/(2 pi)^d R(k). If r(Λ), d(Λ) are the cell's values in a run of length gamma t_0, with r <= r_max, then

  **∫du |r|²/(1 + d) <= t_0 (2 pi)^d (2<E^{-d}>_1 + r_max² <E^{-d}>_2) R.**  (7)

du = dM/gamma is the volume of velocity space, and 1 and 2 are the packets as numbered in (3).

*Proof.* The first part is Theorem 1 before r and d were fixed. For (7), (3) gives r²/(1 + d) <= n_1 (1 + n_2). Where n_2 <= 1 that's at most 2n_1. Where n_2 > 1, r²/(1 + d) <= r_max² < r_max² n_2. Put n = gamma t_0 ρ, divide by gamma and use Lemma 2. ∎

**So a finite ceiling needs the sum over boosts of |r|²/(1 + d) to be finite.** *That's a ceiling on filling, as in Theorem 2(b), not the long-run rate.* If |r|²/(1 + d) falls as gamma^{-a}, that means **a > d - 1.** In 3 dimensions it must fall faster than gamma^{-2}, and for a finite ceiling on *energy*, faster than gamma^{-3}. Either fast matter loses its grip, or it heats what it pulls, by more than the boost squared. The power looks sharp: first-order models exist for every a > 2 ([causal-flashes](../causal-flashes/PROOF.md), section 4, unrefereed). For a finite N/T, with nothing assumed about filling, we get only a >= d - 1.

**A cell that doesn't fit still responds a little** (the referee's remark), with r about T/gamma: in section 7's example r = 0.054, 0.108 and 0.216 at T/gamma = 1, 2 and 4. The first line of Theorem 3 counts it. The sum of (T/gamma)² with weight dM diverges for d >= 2. So such a law makes an *infinite* density after a run of any length.

## 5. A run of finite length

**When does a law obey (iii)?** A slab 0 < t < T isn't the same for every observer, so the response can't be exactly either, whatever the law. What we can ask is that only the edges spoil it. Suppose there's an ideal law D, exactly unchanged by shifts, turns and boosts, and the slab's response is what the ideal one collects inside the slab: r_T(Λc) = |∫_slab A_{Λc}(x) d^{d+1}x|, where A_{Λc}(x) = A_c(Λ⁻¹x) and A_c is absolutely integrable. Put the cell in the middle.

**Edges (PROVED).** Then r_T(Λc) >= r - ∫ |A_c(x')| over |t'| + |x'| > T/(2 gamma). *Proof.* A lab point outside the slab has |t| > T/2. But |t| = gamma |t' + v x'_z| <= gamma(|t'| + |x'|). ∎ The missing part depends on T and gamma only through T/gamma. So choose t_0 to make it at most r/2, and (iii) holds with r/2. Excess heat works the same way if it's collected like this too.

- *Edges also make particles.* That can only add to N, and the floor grows with T while a fixed edge doesn't. In section 7's example any switching, however smooth, makes an infinite density at any T. Section 6 says why that matters.
- *A response that arrives late* is counted only if it arrives before the end. A delay τ in the cell's own frame just adds τ to t_0. If the delay grows with the boost, as gamma^b in the cell's own frame, then only cells with gamma^{1+b} t_0 <= T count, and N >= const × T^{d/(1+b)}. N/T still grows without limit for b < d - 1. A delay that never ends breaks (iii).
- *Theorems 1 and 2 use one cell per boost, not all of time.* Pairs made at different times can sit in the same modes. Section 9 says what adding up over time gives.
- *Is A_c absolutely integrable?* It is in section 7's example, because a smooth spread of masses makes <O|T_2(x)|psi> fall fast in every direction. It isn't for a single mass equal to m: that packet travels with the particle for ever. So this argument doesn't cover an ordinary field mixing with one of equal mass.

**Species 2's drag is included.** psi is the state at the *start*. If species 2 forgets psi on the way, r falls. `5_framed_drag.py`:

| Drag on species 2, per unit lab time | Response at gamma = 1, 16, 256 | r² falls as |
| --- | --- | --- |
| none | 1, 1, 1 | doesn't |
| relativistic, 0.5/gamma | 0.475, 0.475, 0.475 | doesn't |
| framed, 0.5 | 0.475, 0.0495, 0.0031 | gamma^{-2} |
| framed, 0.5 gamma | 0.475, 0.0031, 0.000012 | gamma^{-4} |

A packet needs a lab time gamma t_0 to act, so any fixed drag eats it. That's how an average law with an exactly relativistic pull escapes:

- *The parent's [section 5.2](../no-entangling/PROOF.md#52-drag-with-a-frame)* has drag c w⁵, so r falls as w^{-5} or so. Its glow is finite at first order. (iii) fails.
- *The blind solver's model 5C,* in one dimension, has constant drag 0.5. We propagated it exactly. The end-to-end response falls as 1/E (0.29924 and 0.29998 for response × E at k = 30 and 300, t = 20), and n >= r² holds at every k and time tried. N/T is finite. In 3 dimensions constant drag sits exactly at a = 2, and the solver says that the same model then diverges.

## 6. Local isn't enough: it must reach real particles

*In this section species 2 is a quantum field theory with local algebras and positive energy.* The rest of the page doesn't need that.

**Lemma 4 (PROVED).** Let D(X) be local in species 2: there's an algebra B of species 2's operators, away from where D(X) lives, that commutes with it, and B acting on O reaches a dense set. If D(X) isn't zero, then <psi|D(X)|O> isn't zero for some psi ⊥ O.

*Proof.* If it were always zero then, as <O|D(X)|O> = 0 too, <chi|D(X)|O> = 0 for all chi. So for a, b in B, <aO|D(X)|bO> = <b⁺aO|D(X)|O> = 0. Those vectors are dense, so D(X) = 0. ∎

That B exists is the Reeh-Schlieder theorem ([Fewster and Rejzner](https://arxiv.org/abs/1904.04051), Theorem 26). A causal law with finite T is local in this sense, because X looks back only to a bounded part of species 2's starting state. Take X = phi_1(f_1) phi_1(f_2), and split each phi_1 into a and a⁺. One of the four products responds. **So if species 2 changes the two-point function at all, in any state, however far from empty, it also changes it starting from the vacuum's own coherences.**

**But that response may live only at the edges of the slab.** *Counterexample to "local, relativistic and not zero means an infinite steady glow" (PROVED).* Take section 7's example, but with species 2 an ordinary free field of one mass m_2 ≠ m. Species 1's field responds, as it does to a static source, and the change is local, causal and relativistic. No real particle matches: E_k never equals E_2(k). The exact occupation is n(k) = (c²/4E E_2) {|χ(E - E_2)|² + |χ(E + E_2)|²}, and |χ(w)| <= 2/|w|. So n(k) is bounded for all T at each k, and the steady rate R(k) is zero.

**And it obeys (i) to (iii), so its total still grows as T³.** Cells near the start respond: the referee finds 0.1198, 0.1168, 0.1165 and 0.1165 at boosts 3, 10, 100 and 1,000, in one dimension. `6_edges.py` finds that the density with |k| < T, over T³, is 6.59, 6.60 and 6.60 × 10⁻⁴ for T = 40, 160 and 640. It all comes from switching on and off, in modes too fast to notice the mismatch, E - E_2 being about 1/E. This is Theorem 2(a) at work. It shows that **(a) can't tell a steady glow from a switching effect.** Theorem 2(b) doesn't apply, since here e is as large as mu.

So for a steady glow the response has to reach *real particles*: it must hold when the cell sits deep inside a long run. That's the extra assumption in Proposition 5. For pairs at lowest order a response at timelike momentum is automatic, since a causal relativistic pull can't vanish there (parent, section 4). Beyond lowest order we have to assume it.

*This also limits the parent pages.* The growth as T³ in joint-kicks, section 4, is right as a count that includes switching. "No steady, finite rate" doesn't follow from it.

## 7. The assumptions can all hold together

**Example (PROVED).** Species 1 is an ordinary free field of mass m. Species 2 is T_2, a generalised free field with a smooth spread of masses, rho(m²) > 0. T_2' is a mirror copy with the opposite commutator, in its vacuum. J = T_2 + T_2' commutes with itself everywhere, so it's a classical record. During the slab let (box + m²) phi_1 = -c J.

- *(i)* It's "read J, then push species 1 by a plain number". That can't entangle anything, helpers of any size included.
- *(ii), and causal and local:* as written.
- *(iii)* a_h changes by c ∫ J against h's wave, so D(a_h) = c T_2(h's wave), which is relativistic up to the edges.
- *The glow, exactly:* n(k) = (c²/4E) ∫ds rho(s)/E_s {|χ(E - E_s)|² + |χ(E + E_s)|²}, with E_s² = k² + s and χ(w) = 2 sin(wT/2)/w. For E much less than T this tends to **pi c² rho(m²) T/E.** So the density with |k| < T grows as T³. The long-run rate at each k is real, and its total, ∫d³k/E, is infinite.

**With no cut on k, the density is infinite after a run of any length, however smooth the switching** (the referee's remark). For E far above T the mismatch E - E_s is about 1/E, so a window f(t) in place of the sharp slab gives n(k) → (c²/4E²) (∫f dt)² ∫rho ds. That falls only as 1/E², and ∫d³k/E² has no limit. So even here the infinite *number* isn't proof of a steady glow. The growth at fixed k is.

`3_all_assumptions_hold.py`: the density with |k| < T, over T³, is 8.39, 8.45, 8.47, 8.47 and 8.48 × 10⁻⁴ for T = 32 to 512. Against T/gamma, the response of one boosted cell is the same at gamma = 10, 30 and 100 to 0.3%. In one dimension the density is 8 to 14 times the floor (5).

**For pairs (PROVED).** Toss one coin for the whole of space and use +c or -c. The one-point response vanishes. Then L*(a_g a_h) = c² J_g J_h, averaged over T_2'. For g and h without overlap, psi made by smooth T_2(g)⁺T_2(h)⁺ has r² = c⁴ N_g N_h, n_h >= c² N_h, and d = c² N_g up to edges, so (3) holds, and the glow is the same. *We have no example with ordinary interacting particles on both sides.*

**What sits just outside each assumption**

| Drop | Example | What happens |
| --- | --- | --- |
| Can't entangle | Two equal-mass fields that mix, or species 2 decaying to pairs (`4_ordinary_quantum.py`) | Dark, r = sin θ, the same for everyone |
| The helper | Swap the two species | Dark, r = 1, and products stay products. A qubit beside species 2 comes out in a Bell pair with species 1 |
| Linear | Push species 1 by the average <J> (semiclassical) | Dark, the same for everyone, never entangles |
| The same response | Framed drag (section 5) | N/T finite, in 1 dimension or with drag that grows with speed |
| The same excess heat, bosons | [Rare, violent flashes](../no-entangling/joint-kicks/PROOF.md): d grows without limit, and (4) is met exactly | Finite glow. Shown for separate modes. The idea of effects rare in the vacuum and violent elsewhere is Unruh and Wald's ([hep-th/9503024](https://arxiv.org/abs/hep-th/9503024)) |
| Reaches real particles | One mass m_2 ≠ m (section 6) | Obeys (i) to (iii). No steady rate at any momentum: only switching makes particles |
| Local (not needed as such) | The blind solver's 5A: kicks that fire only on real particles of species 2 | Dark. D(X)O = 0, so there's no cell with r > 0. It leaks outside the light cone |
| (ii) | Gravity on in a bounded box only | Use the lattice count in joint-kicks: the same growth, per unit volume |

## 8. Where "can't entangle" does its work

Only in (1), and only for responses that *take away* energy from species 1's observable: a_h, a_g a_h, and one form of a_g⁺a_h. At weak coupling those are the ones that a law running steadily in time has, because real matter coming in makes real particles going out. (2) gives nothing for them: for a_g a_h its right side is (1 + n_g) times the occupation of h *with psi there*, which is fine with a dark vacuum. So an ordinary interaction isn't caught.

`4_ordinary_quantum.py`, part A: mix two fields by an angle 0.4, then add random shifts of species 1 with mean number n_c. The response² is 0.15165. The qubit's partial transpose has a negative eigenvalue at n_c/r² = 0, 0.25, 0.5 and 0.9, and none at 1, 1.1 and 2. *So n >= r² is exactly the price of not entangling here.*

For a_h⁺ and a_g⁺a_h⁺ quantum mechanics alone gives the bound. An ordinary law has those responses only while it's being switched on or off.

## 9. Pairs that respond throughout the run

Proposition 5 needs one-point responses. Do pairs give the same if the cell can sit anywhere in the slab, deep inside it included? **For fermions it can't happen for ever, and for bosons the answer is no,** unless something more is assumed.

**Fermion pairs (PROVED).** With a helper of many levels, (8) holds for <O|D(a_g a_h)|psi> = ∫dmu h* c too, when g moves with psi. *Proof.* Take shifts b on a fine grid and numbers z_b. Use Lemma 1 for lists (the matrix of L*(A_j⁺A_i) is positive), with O and a_h first, then z_b psi_b and a⁺_{g_b}. This gives

  |Σ z_b <O|L*(a_{g_b} a_h)|psi_b>|² <= n_h Q, Q = Σ z_b* z_b' <psi_b|L*(a_{g_b'} a⁺_{g_b})|psi_b'>.  (9)

Now a_{g_b'} a⁺_{g_b} = <g_b', g_b> - a⁺_{g_b} a_{g_b'}, and the last part is a positive matrix that L* keeps positive. So Q is at most Σ z_b* z_b' <psi_b|psi_b'> <g_b', g_b>. An entrywise product with a positive matrix whose diagonal is 1 doesn't raise the norm. So the bound is the one for psi_b alone. ∎

**But n(k) <= 1.** So (8) can hold only up to T of about 4E (2 pi)^{d+1} w_max/|c|². *A law that can't entangle can't have the same non-zero pair response of a fermion at every place in the slab for ever.* The modes fill up. Theorem 2(a) needs just one good cell per boost, so it isn't touched.

**Proposition 6 (PROVED; unrefereed). Boson pairs fill at least as the square root of T.** Make Proposition 5's assumptions for <O|D(a_g a_h)|psi> = ∫dmu h* c, with g moving with psi. Assume also that extra heat has a finite reach: for shifts b' on some lattice in the cell's own frame, of volume v_0 per point, Σ_b' |<psi_b|D(a⁺_{g_b} a_{g_b'})|psi_b'>| <= S, for every boost that fits. Let G be the norm of the lattice's matrix <psi_b|psi_b'>. Then

  **n_T(k) [G (1 + n_{Λg}) + S] >= (T/2v_0) |c(Λ⁻¹k)|²/(2E_k).**  (10)

*Proof.* Use (9), with a_{g_b'} a⁺_{g_b} = <g_b', g_b> + a⁺_{g_b} a_{g_b'} for bosons. The vacuum's own part of Q is an entrywise product of <psi_b|psi_b'> with positive matrices whose diagonals are 1 and n_{Λg}, so it's at most G(1 + n_{Λg}). The change is at most S. Choosing z well, n_h [G(1 + n_{Λg}) + S] >= Σ_b |<O|D(a_{g_b} a_h)|psi_b>|². Average over where the lattice starts, and use Parseval as for (8). ∎

So where c isn't small, the larger of the two occupations grows at least as sqrt(T/E). A saturating law, like the leaky one, can't do this. Without the assumption on S the modes can stay bounded: the referee has an example, in which far-apart cells share one coherent burst.

**The square root can't be improved: a counterexample to a steady rate (PROVED, for separate modes; unrefereed).** Take M packets h_i and M packets g_j. Each pair meets once, in a cell with its own psi_ij. So M stands for T/(gamma t_0). Let v_ij = sqrt(q) O + e^{iu} sqrt(p) psi_ij, with u one of three evenly spaced angles, p = Mq and M²q <= 1. A kick |0><v_ij| on species 2 comes with squeezing of g_j and h_i, with mean number n in each and <a_g a_h> = e^{-iu} sqrt(n(n+1)). Otherwise nothing happens. Averaged over u, the chances add up to M²q |O><O| + p Σ |psi_ij><psi_ij|, which is at most 1. So it's a legal map. Every Kraus operator is a product, so it can't entangle anything. Then, exactly:

- every cell responds with the same r = sqrt(pq n(n+1))
- *the excess heat is zero*, in g_j and in h_i: psi_ij gives p n, and the vacuum gives M q n = p n. The terms between different cells vanish too, because their angles are independent
- **the occupation is only r sqrt(M n/(n+1)), about r sqrt(M).** `7_after_the_referee.py`: with r = 0.3 it's 0.54, 1.18, 2.40, 4.80 and 9.60 for M = 4, 16, 64, 256 and 1,024.

So n/M tends to zero: a response throughout the run, with no extra heat at all, leaves each mode with **no long-run rate.** The bursts are rare and violent, and their strength depends on how long the run will be. *It's a model of separate modes, not of fields.* If kicks come at a fixed rate with a fixed strength, n grows as M here. **Whether a law that runs the same way at all times, with memory allowed, must fill boson pair modes in proportion to T is OPEN.** We looked for a short proof and didn't find one.

**In summary.** For d >= 2, N/T is unbounded by Theorem 2(a), for bosons and fermions, but switching may be the reason. A long-run rate that excludes switching is proved for one-point responses of bosons, in every dimension, and not for pairs. If modes of boson pairs filled as sqrt(T/E), N/T would stay bounded for d = 1.

**The blind solver's assumption H5.** They assumed a bound, uniform in the boost, on the response matrices of many cells. Theorem 2(a) doesn't need it. For one-point and fermion responses it follows, as above. For boson pairs it can't be derived from (iii), since it includes the glow itself: that's the G n_{Λg} in (10). The counterexample shows that their bound on each mode, n(k) >= const × T/E, really does need it.

## 10. How this differs from "nothing or infinitely much"

KNOWN: if the vacuum's final state looks the same to every observer, n(k) can't depend on k. So N is zero or infinite. [Myrvold](https://arxiv.org/abs/1709.03219) puts it that production "cannot be kept finite". [Piccione](https://arxiv.org/abs/2610.10980) has "either zero or infinite". Pearle had it by 1999 at the latest: "in a relativistic theory, if any momentum mode of the vacuum is excited, then all must be excited" ([quant-ph/9902046](https://arxiv.org/abs/quant-ph/9902046)). Later papers trace it to 1990, in a chapter we haven't opened ([SEARCH.md](../paper/SEARCH.md)).

- *That argument assumes the glow is relativistic.* We don't. n(k) can be any function, with a rest frame, spikes, anything. D has the glow taken out.
- *That argument allows "nothing".* Here a response forbids it.
- *It needs no "can't entangle".* Ours fails without it.
- *What they share* is the endless volume of velocity space. That part is theirs.

If you assume that the whole two-point function is relativistic, not just the change, you're back to the known argument, and (1) only rules out "nothing".

## 11. What this says about gravity

*In two or more dimensions, counting particles made by switching.*

- *The observable.* Take species 1's two-point function <phi_1(x) phi_1(y)>. Its stress tensor T_1 is read off from it by letting x tend to y. Knowing T_1 alone isn't enough for bosons, because the heat condition is on n(k) of a packet.
- *What's needed.* Species 2's gravity must change the two-point function of an *empty* receiver. A time-varying field of gravity does that in any theory where it acts on T_1 as a field: it can make pairs. At lowest order the response is Einstein's, at timelike momentum (parent, section 4).
- *What isn't needed.* Weak fields, one kick at a time, or Gaussian noise.
- *What isn't automatic.* That a classical field can't entangle two species. See section 12.
- *What's lost.* It's flat space with free outgoing particles, so there are no horizons, no expansion, and no gravity of the glow itself. A weak pull gives r of order G and a floor of order G². N/T has no limit only if (iii) holds at every boost. If it's known only up to Γ, (5) is the claim.
- *An ordinary static pull says nothing here.* Orbits and lab tests see spacelike momentum. Lemma 4 ties them to the vacuum, but only up to edge effects.
- *Models for slow masses* can't make pairs, so r = 0 and the theorem says 0 <= 0.

## 12. Which classical laws of gravity obey (i)?

**"Classical" doesn't imply (i).** *The arguments here are the referee's, checked by the author, not by a second referee.*

**A field that watches the total can entangle (counterexample).** If a classical field responds to T_1 + T_2, it can watch the sum without watching either part. That's one joint measurement on both species, even at a single point. Take two oscillators, each coupled to one classical oscillator and never to each other, with the least noise allowed. Our own code (section D of `7_after_the_referee.py`) gives a least symplectic value of 0.4728 after the partial transpose, where anything below 0.5 means entangled. *That's with the classical oscillator forgotten.* If each species loses coherence on its own, it's 0.8722. The referee finds that the map from species 2 to species 1 can also entangle a helper, so (i) itself fails.

**For separate masses this is KNOWN.** Trillo and Navascués: the Diósi-Penrose model "can entangle" two of them ([2411.02287](https://arxiv.org/abs/2411.02287)). Angeli and Carlesso put it down to "some underlying non-locality" ([2501.16253](https://arxiv.org/abs/2501.16253)). Layton and Panella: with a non-local kernel and the least noise, the measurement is "generically of the form" Z_A + Z_B, while "a local classical theory does not generate entanglement" ([2612.39828](https://arxiv.org/abs/2612.39828)). Oppenheim and Weller-Davies prove that none is made between two *regions* if the action splits into a part for each ([2302.07283](https://arxiv.org/abs/2302.07283), equations 28 to 30). **Two species share the same space,** so a kernel that's perfectly local still has a cross term T_1(x) T_2(x). "Local" isn't enough here.

**Which memoryless laws do obey (i) (PROVED, as a sufficient condition).** Take the general memoryless classical-quantum law ([2203.01332](https://arxiv.org/abs/2203.01332), equation 6), with rates W^{μν}(z|z') for the field to go from z' to z. Let the operators be 1, L_a (species 1 only) and M_b (species 2 only). Suppose that

1. W has no entries between the L's and the M's: **no shared loss of coherence**
2. the Hamiltonian is H_1(z) + H_2(z): no direct link
3. the species and the field start uncorrelated.

Then the law never entangles species 1 with species 2 plus any helper, even if you know the field's whole history.

*Proof.* For one step, W has a number w in the corner, rows u and v beside it, and blocks A and B with nothing between them. W >= 0 means that w >= uA⁻¹u⁺ + vB⁻¹v⁺ (with pseudo-inverses). So w = w_1 + w_2, with w_1 >= uA⁻¹u⁺ and w_2 >= vB⁻¹v⁺, and W is a sum of two positive matrices. One has only 1 and the L's, the other only 1 and the M's. So every jump acts on one species. Between jumps the state changes by a species-1 term plus a species-2 term, since W has no L⁺M entries. So each history acts by a product operator. The final state is a mixture of products over histories. ∎ (For continuous noise, take the limit, or split the field's noise in two in the same way.)

- *Random pushes shared by both species are harmless.* For each value of the push the species evolve separately.
- *With memory,* assume directly that each history acts by a product operator.
- *In gravity* a constraint ties the field to matter at the start, so 3 isn't automatic.
- For a law that fails this, like a field that watches the total stress with the least noise, **our theorem says nothing.** And a law that passes still needs (ii) and (iii).

## 13. Weakest steps, and what's open

1. **(iii) is about the exact, end-to-end response, at every boost and for every T.** We can't derive it from "the pull is Einstein's". Drag with a frame shows that it can fail. A finite glow is itself a medium with a rest frame, so in a real theory it would tend to spoil (iii).
2. **For boson pairs (iii) includes the heat.** Without that the result is false in a model of separate modes. Whether a local, causal law with an exact response can escape that way is open.
3. **From a run to a rate.** Theorem 2(a) counts switching. Only Proposition 5 gives a long-run rate, and only for one-point responses of bosons. Pairs are open.
4. The helper. And whether a given classical theory obeys (i) at all (section 12).
5. "Reaches real particles" is an assumption beyond lowest order.
6. Domains of unbounded operators are handled by assuming finite occupations on a common domain. A specialist should check that.

## 14. What changed after the referee

| Change | Whose, and how it was checked |
| --- | --- |
| "The steady rate is infinite in every dimension" is marked FALSE as worded. Theorem 2(b) now says what it proves, a ceiling | The referee's finding. The leaky-boson law was checked with our own code, by another method |
| The page leads with Theorem 2(a), and says that switching counts | The referee's |
| (iii) now includes the packets' supports. The argument "cut both into small pieces" is gone: which piece responds could depend on the boost | The referee's |
| Lemma 2's failure for m = 0, d = 1. Spin. The bins | The referee's |
| The row for single fermions is gone. Fermion pairs: r² <= n(1 - n), now PROVED | The referee's proof. Checked by the author, not by a second referee |
| Definition for unbounded operators, parity, Lemma 3.5 of Verch and Werner | The referee's |
| Lemma 4 asks for local algebras and positive energy. The line about a planet's shadow is cut | The referee's |
| Infinite density after any run, with any switching | The referee's. Checked by the author |
| Proposition 5 moved forward, with a corollary at fixed momentum | The proposition was refereed. *The corollary wasn't* |
| **Proposition 6, and the square-root counterexample for boson pairs** | The author's. **Nobody has refereed them** |
| Section 12 | The referee's. Checked by the author, not by a second referee |
| 1999 in place of 1990 for the known argument | The referee's. We opened the 1999 paper |

We agree with every repair. One small addition: the referee leaves open whether boson pair modes can stay bounded when the response holds throughout. Proposition 6 says no if the extra heat has a finite reach.
