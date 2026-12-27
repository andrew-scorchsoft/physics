# Proof: if it can't entangle and its effect looks the same to everyone, empty space glows without limit

**27 December 2026. AI work. Nobody has refereed this page, and no specialist has checked it.** It joins two earlier pages: [joint-kicks](../no-entangling/joint-kicks/PROOF.md) (one AI referee) and a [blind solver's report](../causal-flashes/blind/REPORT.md) (unrefereed). The proofs here are written out in full, so they don't lean on either.

| Part | Label |
| --- | --- |
| Lemma 1: response against glow | PROVED here. **KNOWN**: it's a case of Verch and Werner's PPT condition |
| Lemma 2: the count, for any mass including zero | PROVED |
| Theorem 1: a floor after one run of length T | PROVED |
| Theorem 2(a): the number made in a run of length T grows at least as T³ (T², T) in 3 (2, 1) dimensions | PROVED |
| Theorem 2(b): no finite steady rate, in any dimension | PROVED, if switching on and off isn't what fills the modes |
| "The T³ alone proves that a steady glow is infinite" | **FALSE.** Switching can make it (section 6) |
| Theorem 3: how badly relativity must fail | PROVED |
| Lemma 4: a local effect of any kind shows up in empty space | PROVED, but it isn't enough on its own |
| Proposition 5: 1 space dimension, one-point responses. Fermions can't respond the same way for ever | PROVED |
| No finite average rate in 1 space dimension for boson pairs, if modes don't fill steadily | **OPEN** |
| "The change is local, relativistic and isn't zero, so there's an infinite steady glow" | **FALSE**: it must reach real particles (section 6) |
| Fermions: response² at most n(1 - n) | NUMERICAL |

Units hbar = c = 1. Space has d dimensions. Species 2 pushes and species 1 receives.

## 1. Setting

**Species 1** ends up as a free field of mass m >= 0, a boson or a fermion. dmu(k) = d^dk/((2 pi)^d 2E_k). A packet h is a function with ∫dmu |h|² = 1, and a_h = ∫dmu h(k)* a(k) removes a particle from it.

**Species 2** has a Hilbert space with a unitary action U of shifts, turns and boosts, and a vacuum O that they leave alone. *It needn't be free, or have any particular mass.*

**The law.** Start species 1 in its vacuum. Whatever happens for a time T, L_T takes the state of species 2 at the start to the state of species 1 at the end. L_T* takes an observable of species 1 to one of species 2. Fix a dense domain of species 2, containing O, on which the products used below make sense.

- **(i) Linear, and can't entangle.** L_T is linear, completely positive and keeps total chance. If species 2 starts entangled with a helper qubit, the final state of species 1 and the qubit has a positive partial transpose. *(True if the law never entangles species 1 with "species 2 plus one qubit", since a separable state passes that test.)*
- **(ii) Unchanged by shifts in space.** L_T commutes with them.
- On any finite set of packets, L_T gives ordinary density operators.

*Nothing is said about kicks, noise, memory, strength, or species 2's own fate.*

**The glow.** Start species 2 in O too. By (ii) the final state has occupations n(k) >= 0, defined by <a_h⁺a_h>_O = ∫dmu |h|² n. (If n is a measure and not a function, nothing below changes.) The number per unit volume is

  N = ∫ d^dk/(2 pi)^d n(k) = ∫dmu 2E n.

**What species 2's state changes.** D_T(X) = L_T*(X) - <O|L_T*(X)|O>. The part taken away is the glow and its noise.

**A cell** c is a normalised state psi of species 2 at right angles to O, one or two packets g, h of species 1, and one product Y from the table below. Its *response* and *excess heat* are

  r(c) = |<O|D_T(Y)|psi>|, d(c) = the larger of 0 and <psi|D_T(a_g⁺a_g)|psi>.

r can be measured: put species 2 in (O + e^{iu} psi)/sqrt(2) and watch what turns with u. (If Y = a_g⁺a_h⁺, swap g and h in what follows.) For a shift, turn or boost Λ, Λc is the cell with everything moved by Λ. Since O ⊥ psi, D can be replaced by L* in r.

- **(iii) The change looks the same to every inertial observer, and isn't zero on particles.** There's one cell c, with r > 0 and d finite, and a time t_0, such that for every T and every boosted, turned cell Λc with gamma t_0 <= T, some shift in time puts Λc in the slab with response at least r and excess heat at most d.

Section 5 says when a law does this. For one-point responses and for fermions, drop the condition on d.

## 2. The inequality

**Lemma 1 (PROVED here; KNOWN).** For A and B that are sums of a's and a⁺'s, or the number 1, and states u, v of species 2, write <X>_u = <u|L*(X)|u>. Then

- if L can't entangle a qubit, |<u|L*(B⁺A)|v>|² <= <A⁺A>_u <B⁺B>_v  (1)
- if L is any legal quantum map, |<u|L*(B⁺A)|v>|² <= <B⁺B>_u <A⁺A>_v.  (2)

*Proof.* Let P = L(|u><u|), Q = L(|v><v|), R = L(|v><u|). Feed in u⊗|0> + v⊗|1>. The output has blocks [[P, R⁺], [R, Q]] in the qubit. Transposing the qubit swaps the corners: [[P, R], [R⁺, Q]] >= 0. So R = P^{1/2} W Q^{1/2} with ‖W‖ <= 1. Then <u|L*(B⁺A)|v> = Tr(A R B⁺) = Tr[(A P^{1/2}) W (B Q^{1/2})⁺]. By Cauchy and Schwarz its square is at most Tr(P A⁺A) Tr(Q B⁺B). That's (1). Without the transpose, R = Q^{1/2} W P^{1/2}, which gives (2). The traces make sense if the right-hand sides are finite, because then A P^{1/2} and B Q^{1/2} are Hilbert-Schmidt. ∎

**Credit.** Verch and Werner ([quant-ph/0403089](https://arxiv.org/abs/quant-ph/0403089), Definition 3.1) say that a state ω of two commuting sets of observables has the "ppt property" if Σ ω(A_β A_α* B_α* B_β) >= 0 for all finite choices. (1) follows from it with two terms. Let the state be the output for ζ = u⊗|0> + v⊗|1>. Let their A_α be z_α|α><0| on the qubit, for any numbers z_α, and their B_0, B_1 be our A, B. The sum becomes Σ z_β z_α* <ζ_β|L*(B_α* B_β)|ζ_α> with ζ_0 = u, ζ_1 = v. It's never negative for any z, so a 2 × 2 matrix is positive, and its determinant is (1). *Two small gaps:* they work with bounded operators, so ours need the cut-off that the trace argument handles. And for fermions use only the even observables. The one-operator case (B = 1) is older; see [SEARCH.md](../paper/SEARCH.md).

**What each response costs.** Take u = O and v = psi. Write n_h for the vacuum's <a_h⁺a_h>_O.

| Y | r² is at most | What's used |
| --- | --- | --- |
| **a_g a_h, bosons** | n_h (1 + n_g + d) | **can't entangle** (A = a_h, B = a_g⁺) |
| a_g a_h, fermions | n_h | can't entangle |
| a_h | n_h | can't entangle (B = 1) |
| a_h⁺ | n_h | quantum mechanics alone |
| a_g⁺ a_h | n_h (n_g + d) | can't entangle |
| the same, with <psi\|D(a_h⁺a_h)\|psi> as d | n_g (n_h + d) | quantum mechanics alone |
| a_g⁺ a_h⁺, bosons, with the same d | n_g (1 + n_h + d) | quantum mechanics alone |

For bosons a_g a_g⁺ = 1 + a_g⁺a_g, and <a_g⁺a_g>_psi <= n_g + d. For fermions a_g a_g⁺ <= 1. So every bosonic pair response obeys

  **r² <= n_1 (1 + n_2 + d)**, with n_1, n_2 the vacuum occupations of the two packets.  (3)

Let n_* be the larger of n_1, n_2. Then n_*(1 + n_* + d) >= r², so

  **n_* >= mu = [sqrt((1 + d)² + 4r²) - (1 + d)]/2.**  (4)

For one-point and fermion responses, n_h >= r², and we put mu = r².

`1_inequality.py` asks a convex solver for the *worst legal map*, so it isn't a random test. It never beats (1) and reaches it: ratios 0.9999 to 1.0000 for weak glow. With quantum mechanics alone it breaks the bound at once: response 1 from a dark vacuum. For fermions the worst case is n(1 - n) at the three values tried (NUMERICAL).

## 3. The count

**The family.** Pick an axis z. For a rapidity η >= 0 and a rotation S let Λ = S B_η, a boost along z and then a turn. Weight the family by

  dM = |S^{d-1}| sinh^{d-1}η cosh η dη dS (dS of total weight 1, |S⁰| = 1), so M(gamma <= Γ) = V_d (Γ² - 1)^{d/2}.

V_d is the volume of the unit ball (2, pi, 4 pi/3), but **V_1 = 1**, as there we boost one way only. The factor cosh η is the number of boosted packets that fit in a unit of lab volume. The rest is the volume of velocity space.

**Lemma 2 (PROVED).** Let the packet h be continuous, with compact support in {p_z >= 0} and away from p = 0 if m = 0. Let n >= 0 be any occupation. Then

  ∫dM(Λ) ∫dmu |h(Λ⁻¹k)|² n(k) <= (2 pi)^d <E^{-d}>_h N,

where <E^{-d}>_h = ∫dmu |h|² E^{-d}, at most m^{-d}.

*Proof.* Swap the integrals. We need F(k) = ∫dM |h(Λ⁻¹k)|² <= 2E_k (2 pi)^d <E^{-d}>_h. F depends only on |k|, because of the average over turns. Test it against a function phi(E_k) >= 0. dmu is unchanged by Λ, so

  ∫dmu F phi = ∫dmu(q) |h(q)|² ∫dη w(η) phi(E(η)), with E(η) = E_q cosh η + q_z sinh η and w = |S^{d-1}| sinh^{d-1}η cosh η.

Here dE/dη = q_z cosh η + E_q sinh η, which is k_z, the boosted momentum along z. It's positive because q_z >= 0. Change variable from η to E. On the left, dmu = |S^{d-1}| |k|^{d-2} dE/(2 (2 pi)^d) for functions of |k|. So

  F = 2 (2 pi)^d ∫dmu(q) |h|² sinh^{d-1}η cosh η /(|k|^{d-2} k_z), at the η where E(η) = E_k.

(η >= 0 cuts off low energies, which only lowers F. F is continuous, so "for almost every energy" becomes "for every".) Since |k| >= k_z >= E_q sinh η, the fraction is at most cosh η / E_q^{d-1} for d >= 2. Since E_k >= E_q cosh η, that's at most E_k/E_q^d. For d = 1 change variable from η to q directly: F = ∫dq |h|² cosh η/E_q <= E_k ∫dq |h|²/E_q², the same bound. ∎

**With energy.** With weight dM cosh η the same steps give ∫ ... <= (2 pi)^d <E^{-d-1}>_h ε, where ε is the energy per unit volume.

`2_count.py` checks F at every momentum, for d = 1, 2, 3, m = 0 and 1 and three shapes. F depends on |k| alone, so that covers every n(k), however spiky. The largest ratio to the bound is 0.998.

*This replaces the lattice of packets in joint-kicks. It's explicit and it doesn't need a mass.* The blind solver's version, over the whole Lorentz group, does need one: for massless particles infinitely many boosts leave k alone, and the integral diverges. The family above avoids them.

**"p_z >= 0" costs nothing.** (iii) lets us swap c for its image under one fixed boost along z, which makes p_z >= 0 for any compact support if m > 0. If m = 0, choose z so that the supports of g and h avoid a cone round -z. That's possible for d >= 2 if they're small, and they can be: r is linear in g and h, so if we cut both into small pieces, some pair of pieces still responds. t_0 changes by a fixed factor.

## 4. The theorems

**Theorem 1 (PROVED). A floor after one run.** Assume (i), (ii), and that for every Λ in the family with gamma <= Γ some shift of Λc has response at least r and excess heat at most d. Let g and h obey the conditions of Lemma 2. Then

  **N >= mu V_d (Γ² - 1)^{d/2} / [(2 pi)^d (<E^{-d}>_g + <E^{-d}>_h)].**  (5)

For one-point responses drop the g term. *For fermion pairs you can too.*

*Proof.* Shifts multiply packets by phases, so occupations don't notice them. By (4), n_{Λg} + n_{Λh} >= mu for each Λ. Integrate over dM up to Γ. The left side is at most (2 pi)^d (<E^{-d}>_g + <E^{-d}>_h) N by Lemma 2. ∎

*In words:* the vacuum fills a ball of momentum up to about m Γ with about mu particles per mode. The energy per unit volume is at least

  mu V_d d (Γ² - 1)^{(d+1)/2} / [(d + 1)(2 pi)^d (<E^{-d-1}>_g + <E^{-d-1}>_h)] (V_1 d = 1).

If the change is the same at *every* boost for some fixed T, then N is infinite.

**Theorem 2 (PROVED).** Assume (i), (ii) and (iii). Write Σ = (2 pi)^d (<E^{-d}>_g + <E^{-d}>_h).

**(a) The number made in a run of length T** is at least C (T² - t_0²)^{d/2} per unit volume, with C = mu V_d/(Σ t_0^d) > 0. So N/T, the average over the run, grows at least as T² in 3 space dimensions and as T in 2. *In 1 it needn't grow.*

**(b) The steady rate.** Suppose that each mode fills at a steady rate, apart from what switching does: n_T(k) <= R(k) T + e(k), with e at most mu/4 on average over each packet Λg and Λh. Then the total steady rate, R = ∫ d^dk/(2 pi)^d R(k), is **infinite for every d >= 1.** If (iii) holds only up to boost Γ = cosh η_Γ,

  **R >= (mu/2 t_0) |S^{d-1}| ∫_0^{η_Γ} sinh^{d-1}η dη / Σ.**  (6)

That's about Γ² in 3 dimensions, Γ in 2 and log Γ in 1.

*Proof.* (a) Put Γ = T/t_0 in Theorem 1. (b) Take one Λ, and a run of length T = gamma t_0, just long enough for it. Let ρ_h = ∫dmu |h(Λ⁻¹k)|² R(k). By (4), mu <= n_{Λg} + n_{Λh} <= gamma t_0 (ρ_g + ρ_h) + mu/2. So ρ_g + ρ_h >= mu/(2 gamma t_0). Integrate over dM and use Lemma 2 for R(k) in place of n(k). The factor 1/gamma turns dM into the plain volume of velocity space, which is endless in every dimension. ∎

*In words, (b) says:* a fast mode has only a time gamma t_0 to fill to the level mu. That's a rate of mu/(gamma t_0), and it's too slow a fall-off for the sum to converge.

**Theorem 3 (PROVED). How badly must relativity fail?** Now let r and d depend on Λ, and assume only (i) and (ii). After any run, ∫dM mu(r, d) <= Σ N. If each mode fills steadily with e = 0, and r(Λ), d(Λ) are the cell's values in a run of length gamma t_0, with r <= r_max, then

  **∫du |r|²/(1 + d) <= t_0 (2 pi)^d (2<E^{-d}>_1 + r_max² <E^{-d}>_2) R.**  (7)

du = dM/gamma is the volume of velocity space, and 1 and 2 are the packets as numbered in (3).

*Proof.* The first part is Theorem 1 before r and d were fixed. For (7), (3) gives r²/(1 + d) <= n_1 (1 + n_2). Where n_2 <= 1 that's at most 2n_1. Where n_2 > 1, r²/(1 + d) <= r_max² < r_max² n_2. Put n = gamma t_0 ρ, divide by gamma and use Lemma 2. ∎

**So a finite steady rate needs the sum over boosts of |r|²/(1 + d) to be finite.** If |r|²/(1 + d) falls as gamma^{-a}, that means **a > d - 1.** In 3 dimensions it must fall faster than gamma^{-2}, and for a finite rate of *energy*, faster than gamma^{-3}. Either fast matter loses its grip, or it heats what it pulls, by more than the boost squared. The power looks sharp: first-order models exist for every a > 2 ([causal-flashes](../causal-flashes/PROOF.md), section 4, unrefereed). For the number after a run, with no steadiness assumed, we get only a >= d - 1.

## 5. A run of finite length

**When does a law obey (iii)?** A slab 0 < t < T isn't the same for every observer, so the response can't be exactly either, whatever the law. What we can ask is that only the edges spoil it. Suppose there's an ideal law D, exactly unchanged by shifts, turns and boosts, and the slab's response is what the ideal one collects inside the slab: r_T(Λc) = |∫_slab A_{Λc}(x) d^{d+1}x|, where A_{Λc}(x) = A_c(Λ⁻¹x) and A_c is absolutely integrable. Put the cell in the middle.

**Edges (PROVED).** Then r_T(Λc) >= r - ∫ |A_c(x')| over |t'| + |x'| > T/(2 gamma). *Proof.* A lab point outside the slab has |t| > T/2. But |t| = gamma |t' + v x'_z| <= gamma(|t'| + |x'|). ∎ The missing part depends on T and gamma only through T/gamma. So choose t_0 to make it at most r/2, and (iii) holds with r/2. Excess heat works the same way if it's collected like this too.

- *Edges also make particles.* That can only add to N, and the floor grows with T while a fixed edge doesn't. In section 7's example a sharp slab makes an infinite density at any T, through modes that don't fit. Section 6 says why that matters.
- *A response that arrives late* is counted only if it arrives before the end. A delay τ in the cell's own frame just adds τ to t_0. If the delay grows with the boost, as gamma^b in the cell's own frame, then only cells with gamma^{1+b} t_0 <= T count, and N >= const × T^{d/(1+b)}. N/T still grows without limit for b < d - 1. A delay that never ends breaks (iii).
- *We use one layer of cells, not all of time.* Pairs made at different times can sit in the same modes, so for bosons we don't add layers up.

**Species 2's drag is included.** psi is the state at the *start*. If species 2 forgets psi on the way, r falls. `5_framed_drag.py`:

| Drag on species 2, per unit lab time | Response at gamma = 1, 16, 256 | r² falls as |
| --- | --- | --- |
| none | 1, 1, 1 | doesn't |
| relativistic, 0.5/gamma | 0.475, 0.475, 0.475 | doesn't |
| framed, 0.5 | 0.475, 0.0495, 0.0031 | gamma^{-2} |
| framed, 0.5 gamma | 0.475, 0.0031, 0.000012 | gamma^{-4} |

A packet needs a lab time gamma t_0 to act, so any fixed drag eats it. That's how an average law with an exactly relativistic pull escapes:

- *The parent's [section 5.2](../no-entangling/PROOF.md#52-drag-with-a-frame)* has drag c w⁵, so r falls as w^{-5} or so. Its glow is finite at first order. (iii) fails.
- *The blind solver's model 5C,* in one dimension, has constant drag 0.5. We propagated it exactly. The end-to-end response falls as 1/E (0.29924 and 0.29998 for response × E at k = 30 and 300, t = 20), and n >= r² holds at every k and time tried. The rate is finite. In 3 dimensions constant drag sits exactly at a = 2, and the solver says that the same model then diverges.

## 6. Local isn't enough: it must reach real particles

**Lemma 4 (PROVED).** Let D(X) be local in species 2: there's an algebra B of species 2's operators, away from where D(X) lives, that commutes with it, and B acting on O reaches a dense set. If D(X) isn't zero, then <psi|D(X)|O> isn't zero for some psi ⊥ O.

*Proof.* If it were always zero then, as <O|D(X)|O> = 0 too, <chi|D(X)|O> = 0 for all chi. So for a, b in B, <aO|D(X)|bO> = <b⁺aO|D(X)|O> = 0. Those vectors are dense, so D(X) = 0. ∎

That B exists is the Reeh-Schlieder theorem ([Fewster and Rejzner](https://arxiv.org/abs/1904.04051), Theorem 26). A causal law with finite T is local in this sense, because X looks back only to a bounded part of species 2's starting state. Take X = phi_1(f_1) phi_1(f_2), and split each phi_1 into a and a⁺. One of the four products responds. **So if species 2 changes the two-point function at all, in any state, however far from empty, it also changes it starting from the vacuum's own coherences.** The pull of a planet has a shadow in empty space.

**But that response may live only at the edges of the slab.** *Counterexample to "local, relativistic and not zero means an infinite steady glow" (PROVED).* Take section 7's example, but with species 2 an ordinary free field of one mass m_2 ≠ m. Species 1's field responds, as it does to a static source, and the change is local, causal and relativistic. No real particle matches: E_k never equals E_2(k). The exact occupation is n(k) = (c²/4E E_2) {|χ(E - E_2)|² + |χ(E + E_2)|²}, and |χ(w)| <= 2/|w|. So n(k) is bounded for all T at each k, and the steady rate R(k) is zero.

**And its total still grows as T³.** `6_edges.py` finds density/T³ of 6.59, 6.60 and 6.60 × 10⁻⁴ for T = 40, 160 and 640. It all comes from switching on and off, in modes too fast to notice the mismatch, E - E_2 being about 1/E. This doesn't contradict Theorem 2(a), which counts everything there at the end. It shows that **(a) on its own can't tell a steady glow from a switching effect.** (b) can: here e is as large as mu, so (b) doesn't apply.

So for a steady glow the response has to reach *real particles*: the cell should keep its response when it sits deep inside a long run, and then e can be beaten by using longer cells, if r grows with their length. For pairs at lowest order a response at timelike momentum is automatic, since a causal relativistic pull can't vanish there (parent, section 4). Beyond lowest order we have to assume it.

*This also limits the parent pages.* The growth as T³ in joint-kicks, section 4, is right, but "no steady, finite rate" needs (b) or something like it.

## 7. The assumptions can all hold together

**Example (PROVED).** Species 1 is an ordinary free field of mass m. Species 2 is T_2, a generalised free field with a smooth spread of masses, rho(m²) > 0. T_2' is a mirror copy with the opposite commutator, in its vacuum. J = T_2 + T_2' commutes with itself everywhere, so it's a classical record. During the slab let (box + m²) phi_1 = -c J.

- *(i)* It's "read J, then push species 1 by a plain number". That can't entangle anything, helpers of any size included.
- *(ii), and causal and local:* as written.
- *(iii)* a_h changes by c ∫ J against h's wave, so D(a_h) = c T_2(h's wave), which is relativistic up to the edges.
- *The glow, exactly:* n(k) = (c²/4E) ∫ds rho(s)/E_s {|χ(E - E_s)|² + |χ(E + E_s)|²}, with E_s² = k² + s and χ(w) = 2 sin(wT/2)/w. For E much less than T this tends to **pi c² rho(m²) T/E.** So N up to |k| = T grows as T³. At every k and T we tried, n(k) stays below this straight line, so Theorem 2(b) applies with e = 0. The steady rate, ∫d³k/E, is infinite.

`3_all_assumptions_hold.py`: density/T³ is 8.39, 8.45, 8.47, 8.47 and 8.48 × 10⁻⁴ for T = 32 to 512. Against T/gamma, the response of one boosted cell is the same at gamma = 10, 30 and 100 to 0.3%. In one dimension the density is 8 to 14 times the floor (5).

**For pairs (PROVED).** Toss one coin for the whole of space and use +c or -c. The one-point response vanishes. Then L*(a_g a_h) = c² J_g J_h, averaged over T_2'. For g and h without overlap, psi made by smooth T_2(g)⁺T_2(h)⁺ has r² = c⁴ N_g N_h, n_h >= c² N_h, and d = c² N_g, so (3) holds, and the glow is the same. *We have no example with ordinary interacting particles on both sides.*

**What sits just outside each assumption**

| Drop | Example | What happens |
| --- | --- | --- |
| Can't entangle | Two equal-mass fields that mix, or species 2 decaying to pairs (`4_ordinary_quantum.py`) | Dark, r = sin θ, the same for everyone |
| The helper | Swap the two species | Dark, r = 1, and products stay products. A qubit beside species 2 comes out in a Bell pair with species 1 |
| Linear | Push species 1 by the average <J> (semiclassical) | Dark, the same for everyone, never entangles |
| The same response | Framed drag (section 5) | Finite rate |
| The same excess heat, bosons | [Rare, violent flashes](../no-entangling/joint-kicks/PROOF.md): d grows without limit, and (4) is met exactly | Finite glow. Shown for separate modes. The idea of effects rare in the vacuum and violent elsewhere is Unruh and Wald's ([hep-th/9503024](https://arxiv.org/abs/hep-th/9503024)) |
| Reaches real particles | One mass m_2 ≠ m (section 6) | No steady rate at any momentum. Only switching makes particles |
| Local (not needed as such) | The blind solver's 5A: kicks that fire only on real particles of species 2 | Dark. D(X)O = 0, so there's no cell with r > 0. It leaks outside the light cone |
| (ii) | Gravity on in a bounded box only | Use the lattice count in joint-kicks: the same growth, per unit volume |

## 8. Where "can't entangle" does its work

Only in (1), and only for responses that *take away* energy from species 1's observable: a_h, a_g a_h, and one form of a_g⁺a_h. Those are the ones that a law running steadily in time has, because real matter coming in makes real particles going out. (2) gives nothing for them: for a_g a_h its right side is (1 + n_g) times the occupation of h *with psi there*, which is fine with a dark vacuum. So an ordinary interaction isn't caught.

`4_ordinary_quantum.py`, part A: mix two fields by an angle 0.4, then add random shifts of species 1 with mean number n_c. The response² is 0.15165. The qubit's partial transpose has a negative eigenvalue at n_c/r² = 0, 0.25, 0.5 and 0.9, and none at 1, 1.1 and 2. *So n >= r² is exactly the price of not entangling here.*

For a_h⁺ and a_g⁺a_h⁺ quantum mechanics alone gives the bound. An ordinary law has those responses only while it's being switched on or off.

## 9. One space dimension, and adding up layers of time

**Proposition 5 (PROVED). One-point responses.** Let psi's distribution in energy and momentum have a density at most w_max. Write <O|D(a_h)|psi> = ∫dmu h* c(k). Suppose that this holds, moved along, for *every* packet h and every copy of psi shifted within a stretch T/2 of the slab, for boosts with gamma t_0 <= T. Then for each such Λ

  **n(k) >= (T/2) |c(Λ⁻¹k)|² / [2E_k (2 pi)^{d+1} w_max].**  (8)

*Proof.* By (1) with B = 1, n_h >= ‖J_h‖², where J_h is the part of L*(a_h)⁺O at right angles to O. Let psi_b be Λpsi shifted by b. For any chi, <chi|psi_b> is the Fourier transform of a function f with |f|² <= w_max w_chi, so ∫db |<chi|psi_b>|² <= (2 pi)^{d+1} w_max ‖chi‖². Put chi = J_h and keep only shifts in the slab. By Parseval in space at each time, the left side is (T/2) ∫dmu |h c(Λ⁻¹k)|²/(2E). It holds for all h. ∎

So n(k) >= const × T/E for E up to const × T. In one dimension **N/T grows as log T: no finite rate.** This is a bound on each mode at late times, so switching can't fake it. In section 7's example (8) is an equality, with the full T in place of T/2, for the shape of psi that's best. Numerically N/T rises by 0.0759 and 0.0762 per decade, against 0.0762 predicted.

**Fermion pairs.** With a helper of many levels, (8) holds for <O|D(a_g a_h)|psi> = ∫dmu h* c too, when g moves with psi. *Proof.* Take shifts b on a fine grid and numbers z_b. Use Lemma 1 for lists (the matrix of L*(A_j⁺A_i) is positive), with O and a_h first, then z_b psi_b and a⁺_{g_b}. This gives |Σ z_b <O|L*(a_{g_b} a_h)|psi_b>|² <= n_h Σ z_b* z_b' <psi_b|L*(a_{g_b'} a⁺_{g_b})|psi_b'>. Now a_{g_b'} a⁺_{g_b} = <g_b', g_b> - a⁺_{g_b} a_{g_b'}, and the last part is a positive matrix that L* keeps positive. So the sum is at most Σ z_b* z_b' <psi_b|psi_b'> <g_b', g_b>. An entrywise product with a positive matrix whose diagonal is 1 doesn't raise the norm. So the bound is the one for psi_b alone. ∎

**But n(k) <= 1 for fermions.** So (8) can hold only up to T of about 4E (2 pi)^{d+1} w_max/|c|². *A law that can't entangle can't have the same non-zero pair response of a fermion at every place in the slab for ever.* The modes fill up. Theorem 2 needs just one good cell per boost, so it isn't touched.

**Boson pairs, with no steadiness assumed: OPEN in one dimension.** Layers of time bring in n_g itself. At best we'd get n(1 + n + ...) >= const × T/E, which allows n of about sqrt(T/E), and so N of about T. If modes fill steadily, Theorem 2(b) covers it.

**The blind solver's assumption H5.** They assumed a bound, uniform in the boost, on the response matrices of many cells. *For Theorem 2 it isn't needed:* one cell per boost and (iii) do the job, for the total in 2 and 3 dimensions, and for a steady rate in every dimension. For one-point and fermion responses it follows, as above. For boson pairs it can't be derived from (iii), since it includes the glow itself. So for boson pairs their bound on each mode, n(k) >= const × T/E, rests on H5, and we can't remove it.

## 10. How this differs from "nothing or infinitely much"

KNOWN: if the vacuum's final state looks the same to every observer, n(k) can't depend on k. So N is zero or infinite. [Myrvold](https://arxiv.org/abs/1709.03219) puts it that production "cannot be kept finite". [Piccione](https://arxiv.org/abs/2610.10980) has "either zero or infinite". It's traced back to Pearle in 1990 (see [SEARCH.md](../paper/SEARCH.md); we haven't opened that chapter).

- *That argument assumes the glow is relativistic.* We don't. n(k) can be any function, with a rest frame, spikes, anything. D has the glow taken out.
- *That argument allows "nothing".* Here a response forbids it.
- *It needs no "can't entangle".* Ours fails without it.
- *What they share* is the endless volume of velocity space. That part is theirs.

If you assume that the whole two-point function is relativistic, not just the change, you're back to the known argument, and (1) only rules out "nothing".

## 11. What this says about gravity

- *The observable.* Take species 1's two-point function <phi_1(x) phi_1(y)>. Its stress tensor T_1 is read off from it by letting x tend to y. Knowing T_1 alone isn't enough for bosons, because the heat condition is on n(k) of a packet.
- *What's needed.* Species 2's gravity must change the two-point function of an *empty* receiver. A time-varying field of gravity does that in any theory where it acts on T_1 as a field: it can make pairs. At lowest order the response is Einstein's, at timelike momentum (parent, section 4).
- *What isn't needed.* Weak fields, one kick at a time, or Gaussian noise.
- *What's lost.* It's flat space with free outgoing particles, so there are no horizons, no expansion, and no gravity of the glow itself. A weak pull gives r of order G and a floor of order G². The glow must be *infinite* only if (iii) holds at every boost. If it's known only up to Γ, (5) and (6) are the claim.
- *An ordinary static pull says nothing here.* Orbits and lab tests see spacelike momentum. Lemma 4 ties them to the vacuum, but only up to edge effects.
- *Models for slow masses* can't make pairs, so r = 0 and the theorem says 0 <= 0.

## 12. Weakest steps

1. **(iii) is about the exact, end-to-end response, at every boost and for every T.** We can't derive it from "the pull is Einstein's". Drag with a frame shows that it can fail. A finite glow is itself a medium with a rest frame, so in a real theory it would tend to spoil (iii).
2. **For bosons (iii) includes the heat.** Without that the result is false in a model of separate modes. Whether a local, causal law with an exact response can escape that way is open.
3. **From a run to a steady rate.** Theorem 2(b) assumes that modes fill steadily and that switching adds little. Theorem 2(a) doesn't, but switching alone can make its T³.
4. The helper.
5. For boson pairs in 1 dimension, no result on the rate.
6. Domains of unbounded operators are handled by assuming finite occupations on a common domain. A specialist should check that.
7. "Reaches real particles" is an assumption beyond lowest order.
8. Lemma 2 in this form, Theorems 2(b) and 3, Lemma 4 and Proposition 5 have had no referee at all.
