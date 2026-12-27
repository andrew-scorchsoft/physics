# Can a non-entangling, causal, Lorentz-invariant-on-average coupling create particles at a finite rate? (blind answer)

## Answer

**Read strictly, no. With any small relaxation, yes.**

- If the four properties hold exactly, and "the average response" means the *end-to-end* response (what a disturbance
  of species 2 does to species 1 later, in every state of species 2), the rate is infinite. PROVED below for one-point
  responses, for Bose pairs and for Fermi pairs, given hypotheses H1 to H5. Rare, violent, joint Kraus operators don't help.
- The bound holds for the average of N itself, not only for N squared.
- The size of the bound is set by a dark-count amplitude that can be exponentially small. So exactness decides it: let any one of
  (a) exact Lorentz invariance, (b) strict locality, (c) relativistic free motion of species 2, or, for bosons only, (d) "in every
  state", slip a little, and a finite rate becomes possible. Examples are below, each with its limits.

No specialist or second agent has checked any of this. The proofs are mine and unrefereed.

## 1. Set-up and exact hypotheses

Species 1 starts in its vacuum. Let L be the resulting map from states of species 2 to states of species 1
after the process has run for a time T, and L* its dual. n_h(X) is the mean number of species-1 particles in mode h when
species 2 started in X. "Vac" means species 2 started in its vacuum O. Particle number is defined by the free fields.
d is the number of space dimensions, dmu(k) = d^dk/((2pi)^d 2E_k), and U is the Poincare group acting on one-particle and pair states.

- **H1 (no entangling).** L sends states of species 2 plus a helper to states that are PPT between species 1 and the helper.
  A qubit helper beside species 2 is enough for Theorem A.
- **H2 (locality).** For compactly smeared fields, L*(phi_1(u)phi_1(v)) = constant + D(u,v), where D(u,v) is an operator
  local to a bounded region of species 2. If the change is a kernel on phi_2(y)^2, D is that smeared phi_2(y)^2. Here phi_2 is the
  **free** field, that is, the response is expressed through the initial data.
- **H3 (invariance).** D is Poincare covariant: D(U u, U v) = U D(u,v) U^-1. The constant need not be.
- **H4 (non-zero).** D is not a multiple of the identity.
- **H5 (finite duration only).** Covariance holds for boosted cells that fit in the time slab. For the rate, response matrices
  of well separated cells have a bound that is uniform in the boost and the number of cells.

**Correlations assumed relativistic:** the change in the two-point function <phi_1(x)phi_1(y)>, with x and y allowed to
differ, as a functional of the *initial* state of species 2, including its vacuum-to-pair coherences. Noise, and so
the vacuum value of the two-point function, is not assumed relativistic. I haven't closed the case where only phi_1(x)^2 at
coinciding points is known.

## 2. The key inequality. PROVED

For psi normalised and orthogonal to O, and any modes g, h of a Bose field:

    |Tr[ a_g a_h L(|psi><O|) ]|^2  <=  n_h(vac) * (1 + n_g(psi))          (needs PPT)

*Proof.* Feed in (O|0> + psi|1>)/sqrt2 with a qubit helper. The output has blocks P = L(|O><O|), Q = L(|psi><psi|),
R = L(|psi><O|). PPT says the partially transposed block matrix [[P, R],[R^+, Q]] is positive, so R = P^(1/2) W Q^(1/2) with
||W|| <= 1. The modes commute, so the trace equals Tr[a_h R a_g] = Tr[(a_h P^(1/2)) W (Q^(1/2) a_g)]. Cauchy-Schwarz gives
Tr(P a_h^+ a_h) * Tr(Q a_g a_g^+). QED.

Complete positivity alone puts P and Q the other way round and says nothing about the vacuum. That is why an ordinary
(entangling) relativistic interaction escapes.

The same split gives:

| Response | Bound on its square | Extra input |
|---|---|---|
| a_h (one-point response, to any local operator of species 2) | n_h(vac) | none |
| a_g^+ a_h | n_h(vac) n_g(psi) | PPT |
| a_g^+ a_h^+ | n_g(vac) (1 + n_h(psi)) | complete positivity only |
| Fermi, any bilinear | n_h(vac) (or n_g(vac)) | none, since occupation is at most 1 |

**N versus N squared.** The obvious Cauchy-Schwarz bound gives |C|^2 <= <n_g n_h>(vac), which is N^2-like and really can
diverge while N stays finite (section 5D). The split above bounds N, at the price of the factor 1 + n_g(psi).

Numerics (`1_inequality.py`): 4,000 random entanglement-breaking maps never violate it (largest ratio 0.06, so that is a weak test).
An entangling transfer map violates it, as it should. The violent family saturates it to 1.000, so it can't be improved.

## 3. Theorem A: exact invariance gives infinite density. PROVED under H1 to H4, all boosts allowed

1. By H4, D(u,v) is not a multiple of the identity for some compact u, v. By the Reeh-Schlieder theorem a local operator that maps O to a multiple of
   O is that multiple of the identity, so D(u,v)O has a part along some psi orthogonal to O. (For a smeared phi_2^2 it is a pair
   state, by direct calculation.) So one of the four Bose bilinears has a response of size kappa > 0. Say its "vacuum" mode is h.
2. Apply a boost U to g, h, psi. By H3 the response is still kappa. Also n_{Ug}(U psi) = n_{Ug}(vac) + d0, with d0 the same
   for every boost, because the change is covariant even though the vacuum part isn't.
3. For any occupation function n(k) >= 0 of the translation-invariant vacuum output,
   integral over the Lorentz group of n_{Uh}(vac) = const * integral dmu(k) n(k), by invariance of dmu.
4. Suppose the density of created particles is finite. Then the right side is finite, for h and for g. So n_{Ug}(vac) > 1 only
   on a finite-measure set of boosts. Off that set, section 2 gives n_{Uh}(vac) >= kappa^2/(2 + d0) > 0. The rest of the group has infinite
   volume, so the integral diverges. Contradiction. QED.

Linear and Fermi responses don't need step 4's bound on n_g(psi).

## 4. Theorem B: the rate itself. PROVED under H1 to H5

Take translates b of one boosted cell (g, psi) on a lattice in space-time, with fixed h, and a helper with one level per cell. The
split of section 2 gives sum_b |C_b|^2 <= G n_h(vac), where G collects the cells' overlaps and occupations and is uniform by H5. By translation
covariance C_b = integral dmu(k) h*(k) e^{ikb} c(U^-1 k). Averaging over the lattice offset and using Parseval in space turns the sum
into (T'/v0) * integral dmu |h|^2 |c(U^-1 k)|^2 / 2E_k, where v0 is the cell's invariant volume and T' the usable time. This holds for all h, so

    n_T(k) >= const * T / E_k      for every k with E_k <= const' * T (the boosted cell must fit in the slab).

So density/T >= const * integral up to E ~ T of d^dk/E_k, which grows like log T in 1+1 dimensions and T^2 in 3+1. **No finite
rate can bound it.** H5 is the weakest hypothesis: I assume the uniform bound, and don't derive it.

## 5. What each relaxation buys

**A. Strict locality dropped (tails faster than any power). Rate exactly zero.** Let F have momentum support compact and
inside the positive-energy region around the shell, so phi_2(F) is a pure absorber. Flash at rate proportional to the Poincare measure in every
place and frame. The Kraus operator is (local kick on 1) x phi_2(F). It is a product, so nothing is
entangled. The map is fully Lorentz invariant, species 2's vacuum never clicks, and species 1 is never created from the joint
vacuum, but a real species-2 particle does cause kicks. The dynamics is exact. F has tails, so causality fails by the size of the tails, and the
response is to the two-point function of species 2, not to phi_2(y)^2 at a point. PROVED (one-line algebra), modulo routine domain questions.

**B. Tiny departure from invariance, strictly compact detectors.** Cut F off at a compact size L. Now there are dark counts, as
Reeh-Schlieder demands, but they collapse fast with L. Let L grow slowly with the frame's rapidity. NUMERICAL, 1+1, m = 1 (`3_local_detector.py`):

| L (units of 1/m) | dark counts / signal | largest error in one-particle amplitude |
|---|---|---|
| 20 | 1.2e-6 | 5.4e-2 |
| 40 | 1.7e-9 | 1.3e-2 |
| 80 | 8.8e-15 | 2.5e-3 |
| 160 | 1.1e-20 | 2.8e-4 |

Summed over frames, fixed L (exactly covariant) grows without limit with the rapidity cut, as Theorem A says. With L doubling every
2 units of rapidity the sum settles at once (5.0e-6 per flash density, and per particle per kick). The error in Lorentz invariance is
uniformly small in all frames, and a larger starting L makes it as small as you like. Bose or Fermi, gentle kicks, no violence needed.
*Limit:* each flash is causal from 2 to 1 if the kick sits in the future of the whole window. But the after-effect of an extended
detector on species 2 itself may carry a signal inside the window (the "impossible measurements" problem), which could reach species 1 through a second
flash. So strict causality is shown only to first order in the flash rate. Fewster, Jubb and Ruep (arXiv:2203.09529, abstract read) show every
local observable of the linear scalar can be measured asymptotically with locally coupled probes, which suggests this can be repaired.
I haven't done it.

**C. Response relativistic only as a kernel on the *actual* phi_2 field.** Exact, Gaussian, 1+1, causal at every order (`2_damped_gaussian.py`).
Species 2 loses particles at a constant rate gamma in a preferred frame. Its drift is (d_t+gamma)^2 - d_x^2 + m_2^2, which is causal,
and its vacuum is stationary. A noisy local measurement of phi_2 drives species 1:
(box + m_1^2) phi_1 = -g phi_2 on average, so <phi_1 phi_1> changes by an exactly relativistic retarded kernel on the actual
<phi_2 phi_2>. Complete positivity and PPT are both checked, with D_11 D_22 = g^2/4 and D_22(k) = gamma E_2. The creation rate per
mode falls as 1/k^2 and the total converges: 0.02442 at cut-offs of 1,000 and 10,000 (g = 0.3, gamma = 0.5, m_1 = 1, m_2 = 1.7).
Exact propagation agrees with the spectral formula to 7 figures. With gamma = 0, even the best noise gives a
total growing like log(cut-off). *Reading matters:* this model meets the four properties if property 3 is read this way and
species 2's own damping isn't counted against it. Its end-to-end response falls as 1/E, so it isn't invariant and the
theorem isn't contradicted. In 3+1 the same model diverges, so this loophole is shown only in 1+1.

**D. Bosons, invariance only in the response to weak disturbances of the vacuum.** Rare, violent kicks. With A(F) the smeared phi_2^2
whose F absorbs pairs only, use L = a + s A(F), so the click rate is a^2 + 2as phi_2^2(Re F) + s^2 A^+A. The middle term is exactly quadratic.
The last vanishes on the vacuum and on one-particle states. Kick species 1 with a random-sign displacement of mean number g/(a s), and
let a fall with rapidity. Add the quadratic Hamiltonian on species 2 that cancels the
cross term in the Lindblad equation, and species 2's vacuum is exactly stationary. The linear response is exactly invariant, <N> is proportional to the sum over frames of a, which is **finite**, and
the N^2-type sum diverges. The price is that a colliding species-2 pair of rapidity eta makes about 1/a(eta) particles, without limit, so property 3 fails in
those states. Section 2 says this is forced: any finite-N example must have it. It fails for fermions and for one-point responses. Like A, it
has tails. A strictly local version with exactly invariant linear response is open.

## 6. Lowest order versus exact

At lowest order the inequality reads (creation rate of 1 at momentum Q) x (absorption rate of 2 at Q) >= |response(Q)|^2. Both creation
rates can then be made finite by letting species 2's *absorption* grow with the boost, which is separate from its creation. So lowest order
alone doesn't settle it. (Scaling argument, not a written proof.) Exactly, an absorption probability can't exceed 1, which is what
||psi|| = 1 supplies in section 2. If instead species 2's absorption and emission are tied together, as for real (Hermitian) noise, that noise heats
species 2, which feeds back into species 1. In the Gaussian case the exact bound is g^2/(4D) + g^2|G|^2 D >= g^2|G|, constant on the
mass shell, so species 1 diverges however D is chosen.

## 7. Attempts to break it

- *Move all the noise to species 2:* fails exactly (section 6), works at lowest order.
- *Violent kicks:* beat N^2-type bounds, and beat N only if property 3 fails for real pairs (5D).
- *Choose a response invisible on species 1's mass shell:* then no particles are made at late times, but H4 fails for the particle modes. Local
  fluctuations of phi_1 still diverge in the Gaussian case (same minimum, integrated over all momenta).
- *Product Kraus operators that only convert 2 into 1:* rate zero, but not strictly local (5A).
- *Unitary coupling:* evades it by entangling, as it should.

## 8. Weakest steps

1. H5's uniform bound in the finite-rate theorem is assumed. Theorem A doesn't need it, but needs covariance for all boosts.
2. H2 needs the response as a local functional of the *initial* species-2 state. Someone who reads property 3 as 5C does will answer "yes, finite" in 1+1.
3. Strict causality to all orders in example 5B isn't shown.
4. Operator domains for unbounded fields are treated formally.

## 9. Sources opened

- Fewster and Rejzner, arXiv:1904.04051, Corollary 27: all nontrivial sharp local tests have dark counts (from Reeh-Schlieder).
- Falcone and Conti, arXiv:2509.11599, eq. 9: bounds a local detector's click probability in any state by its dark counts. Close in spirit to
  section 2, but has one system, no PPT and no Lorentz sum.
- Fewster, Jubb and Ruep, arXiv:2203.09529 (abstract only).
- Diósi, arXiv:2404.07723 (abstract only): decoherence and diffusion terms diverge in relativistic extensions of Markovian classical-quantum
  dynamics. This is the same obstruction, for a narrower class of models.

I didn't do a full novelty search, so nothing here is claimed as new.

## Files

`1_inequality.py`, `2_damped_gaussian.py`, `3_local_detector.py`, each with saved `.out`.
