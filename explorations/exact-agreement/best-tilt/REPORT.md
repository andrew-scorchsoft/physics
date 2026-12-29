# Does the best way of slicing time reveal the signal speed? (D244)

29 December 2026. Worked out by one Claude agent. No specialist has checked it, and no second agent has refereed the proofs.

> **Checked by [a fresh referee](../referee-3/REPORT.md), 29 December 2026: correct with small repairs.** (1) For fermions, even single-site operators can't detect a parity string, so allow odd test operators or define locality on intervals. (2) The flattened Chern insulator has exponential tails, so it's outside the finite-range hypotheses, and its slab result is numerical only. (3) "Largest group velocity: Right" is argued for one translation-invariant band only. (4) The time-dependent version needs a speed that's uniform in the starting time. (5) "No more and no less" holds up to tails whose length grows without limit near 1/v. The referee also proves the result for rings, which nobody else has checked.

## Short answer

**Yes for chains.** Over all families of local advances, the largest allowed tilt between neighbouring clocks is exactly 1/v, where v is the Lieb-Robinson speed of H itself. If signals travel at different speeds left and right, each direction has its own limit. PROVED here with written proofs, unrefereed.

**Partly for higher dimensions.** The bound "tilt at most 1/v" holds in any dimension. Reaching it is proved only in outline, and only when the clocks vary along one direction. For clocks varying in all directions it is open.

**What it means.** Asking for exact agreement by local rules gives back the signal cone, no more and no less. But the lattice, its distances and "local" all went in at the start. The theorem says two descriptions of one cone are equivalent. It doesn't create causal order from nothing.

It doesn't meet the repo's bar.

## 1. Set-up

A chain of N sites, open ends, H = sum of terms of range at most r and bounded norm. Fermions are allowed, with even operators. α_t(O) = e^{iHt} O e^{-iHt}. Constants must not depend on N or on position.

**Speed v.** The smallest number such that for every v' > v there are C, μ > 0 with

    ‖[α_t(A), B]‖ ≤ C ‖A‖‖B‖ exp(−μ(d − v'|t|))      for all t, all single sites A, B at distance d.     (LR)

This is an operator-norm, worst-case, whole-H speed. In one dimension the single-site bound gives the same form when A and B are any operators on two half-lines d apart: average over unitaries one site at a time and add up the geometric series. (That single-site bounds are enough is KNOWN: Wilming and Werner 2006.10062.) v_R and v_L are the same with signals going right or left only.

**Slicing family of tilt δ.** A unitary U(T), differentiable in site clocks T = (T_x), with
- U(t,...,t) = e^{−iHt};
- advances h_x = i(∂_x U)U† obeying ‖[h_x, O_y]‖ ≤ C‖O_y‖ e^{−ν|x−y|} whenever |T_x − T_{x+1}| ≤ δ everywhere, with C, ν > 0 that may depend on δ but not on N or T.

Exact agreement is automatic, because U is a function of T. Only locality is a real demand. δ_max is the supremum of δ over all families.

## 2. No family beats 1/v (PROVED, any dimension)

**Theorem 1.** A family of tilt δ implies (LR) for every v' > 1/δ. So δ_max ≤ 1/v.

*Proof.* Let B sit at y and A at distance d, and take t > 0. Pick R. Let T* be the tent T*_x = min(t, max(0, t − δ(|x−y| − R))).
1. *From flat t to the tent.* Along the straight path only clocks with |x−y| > R move, each by at most t, and the path never breaks the tilt limit. Since ∂_x(U†O_BU) = i U†[h_x, O_B]U, the total change in U†O_BU is at most t Σ_{|x−y|>R} C e^{−ν|x−y|}.
2. *From zero to the tent.* U(0) = 1. Only clocks with |x−y| < R + t/δ move. So ‖[U(T*), O_A]‖ ≤ t Σ C e^{−ν|x−A|} over those x.
3. Add the two with R = (d − t/δ)/2. The commutator is at most C' t e^{−ν'(d − t/δ)/2} for any ν' < ν. The factor t is absorbed by raising the speed slightly above 1/δ. ∎

Errors grow only linearly in time, because each clock is moved once. A tent leaning on one side gives the left and right versions. Starting from a flat slice at t₁ gives the two-time speed for time-dependent H.

## 3. A family that reaches 1/v on a chain (PROVED)

Cut the chain into blocks of length L with cuts c_1 < c_2 < ... Block j lies between c_{j−1} and c_j. Let H_{>j} be H with every term touching anything left of c_j removed, and E_j(s) = e^{−isH_{>j}}. With T_j the average clock in block j and s_j = T_{j+1} − T_j, define

    U(T) = E_{M−1}(s_{M−1}) ··· E_2(s_2) E_1(s_1) e^{−iHT_1}.

In words: run everything to the first clock, then everything right of cut 1 to the second clock, and so on.

- Equal clocks give e^{−iHt} exactly. U is analytic in T.
- Since E_j commutes with H_{>j}, the advance of block j is

        h_j = P_j E_j(s_j) K_j E_j(s_j)† P_j†,    K_j = H_{>j−1} − H_{>j},   P_j = E_{M−1}···E_{j+1}.

  K_j is local, h_j never reaches left of block j, and it depends only on clock differences to its right. Site advances are h_j/L.

**Lemma (the cut costs nothing).** Let O be supported left of c_j + a and B right of c_j + b, with b > a ≥ r. Then for |s| ≤ σ

    ‖[E_j(s) O E_j(s)†, B]‖ ≤ G ‖O‖‖B‖ exp(−μ(b − a − v'σ)),    G = const × (1 + σ).

*Proof.* Let H_c = H_{≤j} + H_{>j} and k = H − H_c, a bounded term within r of the cut. Put V(s) = e^{iH_c s}e^{−iHs}. Then V' = −iV α_s(k), so V is generated by the cut term evolved with **H itself**. By (LR), ‖[V(−s), B]‖ ≤ σC‖k‖‖B‖e^{−μ(b−r−v'σ)}. Now e^{−iH_c s} = V(−s)e^{−iHs}, and H_{≤j} commutes with B. So the commutator equals that of V(−s)α_{−s}(O)V(−s)† with B, which is at most 2‖O‖‖[V(−s),B]‖ + ‖[α_{−s}(O),B]‖. ∎

This answers one question in the brief. A cut could make a boundary mode with its own speed, but that speed never enters. How far things get *away* from the cut is set by H's own speed.

**Theorem 2.** For every δ < 1/v this family has tilt δ, once L is large enough. So on a chain **δ_max = 1/v**.

*Proof.* Fix v' with v < v' < 1/δ. Neighbouring averages differ by at most σ = δL. Follow X, starting from K_j, as E_j, E_{j+1}, ... act on it.
- Split X into pieces, the piece at w being supported left of w. (Averages over the far side give pieces whose norms are controlled by commutators.) Pieces left of c_i commute with E_i and every later factor, so they are frozen.
- Let N_i = Σ_{w>c_i} e^{ν(w−c_i)}‖piece at w‖ just before E_i acts, with 0 < ν < μ. By the Lemma, E_i multiplies this weight by at most Q e^{νv'δL}, where Q is a power of (1+δL) times a constant. The next cut is L further on, which gives back e^{−νL}. So

        N_{i+1} ≤ λ N_i,    λ = Q(L) e^{−ν(1−v'δ)L},

  and λ < 1 for large L, because v'δ < 1.
- Then h_j = (part left of c_{j+n}) + (part of norm at most λⁿ e^{νr}‖K_j‖), since later unitaries don't change the norm of the rest. So the reach falls off exponentially, with constants free of N, M and T. ∎

The mechanism: in each step the tail can run δL·v < L, while the cut moves on by L. The tail always loses the race. At vδ > 1 it can ride along for ever.

**Refinement.** Rising clocks are limited by one direction of travel and falling clocks by the other. The allowed slopes are the open interval (−1/v_L, 1/v_R), the space-like slopes of the true cone.

**Time-dependent H.** Replace E_j(s_j) by the evolution of H_{>j} from T_j to T_{j+1}. The proof is unchanged, with v the two-time speed and the cut term's strength bounded over the time window.

**The limit itself isn't reached (short argument, free chain).** The front of a free chain is t^{−1/3} times a function of (d−2t)/t^{1/3}. Exponential tails at δ = 1/2 would force a sharper front. Close to the limit, with ε = 1 − vδ, our family's tail rate falls like ε^{3/2}. Theorem 1 only forces a rate no better than about ε^{1/2}. The best exponent is open.

## 4. Which speed? Definitions that fail

| Definition of v | Verdict |
| --- | --- |
| Whole-H, operator norm, uniform constants, as in (LR) | **Right** on chains. PROVED |
| Speed of the switched or pulsed rules actually used | FALSE. Referee 2's pulses E, O, O⁻¹, E⁻¹ have two-time speed 0. Their old rule has a tiny tilt limit, while the cut family allows *any* clock differences and reaches 2 sites (test 4a) |
| Largest speed over H and its restrictions to regions | FALSE in two dimensions. A flattened Chern insulator H = h/‖h‖ has e^{−iHt} = cos t − iH sin t, so its speed is 0. Cut to a half-plane, it has an edge mode moving at about 1 site per unit time. With clocks varying across the cuts, any tilt works (test 4b) |
| Speed in one state, such as the Fermi speed of a dilute gas | FALSE. It can be close to 0 while δ_max stays 1/2. Advances are operators and must work in every state |
| Typical speed in a random chain | FALSE. An infinite random chain contains arbitrarily long clean stretches. Uniform tails see those, so δ_max is at most the clean chain's 1/v even if typical signals never spread |
| Largest group velocity, free fermions | **Right**. With hopping of finite range, shifting the momentum contour by iκ bounds the kernel by exp(−κd + t max|Im E(k+iκ)|), and the resulting speed tends to max|E'| as κ → 0 |

## 5. Higher dimensions

- **Clocks varying along one direction n (PROOF OUTLINE).** The same construction with half-spaces should give a maximum tilt of 1/v(n), with v(n) the speed of H in direction n. All directions together give the convex hull of the cone. The outline needs the half-space sums to converge, by mixing the directional bound with an ordinary one. I haven't written that out.
- **Clocks varying in every direction: OPEN.** The simple recursion cuts H to corners, and then movement *along* cuts matters. For the Chern example that family stops at 1/v_edge. Counting how many modes each clock contour carries shows no obstruction to going further, but I have no construction. What's known in general is only the crude D242 value 1/(2eκJ).
- Rings and other closed spaces are not covered, since the cut family needs a first block.

**CONJECTURE.** δ_max = 1/v in any dimension with v from H alone. The flattened Chern insulator is the test: does a family exist at every tilt, for clocks varying in both directions?

## 6. Numerical tests

| Test | Result (NUMERICAL) |
| --- | --- |
| `cut_family.py A`, diagonalisation, 384 sites, v = 2, uniform ramp | Tails at 256 sites for L = 16: 1.9e-13 at v·tilt = 0.8, 2.3e-6 at 0.9, 0.034 at 1.0 (slow, not exponential), 0.46 at 1.1 (flat). The change sits at 1.0 for L = 8, 16 and 32 |
| Tail rate | Close to arccosh(1/x) − √(1−x²) with x = v·tilt, the decay of a signal along the tilt line. Fitted 0.105 against 0.093 at 0.8. Fits run high, as expected from a power-law prefactor. The formula is an observation, not a proof |
| `B`, 20 random and zigzag settings | None worse than the ramp |
| `C`, speeds 3.2 and 1.617 | Rising clocks fail between tilts 0.29 and 0.35 (1/3.2 = 0.3125). Falling clocks still decay at 0.55, are marginal at 0.62 and fail at 0.75 (1/1.617 = 0.618) |
| `second_method.py cut`, step-by-step integration and numerical derivatives of U | Same tails to two figures: 7.7e-5 and 7.6e-8 at 0.8, 0.47 and 0.46 at 1.1 |
| `second_method.py smooth`, a different family (smooth switches, no blocks) | Decays at 0.7 and 0.9, flat (0.10) at 1.1. Same threshold |
| `spins.py`, 10 interacting spins, no exact solution | Equal clocks right to 2e-14. Curvature about 4e-6 against a commutator of 1.8. Tail at the far end 1e-9 at tilt 0.1, 1e-5 at 0.2, order 1 at 0.8 (averaged, not worst-case, norm). Too small to test the threshold |
| `two_traps.py` | (a) Clocks random in [0,1000]: advances reach 2 sites beyond their block. (b) Slab tails stay near 2e-9 at 24 sites for tilts 0.1, 10 and 1000, while the edge mode travels 33 sites by t = 30 |

The numbers can't test "no family beats 1/v". That rests on Theorem 1. All scripts ran in about a minute or less.

## 7. What it means, soberly

**"The causal cone is the largest tilt on which observers slicing history differently can all agree using local rules."** On a chain this is now a theorem, with three riders.

1. *It presupposes locality.* Sites, their distances and the split into subsystems are inputs, and so is a preferred equal-time evolution. Agreement then fixes the *slope* of the cone in those units. It recovers causal order as far as "outside the cone nothing arrives" goes. It doesn't derive which sites are neighbours.
2. *It's an equivalence.* Lieb-Robinson plus cutting gives one direction, and domain of dependence gives the other. Someone who already trusts both will find the statement natural.
3. *Whose cone?* The fastest thing's. If two species share clocks, the faster sets the limit, even if it's rare or weakly coupled. Give uncoupled species separate clocks and each gets its own cone. Nothing here makes the cones agree. A single speed for everything, as in relativity, is a further fact and stays unexplained.

**What it adds to the records programme** ([BRIDGE.md](../../shared-geometry/BRIDGE.md)). Its first row supplies the graph and which channels exist. This result lets reachability be read off the local rules instead: on a chain, "can the clocks be run this far apart by local rules?" and "can a signal get there?" have the same answer, up to exponentially small tails. It gives an upper bound on what can influence what. It doesn't supply event density, matched events, volumes or a metric, and it doesn't detect a hidden relay that isn't in H.

**What it doesn't give.** Lorentz symmetry (a lattice has a preferred slicing, and v may depend on direction), geometry beyond the lattice's own, curvature, gravity, or a reason for any value of v.

## 8. Earlier work (sources opened 29 December 2026)

- **Haah, Hastings, Kothari and Low, 1801.03922**, Lemmas 5 and 6. Patching: U_{AB} U_B† U_{BC} is close to U_{ABC}. A footnote defines the speed as an infimum, as here. They credit Osborne (quant-ph/0508031) and Michalakis for the cut unitary "generated by some time dependent Hermitian operator of small support". Our Lemma is that tool, so KNOWN in substance. They use it for circuits, not clocks.
- **Bachmann and Bluhm, 1508.05254** (abstract, introduction). The same cut factorisation in any dimension. The natural starting point for section 5.
- **Ranard, Walter and Witteveen, 2012.00741** (introduction, classification theorem). On a line, any locality-preserving map of index zero can be blended into the identity and generated by a quasi-local Hamiltonian. This gives interpolation between different times on two sides. It doesn't give the smallest width, which is what the tilt limit is.
- **Wilming and Werner, 2006.10062** (abstract). Lieb-Robinson bounds hold in exponential form if and only if interactions decay exponentially. A converse about interactions, not slicings.
- **Lienert and Tumulka, 1706.07074** (sections on (IL) and (PL), and 3.3). The closest in spirit. For evolutions between curved surfaces in relativistic space-time they define interaction locality and propagation locality, and conjecture that the first, with no particle creation from the vacuum, implies the second. Theorem 1 is a lattice relative. Light cones are given in their setting.
- **Petrat and Tumulka, 1308.1065** (Theorem 8, section 7.1). Consistent multi-time equations with a cut-off on space-like settings, and domains of dependence.
- **Erickson and others, cs/0206002**, and **Gopalakrishnan and others, 1604.01081**. Tent meshes: slopes under the "cone constraint". They take the speed as given.
- **Rudner and others, 1212.3324** (abstract). Edge modes of driven systems despite trivial bulk bands, the background to test 4b.
- **Modular theory.** I found nothing relevant and didn't look deeply.

*Searched:* about 45 arXiv API queries; INSPIRE lists of papers citing 1308.1065 and 2012.00741, and part of the list for 1801.03922 (titles only); three web searches. The terms included Lieb-Robinson with Tomonaga-Schwinger, multi-time, many-fingered time, local clocks, foliation, tilted slices and tent pitching. **We found no earlier example** of "largest tilt = 1/Lieb-Robinson speed". The parts are all standard, so an expert may know it as folklore. This isn't a full search.

## 9. Bottom line

**Best single statement.** *For a quantum spin or fermion chain with bounded finite-range H, let v be its Lieb-Robinson speed. Unitaries U(T) with e^{−iHt} at equal clocks and advances with exponential tails, uniform in system size, exist for all clock settings of slope up to δ if δ < 1/v, and don't exist if δ > 1/v.*

**Hypotheses.** Open chains of any length (on an infinite chain the advances exist, though U itself is only formal); finite range and bounded terms; a uniform operator-norm speed; tails whose length may grow as δ → 1/v; site clocks averaged over blocks inside the construction.

**Labels.** Theorem 1 and Theorem 2: PROVED, written here, unrefereed. Direction-by-direction limits in higher dimensions: outline only. Full higher-dimensional version: CONJECTURE. "The tilt limit of any given family is the cone": FALSE (D242). Cut and patching tools: KNOWN.

**Weakest step.** For the claim as physics: the step beyond one dimension. For the proof: the weighted bookkeeping in Theorem 2, which a fresh referee should check first, with the passage from single-site to half-line bounds.

**Who would use it.** People who simulate chains with different regions at different times get a sharp rule: blocks may run ahead by almost L/v. People building lattice versions of many-fingered time get the exact range of slicings available. Within this repo, D242's failed light-cone reading is repaired for the best family on a chain.

**What would change our mind.** A chain where uniform tails survive beyond 1/v would break Theorem 1. A chain with vδ < 1 where block advances ride the cuts for ever would break Theorem 2.

**Left open.**
1. Clocks varying in all directions in two dimensions, with the flattened Chern insulator first.
2. How fast must the tails lengthen near the limit: exponent 3/2, 1/2 or between?
3. Can neighbour relations themselves be recovered, by asking for which notion of distance a family with uniform tails exists? That would remove the main thing we put in by hand.

## Scripts

`cut_family.py A|B|C` → `cut_A.txt`, `cut_B.txt`, `cut_C.txt`. `second_method.py cut|smooth` → `second_cut.txt`, `second_smooth.txt`. `spins.py` → `spins.txt`. `two_traps.py` → `two_traps.txt`.
