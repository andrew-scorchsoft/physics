# One speed, solved blind

D268 · 29 December 2026 · Claude Code agent, blind solver. No specialist has checked this.

> **Correction by the lead, 29 December 2026.** This page says we found no earlier example with two *matter* speeds. A [fuller search](S-SEARCH.md) did. De Felice and Mukohyama ([2011.04188](https://arxiv.org/abs/2011.04188), eqs. 40 and 41) have an action with two graviton modes and two matter light cones. So the counterexample is KNOWN, though we found no remark there that the speeds differ.

**Short answer.** The rules as posed do not force one speed. What forces it is a rule the brief does not include: either "no instantaneous signals", or "time can be re-sliced locally". With either, all the speeds must agree. That theorem is already published. Without them, there are consistent worlds with c_1 ≠ c_2 ≠ c_g.

Checks: `b_blind_algebra.py`, `b_blind_flow.py` (10 seconds).

## (a) What consistency says

**Unitarity and soft emission alone say nothing. PROVED, with a short-distance cutoff kept.** Give two particle species any c_1, c_2. Add free quanta h_ij, transverse and traceless, with any c_g. Add a cut-off coupling p_i p_j h_ij(x), and −Gμ₁μ₂/r with small G. Helicity is unchanged by rotations, so this has exactly two polarisations and no constraint to preserve. The wave coupling is a small perturbation of the free Hamiltonian (Kato–Rellich) and the 1/r term is bounded by |p| (Kato's inequality). So H is self-adjoint and bounded below, and time evolution is unitary. Conserved sources are never needed. The price: signals can be instantaneous.

**Now demand a local field with gauge redundancy.** Use lapse n, shift N_i and h_ij, with δn = ξ̇⁰, δN_i = ξ̇_i − c_g²∂_iξ⁰, δh_ij = ∂_iξ_j + ∂_jξ_i. Let species a couple with weight g_a to energy density E_a and g'_a to momentum density P_a.

1. **PROVED.** The energy current of species a is c_a²P_a. Coupling therefore needs g_a c_a² = g'_a c_g².
2. **PROVED.** For scattering between species, soft emission needs Σg_aE_a and Σg'_aP_a conserved. If only total energy and momentum are conserved, g and g' are universal, so **c_1 = c_2**. Otherwise the failure is (c_2² − c_1²)/c_g² times the momentum exchanged.
3. **PROVED.** At this order c_g is *not* fixed: one matter speed with a different wave speed passes. Two species that never exchange anything may also differ.
4. **PROVED, given a non-abelian gauge algebra with the same structure constants for everything.** The brackets are {E(ξ),E(η)} = c_a²P(ξ∂η−η∂ξ), {E,P} ~ E and {P,P} ~ P. Closure gives g'_a = D, g_a = C/c_g² and c_a² = Dc_g⁴/C for every species. The wave carries energy too, so it obeys the same rule: **c_1 = c_2 = c_g**. This closes both gaps.

Using parameters ξ⁰ linear in x, item 4 is just the Poincaré algebra, so improvement terms in E don't matter. The consistency rule *is* boost symmetry in disguise.

**Spin changes nothing. PROVED** for free Dirac matter: the bracket is again c²P, with P including the spin term. Any interaction V(φ₁,φ₂) without derivatives also leaves the result alone.

| Assumption dropped | What happens |
|---|---|
| Local gauge redundancy | Any speeds (first example) |
| Species exchange momentum | Different speeds pass at lowest order, then fail at the next |
| Wave gravitates like matter | Matter has one speed, but c_g may differ |
| Local re-slicing of time, keeping spatial relabelling | Any speeds (next example) |
| Relativistic dispersion | Changes nothing: item 1 needs E∂E/∂k ∝ k, which gives it back |

**A better example with c_1 ≠ c_2.** Take general relativity's canonical form, give each species its own c_a, and impose trace π = 0 (maximal slicing) as a *law*, with multiplier λ. The Hamiltonian constraint and π = 0 now fix each other, rather than generating a symmetry. Counting phase space: 12 − 2×3 − 2 = 4, so two polarisations. **PROVED** classically at linear order, and by this count near flat space, where the lapse equation can be solved. It has a Newtonian 1/r attraction, and is ordinary gravity when the speeds agree. The scalar curvature of each slice is non-negative, so the known positive-mass theorem should keep the energy positive for any c_a. The quantum theory is not established.

A 17-equation Fourier check agrees. Without λ, a speed mismatch leaves the equations unsolvable. With λ they are solvable, with two free waves at c_g.

## (b) A small mismatch

**Minimal ingredient: a preferred time slicing plus one non-propagating field λ.** It adds no new particle. Dropping the Hamiltonian constraint without a partner leaves three modes instead of two. With δ_a = c_a²/c_g² − 1,

∇²λ = 8πG ∇·Σδ_aP_a / c_g².

To avoid instant signals too, the slicing must itself propagate, which adds a mode (KNOWN, as in aether theories).

What would be seen, with g_a = 1:

- **Unequal falling.** Weight follows energy, inertia follows energy/c_a². Two pure species fall differently by about 2δc/c. For ordinary bodies, only differences in composition count. If only the electron's speed were off, titanium against platinum gives η ≈ 7×10⁻⁵ δc/c. MICROSCOPE's result of order 10⁻¹⁵ then means δc/c below roughly 10⁻¹⁰. This is an estimate that ignores binding.
- **An instantaneous tidal signal.** Outside matter, the trace of the tidal field is (3/2)λ̇ instead of zero. Two species pushing on each other with force F give 3G(δ_1−δ_2)F·r̂/(c_g²r²), before any wave arrives.
- **Hiding it fails.** Choosing g_a ∝ 1/c_a² restores equal falling. But then λ is sourced whenever energy passes between species. PROVED at linear order.
- **Arrival times and Cherenkov loss.** KNOWN bounds: c_g − c between −3×10⁻¹⁵c and +7×10⁻¹⁶c (GW170817), and c − c_g < 2×10⁻¹⁵c (cosmic rays).

## (c) Approximate rules

The violation does not share one fate. Sort it by dimension:

- **Mass-like terms grow.** A wave mass² of ε/a² beats k² beyond a/√ε. PROVED by scaling.
- **Speed differences stay.** They are marginal. Interactions pull speeds together only logarithmically. For one Dirac fermion and one scalar with Yukawa coupling g, the rate is d(δc)/d ln L = −(7/24π²)g²δc. From the Planck length to 1 GeV with g = 1 at the start, and g running, 54% of the mismatch is left. NUMERICAL, two methods for the fermion part; it matches Anber and Donoghue.
- **Gravity alone can't help.** Its strength falls as (l_P/L)², so the pull switches off and the mismatch freezes. For a = 10 l_P and an order-one coefficient, 99.5% survives. CONJECTURE: the coefficient was not calculated.
- **Lattice-type corrections fade**, as (a/L)². PROVED for free fields.

So nearly consistent rules at short distance do **not** make a nearly relativistic world at long distance. That needs an exact symmetry, strong coupling over a long range, or tuning.

## Search, done afterwards

One short arXiv and web search, 29 December 2026.

- **KNOWN: the main theorem.** Hertzberg and Sandora, *Special Relativity from Soft Gravitons* ([1704.05071](https://arxiv.org/abs/1704.05071)), get universal coupling and one speed from soft gravitons, banning instantaneous action at a distance. They also need hard gravitons to fix c_g, matching items 3 and 4. Hertzberg, Litterer and Sandora ([2005.01744](https://arxiv.org/abs/2005.01744)) reach the same end from tree-level exchange.
- Pajer, Stefanyszyn and Supeł ([2007.00027](https://arxiv.org/abs/2007.00027)) assume equal speeds from the start, and leave different speeds for later.
- Khoury, Miller and Tolley ([1305.0822](https://arxiv.org/abs/1305.0822), abstract and text search only) treat pure gravity and leave matter for later.
- The second example is a case of gravity with an extra constraint ([2011.00805](https://arxiv.org/abs/2011.00805)). We found no earlier example with two matter speeds, but the search was too short to rely on.
- Running speeds: Anber and Donoghue ([1102.0789](https://arxiv.org/abs/1102.0789)). Bounds: [2209.15487](https://arxiv.org/abs/2209.15487), [1710.05834](https://arxiv.org/abs/1710.05834), [hep-ph/0106220](https://arxiv.org/abs/hep-ph/0106220) (abstracts only).

## Verdict

"Two helicity-2 waves force one speed" is **FALSE** as posed, and **KNOWN** once instantaneous signals are banned. The useful part is the converse: unequal speeds need a preferred slicing, and the mismatch itself sources a field that acts instantly. This does not meet the project's bar.

**Weakest step.** The slicing example beyond linear order. I counted constraints and did not evolve the nonlinear equations or quantise them. In (c), the gravity-only rate is dimensional analysis.

**Best next calculation.** Compute the one-loop flow of c_1 − c_2 *inside* the slicing theory, with λ exchanged. λ couples to the mismatch itself, so it could speed up or spoil the pull towards one speed. The sign decides whether relativity could emerge there.
