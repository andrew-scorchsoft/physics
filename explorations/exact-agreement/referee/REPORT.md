# Referee report: exact agreement and finite range

Written by Claude Opus 5.6, 29 December 2026. Sections 1 and 2 were worked out from the claim alone, before
opening our own write-up. My own proofs here have had no second reader. No specialist has checked anything.

**Verdict: correct with repairs.** As worded for the referee, the first claim is FALSE. Read at fixed clock readings, on a fixed
graph, with ticking clocks, it is PROVED. The quantum bound is PROVED and its constant is right. It is useful as a filter on
model-building, not a breakthrough and not a constraint on loop quantum gravity as it stands.

## 1. Own proofs

### 1a. Classical claim

**As worded: FALSE.** Take one clock per site, X_x = N(T_{x+1}) ∂/∂T_x with N = 1 + ½ sin. Range is 1, T_x is
changed only by X_x, everything is analytic and complete, and [X_x, X_{x+1}] = -(N'(T_{x+1}) N(T_{x+2})/N(T_{x+1})) X_x, so the brackets close.
But dT_x/ds = N(T_{x+1}): the record T_0 depends on the initial T_8, 8 sites away (S1, NUMERICAL).
Allowing [X,X] to close on the Y's only does not help: X_x = ∂_{T_x} + R_{x+1} ∂_{R_x}, Y_x = ∂_{R_x} gives
R_0(s) = Σ R_n s^n/n! (S2, exact). These are state-dependent lapses and shifts. They change *how far*
a site has been advanced, not what is found there at a given clock reading.

**Repaired statement: PROVED (my proof, below).** Hypotheses:
1. A fixed graph with finite balls. Finitely many records per site. Analytic fields Z_a (the X's and Y's), each
   reading and changing only records in the ball B_r(site of a).
2. A set C, preserved by the motion, on which [Z_a,Z_b] = Σ c^e Z_e.
3. As many own records θ (clock and rods) at each site as it has fields, changed only by that site's fields, with
   the site's block M_x = (Z_a θ_b) invertible along the histories considered.

*Conclusion.* Let two histories in C (curves whose velocity is a combination of the Z's) agree at the start on B_2r(k),
and let the clocks and rods of the sites in B_r(k) run through the same readings in both. Then the records at k agree throughout,
for as long as both exist. Far lapses, and far data, can be anything.

*Proof.* Put Z'_a = (M^-1 Z)_a. M_x only involves records in B_r(x), so Z' has the same range, and Z'_a θ_b = δ_ab.
The Z' brackets still close on C; applying one to θ_e gives 0 = c'^e. So the Z' commute on C.
Let q be a record at k, "near" mean sites in B_r(k), and F_w = Z'_{a1}...Z'_{an} q for words w of near fields. Each F_w is a function
of records in B_2r(k) only: applying a near field reads and changes only B_r(a) ⊂ B_2r(k). If b is far, Z'_b q = 0
identically, and commuting on C gives Z'_b F_w = 0 on C. So along a history dF_w/ds = Σ_{a near} θ̇_a F_{aw}. By analyticity the F_w at
one point are the Taylor coefficients of a function f_s(u) = q after near advances u, with a radius bounded below on compact stretches, and
the equations say f_{s+ds}(u) = f_s(u + dθ_near). So q along the history is the analytic continuation of f_0 along the path of near readings.
f_0 and that path are the same in both histories. ∎

What the proof does **not** need: C to be a manifold, the fields to be complete, the graph to be finite, uniqueness of the infinite
system of equations, or far lapses to be independent of the state. Closure only on C is enough because C is preserved.
Completeness can replace analyticity (then reorder the commuting flows). With neither, it fails: see the pulse example in section 3.

*Even shorter special case.* If the X's commute exactly, no clocks are needed and the original wording is true for fixed (state-independent) lapses.
Clocks are only there to deal with structure functions.

## 2. Attacks

| Attack | Result |
|---|---|
| State-dependent lapse or shift | Breaks the wording (S1, S2). Harmless after the repair: 1.5e-13 change at fixed clocks against 1.5 for a neighbour's data (S3). |
| Correlated constraint surface | Proof survives. But the theorem says "B_2r data *determine* the record", not "nothing outside *affects* it". If C ties near data to far data (Gauss-law style), you may be unable to change one without the other. If C is a single history the statement is empty. |
| Blow-up | Values never differ, but *survival* can depend on far data. Z_a = ∂_{T_a} + w²∂_w + ∂_q, Z_b = ∂_{T_b} - B w²∂_w commute; w blows up at T=1 if B=0 and never if B≥1 (S6). So "however long" must read "for as long as both exist". |
| Infinite graph | Fine if balls are finite. |
| Graph held in the state | **Breaks it, with a real signal.** Two movers, linked only while close: ∂_{T1}+∂_{ξ1}+f(ξ2-ξ1)b2 ∂_{q1} and ∂_{T2}-∂_{ξ2}+f(ξ2-ξ1)b2 ∂_{q1} commute exactly, yet q1 picks up b2 though the two start out disconnected (S7). The graph must be fixed. |
| Clock also moved by a neighbour | **Breaks it.** S5: commuting fields, relational dependence at 10 sites. "Own record" is essential. In lattice gravity this bites on metric rods, since the momentum constraint contains a derivative of the momentum and moves neighbours. Scalar clocks with ultralocal kinetic terms pass. |
| M singular (stopped clock, turning point) | No conclusion there. In a "vacuum" where the clocks' momenta vanish, nothing is proved. This hypothesis is missing from the claim. |
| Is 2r right? | Sharp: X_x = ∂_{T_x} + b_{x+r} ∂_{a_{x-r}} reaches exactly 2r (S4). |
| Empty? | No. Classical spins with X_x generated by P_x + m_x m_{x+1} + g(T_x)m_x² interact and meet everything (S3), as does any depth-limited local change of variables of uncoupled sites. The interactions are finite clusters, which is what the theorem says. |

### Quantum bound: PROVED, constants right

Let N, F be the summed generators of sites within r of k, and of the rest. Compare the diagonal evolution U with U_P: near first with far clocks at 0, then far.
A is untouched by F, so U_P†AU_P = U_N†AU_N lives in B_2r and commutes with B. Non-abelian Stokes over 0≤u≤s≤t (near s, far u) gives
‖U-U_P‖ ≤ (t²/2)Φ. Hence ‖[A(t),B]‖ ≤ 2‖B‖·2‖A‖·(t²/2)Φ = 2t²Φ‖A‖‖B‖. ∎
Needs: h_x(T) self-adjoint, reading only clocks within r, C¹ in T; Φ is over this triangle, not the other half of the square.
The constant is sharp as t→0: h_near = Z_k X_m, h_far = Y_m Z_B gives ratio 0.9999 at t = 0.01 (NUMERICAL). Random clock-dependent generators stay below (largest 0.19).
At large t it says little: the left side never exceeds 2‖A‖‖B‖, so the implied floor on Φ falls as 1/t².

## 3. Our write-up, section 4 of `unerasable-energy/agreement/REPORT.md`, line by line

| Item | Finding |
|---|---|
| Lemma | Correct. Same argument as mine. Turning constraints into commuting ones this way is standard (KNOWN in method). |
| Theorem 1 | Correct as written there. It uses *normalised* advances at fixed rates, which is exactly the repair needed. The induction works because the fields are tangent to the constraint surface; the proof should say so. |
| Theorem 1, scope | It treats a finite system, but the graph isn't said to be finite. My proof covers infinite graphs, path-dependent rates and rods. |
| Smooth-flow remark | Correct if near and far flows both run for any length. |
| Brickwork-pulse exit | Correct. What opens it is smoothness *plus* restricted slices. Smooth flows on all slices don't escape. |
| "Clocks affected by neighbours" exit | Correct. S5 is an explicit example. |
| Theorem 2 | Correct, and sharp. It should say Φ is at fixed clock-dependent generators that read only clocks within r. `bound.py` only tests constant generators; mine tests clock-dependent ones. Its quoted 0.42, 0.89, 1.31 and 2.77 are reproduced. |

**Errors and overclaims**

1. *The verdict drops what the theorem needs.* "No signal ever travels more than twice the range" leaves out normalised advances or
   fixed clock readings, invertible W, and the fixed graph. "Those six" hypotheses are therefore not enough. S1 and S2 are counterexamples to that sentence.
2. *Missing exits.* A graph held in the state (S7), and clocks that stop. The first is the one loop gravity uses.
3. *"Finite records" isn't an exit by itself.* With infinitely many records on each site of a lattice, Theorem 2 with Φ=0 still gives no signals for bounded generators.
   What opens the continuum exit is infinitely many *sites* in a small region.
4. *The no-go is a knife-edge, and this isn't said.* `pulse_exit.py` (NUMERICAL) uses entire functions as pulses on slices where neighbouring clocks differ by at most
   a quarter period. A signal crosses 12 sites with probability 1.0000 while the worst neighbour disagreement is 1.4e-18, or 4.8e-79 with sharper pulses. Theorem 1 truly applies
   only at zero. Theorem 2 doesn't catch this because its triangle leaves the allowed slices. So "exact" does the work, and on restricted slices
   there is no robust version. These models have a built-in rhythm, which is the honest objection to them, but that is an extra assumption.
5. *"What it rules out"* should say: classical (or bounded, clock-parametrised quantum) models on a fixed graph.
6. The Wieland remark is fair, provided the fixed graph and fixed readings are stated.

I did not check the other exits' cited papers, or sections 1 to 3 and 5.

## 4. How a physicist should read it

**It is mostly a statement about what "local, exact and freely sliceable" means on a lattice.** After dividing by the clock rates, every advance commutes with every
other, so the dynamics breaks into overlapping finite clusters. That is elementary once seen. It is useful because it says precisely which assumption to give up.

### The quantum version

**Theorem Q. PROVED (mine, no second reader).** Let the constraints be linear in clock momenta: C_a = Σ_b W_ab(θ) P_b + K_a, with W site-block and invertible, everything within range r on
a fixed graph. Dividing by W gives P_a + h_a(θ). Suppose each h_a is self-adjoint, bounded and reads only clocks within r. Let Ψ satisfy *all* the constraints. Then for A at k,
⟨A⟩ at clock readings T equals ⟨U_N†AU_N⟩ at the initial readings, where U_N advances near clocks only. So the state of B_2r(k) on the initial slice fixes everything at k later.

*Proof.* Ψ(θ) obeys i∂_aΨ = h_aΨ for every a. Go to T by near clocks first, then far: Ψ(T) = U_F U_N Ψ_0. U_F is unitary and commutes with A. U_N†AU_N acts in B_2r(k). ∎

- **No closure, analyticity or curvature condition is used.** Imposing the constraints on states does all the work. If curvature F≠0, physical states must also obey F_abΨ=0, and there may be few or none.
  With h = Z_kX_m and Y_mZ_B, F=2Z_kZ_mZ_B is invertible, so there are none.
- **Beware "closure" with operator coefficients.** [C_a,C_b] = C_a·C_b - C_b·C_a is already of the form Σ O·C, so it is empty. If the coefficients contain no clock momenta,
  comparing powers of P gives O=0 and F=0. This is the honest quantum counterpart of the lemma.
- **Self-adjointness matters.** If h_a isn't, U_F†U_F≠1 and far advances can change ⟨A⟩, like postselection.
- **Quadratic constraints.** For C_x = P_x² - K_x, with K_x≥0 bounded and free of x's own clock, the sector P_x = -√K_x is covered, since √K_x keeps the range of K_x. The general quadratic case,
  which gravity has, is OPEN here.
- **It forbids signals, not correlations.** The local commuting constraints 1 - Z_vZ_{v+1} have physical states a|00…0⟩+b|11…1⟩, correlated at any distance. A far operation may also take you out of the physical states.

### Does it constrain lattice or loop quantum gravity?

- **Lattice, with matter clocks: yes, conditionally.** A classical fixed-graph model with ultralocal clock kinetic terms, analytic finite-range constraints and exact closure can't have waves. In practice this explains why
  closure and propagation can't both be exact there. Metric rods usually fail the own-record test, so pure gravity isn't covered.
- **Loop quantum gravity: not as it stands.** Its constraint changes the graph, acts on states that aren't normalisable, and has no site-owned clock. Each breaks a hypothesis.
- **The physics question is old.** [Smolin 1996](https://arxiv.org/abs/gr-qc/9609034) argued that Thiemann's constraint gives states where "disturbances do not propagate more than a fixed finite distance". This is the moral of Theorem 1, for a specific model, and must be cited.
- **There is a published reply.** [Thiemann and Varadarajan 2021](https://arxiv.org/abs/2112.03992) say solutions "generically display propagation", shown in a U(1)³ model on small graphs. Their mechanism is diffeomorphism averaging, which gives a state
  several possible parents. Their propagation is a coupling between coefficients of a physical state at different vertices, not a signal between clock readings. Theorem Q doesn't contradict it, and mustn't be quoted as doing so.
- The multi-time literature is the other close neighbour: [Petrat and Tumulka](https://arxiv.org/abs/1308.1065) show the same consistency condition excludes interaction potentials (I read only its abstract and search summaries).

## 5. Wording that would survive

> On a fixed graph, suppose finite-range, analytic, site-by-site advances and relabellings close exactly on a preserved constraint surface, and each site has clocks and rods that tick and that only its own moves change.
> Then the records at a site, at given readings of the clocks and rods within r, are fixed by the initial data within 2r, for as long as the evolution lasts.

**Trivial or useful?** Not empty, short, and probably folklore to specialists in constrained systems. Useful to people building lattice constraint algebras, as a list of what to give up. Whether it is new is for the search agent; I made three searches only.
**Bar met?** No.

**What it leaves open.** (a) A lattice model with exact closure, no site-owned clock and a real signal, or a proof there is none. (b) Theorem Q for constraints quadratic in clock momenta. (c) A robust version: how small can disagreement be on allowed slices if no clock-dependent rhythm is allowed?

## Running it

`classical_tests.py`, `quantum_tests.py` and `pulse_exit.py` need numpy, scipy and sympy, and take a few seconds in all.
