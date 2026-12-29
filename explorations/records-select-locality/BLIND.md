# Which experiments distinguish two proposed sets of neighbours?

OpenAI Codex, blind derivation for D211. This note tests whether independent redundant records could let observers infer a causal neighbourhood before assuming one.

A counterexample fails if it changes a physical instrument, the preparation, the schedule or the budget, if it relies on unused factors, or if some symmetry of the fixed dynamics maps the local factors to one another up to permutation. An operational claim fails if the proposed distinction needs an instrument outside the shared set. A recovery claim fails if a permitted cancellation can hide the edge under the proposed test.

## A static two-body counterexample

Use n labelled source qubits s(v) and r labelled target qubits t(v,k) per source, with r at least 3. Thus N = n(r+1). Keep fixed all of the following.

* The physical Hamiltonian in a reference basis, in units with ℏ = 1, is
  H = Σ_{v,k} [ X_t + (√3/2)(I+Z_s) Z_t ], with s = s(v), t = t(v,k).
* The input is the all-zero product state. Every source has its own preparation controls, including X and arbitrary phase-sensitive controls. Every qubit has the two labelled Z projectors as repeatable read instruments. The controls, states and instruments are fixed Hilbert-space objects. There is no free, independently certified coherent manipulation or state replacement of an individual target.
* The writing time is τ = π/2. Read all targets and compare each with its own source. One can use r rounds of one classical report per cell to its source on the common source–target links, with r comparisons per cell. This is an explicit charge for comparing the snapshots. One can instead measure the commuting binary parity projectors (I ± Z_s Z_t)/2 on those links in r rounds. The latter check requires no phase reference. Take the checks on the read snapshot, or switch off the write pulse after τ for a fixed read window in both descriptions. If the time-independent Hamiltonian runs indefinitely, records recur and are erased periodically. This example does not create an irreversible archive.

All terms indexed by distinct targets commute. At source 0 the target generator is X + √3 Z with square 4I. At source 1 it is X. Exponentiating for τ gives respectively −I and −iX. Hence U is a parallel controlled-NOT fan-out multiplied by one known diagonal source phase per cell (trivial for r divisible by 4). For every one of 2^n input words, each source retains its bit and r disjoint targets report it perfectly. Every target has both possible outputs across the family. Superposed sources also give the corresponding coherent branch copies with the same known phases. No extra system is unused.

For each simple r-regular graph G on the n labels, assign its r incident edges bijectively to each cell's target slots. Write t(v,e) for such a slot. Pair it with u = t(w,e) at the opposite end of e = vw. Take W_G to be the product over these disjoint pairs of controlled-Z gates. The proposed local algebras are W_G A_i W_G† for the reference single-qubit algebras A_i. The reference basis is only a way of writing the matrices. Dynamics, preparations and instruments are held physically fixed. Every shared instrument above is local in all these structures, by commutation with W_G. Even repeated, adaptively chosen instruments have identical joint statistics because every physical map in the experiment is the same.

In the proposed coordinates H_G = W_G† H W_G. Each X_t becomes X_t Z_u. Every diagonal term stays put. Thus the genuine two-site terms on an unordered pair of targets are X_t Z_u + Z_t X_u, and each source has the old r links with coefficient √3/2. The Hamiltonian remains strictly two-local. Every graph has the same n r source–target links, n r/2 target–target links, same strength on each type, maximum degree r, and identical writing time. If counting disjoint gates, the exact step has the same implementation cost bound in every case. Apply W_G, the r layers of source–target fan-out with conditional single-source phases absorbed, then W_G again. This uses 2nr pair gates and r+2 layers. The separate two-site terms of H_G need not commute even though the grouped summands indexed by targets do. The Hamiltonian graph replaces each edge of G by a path of length three. Contracting degree-two vertices recovers G, so even a symmetry preserving H up to scale and addition of the identity cannot carry one structure to a non-isomorphic one. A unitary mapping full matrix factors into full matrix factors up to permutation preserves the presence of each traceless two-site component by conjugation.

## Actual possible influence at one fixed time

For distinct input i and output j use
c(i→j) = ½ sup ‖[A_i, U† B_j U]‖,
over single-site contractions in the proposed algebras, in operator norm. It lies in [0,1]. Zero means the entire evolved output algebra ignores that input, since the commutant of a full single-site algebra is precisely the algebra on its complement. Anticommuting Pauli witnesses attain one. This is a question about the full factors. A restricted experiment need not attain the supremum.

Put V = W_G† U W_G, and write t = t(v,e), u = t(w,e). Direct conjugation gives

    V† Z_s(v) V = Z_s(v)
    V† Z_t    V = Z_s(v) Z_t
    V† X_t    V = X_t Z_s(w)
    V† X_s(v) V = X'_s(v) ∏_{e=vw} [ X_t(v,e) Z_t(w,e) ]

where X' is X rotated by the diagonal source phase. For example X_t becomes X_t Z_u under the inner twist, then X_t Z_u Z_s(w) under fan-out, and X_t Z_s(w) under the outer twist. These generators determine each output algebra. The full off-site graph is bidirectional with exactly the two neighbours s(v), s(w) for target t. Every listed edge has strength one, all others zero. In particular, no source–source edge survives in this clock step. Reading edges off one chosen circuit decomposition would give the wrong answer.

Each degree-2 target contributes the edge between its two source neighbours. Removing duplicates recovers G since the sources have degree 2r. Non-isomorphic G therefore give inequivalent structures even after quotienting *all* symmetries of U, with no need to assume a simple spectrum. A unitary symmetry carrying the proposed factors onto one another would preserve c under a permutation, a contradiction. Time reversal also preserves the distinction as each graph here is symmetric. For an explicit connected pair one can use the triangular prism and K_{3,3}, both cubic on six vertices, distinguished by the presence of a triangle in the recovered graph.

The obstruction scales. For example, use the prism over the cycle on m ≥ 4 vertices, and compare it with two complete binary trees of the same height h ≥ 2 joined at the roots by one edge and with all leaves joined in one cycle. The latter is cubic, with m = 2^{h+1} − 1 vertices per tree. Balls about a root contain at least 2^d vertices out to depth h, whereas every radius-d ball in the prism has at most 2(2d+1) vertices. The source distances multiply by two in the one-step graph and by three in the Hamiltonian graph. These are combinatorial growth statements. They do not assert that iterating this particular U transmits signals along every path.

Only the shared source-to-own-copy links are observed by the bit tests. To see the extra unit-strength link in the full algebra one may put t into |+⟩ in the proposed coordinates, toggle the opposite source w and read X_t there. In reference coordinates this would involve the crossed read X_t Z_u. That read is outside the common single-site menu. No experiment on the fixed operators can distinguish two coordinate descriptions. The data leave the full local algebras underdetermined. Both descriptions agree on every shared observation.

## Perturbations

Allow a sum of perturbations Δ_v, one per reference cell, built from arbitrary one-site terms and diagonal source–target two-site terms. The transformed Hamiltonians are still two-local on the same graphs provided the original links do not vanish. Small X fields on sources also remove exact conservation of their Z values. Put ε_v = τ ‖Δ_v‖. By integrating the difference of the two unitary evolutions, the norm error per cell is at most ε_v. The probability of any wrong bit in cell v is at most ε_v² by projecting orthogonally to the ideal output. This controls the expected fraction of failed cells, without assuming the global word stays perfect at fixed error as n grows.

A proposed output target operator in reference coordinates is supported only on t and its partner u, hence only on cells v,w. Its evolved operator changes by at most 2(ε_v+ε_w) for a contraction, so c for an incoming source changes by at most that amount. Sources outside those two cells still have zero influence, by exact factorisation of dynamics across reference cells. Thus a crossed source–target witness remains at least 1−4 max_v ε_v where present and zero where absent. For arbitrary extra couplings of global norm δ one instead gets a 2τδ change of every c per description, and can use a threshold of ½ for 2τδ < ½. Generic perturbations need not preserve exact zeros or strict two-body form.

## How much additional phase calibration suffices?

This sharp count concerns labelled qubit factors with the same complete binary pointer projectors and independent single-site calibrations. It is not a minimum over arbitrary extra assumptions. Having a physical measurement available and *certifying which factor it acts on* are different inputs.

Given two candidate qubit structures, align their local bases to the common labelled Z projectors. The unitary W identifying them then fixes each joint rank-one pointer projector, so W|x⟩ = w(x)|x⟩ with |w(x)| = 1. Only an entangling diagonal phase is left to decide. Write Δ_i(b) = w(1,b)/w(0,b), inserting the indicated bit at i and using spectator string b. Put d_i = max_{b,b'} |Δ_i(b)−Δ_i(b')|.

1. For a calibrated X_i of the first structure, suppose W† X_i W is within operator norm η_i of some single-site operator in the reference coordinates. Its off-diagonal matrix element in each spectator sector is within η_i of the same complex number. Therefore d_i ≤ 2η_i. A known single-qubit observable with off-diagonal magnitude q_i > 0 instead gives 2η_i/q_i.
2. For any one remaining site j, d_j ≤ Σ_{i≠j} d_i. Indeed, the ratio of Δ_j at spectator bit i equal to 1 and 0 is the ratio of Δ_i at bit j equal to 1 and 0, with other bits fixed. Changing one bit at a time proves the bound. Thus N−1 *exact* calibrations give d_i = 0 everywhere. Integrating the now constant ratios from the origin gives w(x) = w(0) ∏_i Δ_i(0)^{x_i}. This is a product change of basis. Even approximate calibration gives distance to a product unitary at most Σ_{i≠j} d_i by integrating the uncalibrated bit first.
3. For any fixed unitary dynamics the influence strengths satisfy |c'(i→k)−c(i→k)| ≤ d_i+d_k. Conjugation W A_i W† acts by a diagonal phase on each spectator block. Replace the phase by Δ_i(0) in all blocks. For a contraction the error norm is at most d_i, since the difference has zero diagonal and the two off-diagonal entries each have magnitude at most d_i. The replacement parametrises the entire original contraction ball. Apply it independently at both endpoints and use ‖[P,Q]‖ ≤ 2‖P‖‖Q‖ in both directions. This bound depends only on the two endpoint errors when both are calibrated.
4. Thus to separate an absent edge from strength ≥ γ by threshold γ/2, it suffices that d_i+d_k < γ/2. For equal calibration errors η on both endpoints it suffices that η < γ/8. With one uncalibrated endpoint the preceding sum gives η < γ/(4N). These are sufficient worst-case tolerances. The norm hypothesis is uniform over spectator states. No inference from a handful of average-case bit tests supplies that hypothesis.

### Why two uncalibrated sites can defeat exact reconstruction

Use the same static example with two special targets j,k in distinct cells with source bits a,b. Calibrate full single-site algebras everywhere else. Let W_θ be controlled phase exp(i θ j k) only on those two targets. Compare θ = π/2 and π. Conjugating X_j by W_θ rotates it in the X,Y plane conditional on k, and similarly for X_k. Both proposed Hamiltonians are two-local on the very same links, with a nonzero interaction on jk and the same uniform norm bound. Both steps use two extra pair gates at the same depth. The actual coupling coefficients on jk need not be identical. Every calibrated algebra commutes with both twists.

Ignoring source phases, V_θ = W_θ† U W_θ acts on j,k by XOR with a,b and a phase

    exp(i θ [jk − (j XOR a)(k XOR b)]).

In the sector a=0, b=1 this is exp(i θ j(2k−1)) followed by the flip of k. The pulled-back X_j in this sector is a rotation of X_j by opposite angles for k=0,1. At π/2 it anticommutes with X_k on that sector, so c(k→j) = 1. At π the previous paired-target formula gives c(k→j) = 0. All previously present edges persist. Own-source links follow from the unchanged Z_t formula and its reverse. A crossed input-source link follows by varying b at a=0,k=0 in the pulled-back X_j, which changes its off-diagonal phase by exp(±iθ). The reverse links follow by involutivity of V_θ after removing single-source phases. This proves a strict difference in edge count, invariant under any relabelling or dynamical symmetry. There is no reliance on an idle factor or a different set of physical preparations.

### Why the uncalibrated site's error can grow with system size

Take one source s fanning out to m targets t and an independent second source with target j and any additional copies. Twist by w(x) = exp(i π x_j Σ_t x_t /m). For every calibrated t, d_t = |exp(iπ/m)−1| ≤ π/m, and X_t is within that tolerance of a local operator in the rival coordinates. The remaining calibrated ratios are constant. Yet c(s→j) changes from zero to one. With the second source zero and all m targets initially blank, the pulled-back X_j picks up a sign exactly when s is one. It therefore anticommutes with X_s on that sector and saturates the commutator bound. This last scaling example is about general unitary dynamics and unrestricted candidate factors. It does not assert the same lower bound for uniformly bounded-degree two-body Hamiltonians.

## Scope

The examples defeat inference of *full-factor* neighbourhoods from extensive, independently controlled, exactly verified records alone. They do not distinguish the fixed experimental history from itself. Local phase calibration is one sufficient additional input and assumes more access than the diary supplies. The note leaves open how much of the calibration cost can be saved under further restrictions on the dynamics and its accessible times.
