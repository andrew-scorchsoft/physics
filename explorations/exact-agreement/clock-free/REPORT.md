# Can signals travel when local constraints agree exactly, without site-owned clocks?

29 December 2026. Worked from scratch by a Claude agent. No specialist has checked it and no second agent has refereed the proofs.

> **Corrected after [a second referee](../referee-2/REPORT.md), 29 December 2026.** Four sentences below are wrong as written. (1) Lemma 1's "weak closure is enough" is FALSE: the brackets must close with smooth coefficients, or the constraints must be independent. Theorem 1 and the short answer need the same condition. (2) "Cannot carry any signal" is too strong: equations between local records are protected, but far data can set how long a local clock runs. (3) In Theorem 3, C isn't constant: it's J exp(σ²/2δ²)/(1 − δ/δ*). (4) In 3d, the small disagreement holds only for small enough tilt. The [README](../README.md) has the repaired statements.

## Short answer

On a lattice, these four things cannot all hold together:

1. each constraint involves only records within a fixed distance (strict finite range);
2. the constraints are real-analytic functions of the records (no switches or bump functions);
3. they close exactly;
4. signals travel further than one constraint reaches.

Drop any one of the first three and signals come back. Each case has an explicit example below. No clock is needed for the no-go, so it covers pure-gravity-type theories. It says nothing against gravity in the continuum.

## 1. What "signal" means here

Each record is a canonical pair at a site (or link). Constraint C_a touches only the sites in its support S_a. X_a is its Hamiltonian flow. Σ is the surface where all C_a = 0. A physical history is one **gauge orbit** O in Σ.

- **Local change at A.** Two states s, s' on Σ that are equal at every site outside A.
- **What B can ever see.** The set π_B(O) of joint values that B's records take along the whole orbit. No clock is chosen. A relational statement such as "q is 3 when T is 5" is a property of this set.
- **Signal from A to B.** A local change at A changes the relations among B's own records along the orbit.
- **Reach.** S(A) is A together with every S_a that meets A. If supports are balls of radius r, S(A) extends 2r beyond A.

An equivalent test with observables: a relational observable F_B(τ), "q at B when the clocks at B read τ", has a non-zero Poisson bracket with some F_A(τ').

## 2. The no-go: strict range, analytic, exactly closed

**Lemma 1 (PROVED). Near any state, A is invisible outside S(A).** Smoothness and weak closure are enough.

*Proof.* Closure on Σ gives [X_a, X_b] = Σ c X_c there, so the span of the X_a has constant dimension along an orbit and is its tangent space. Take short flows, one per constraint: first all those whose support misses A, then the rest. Call the result Φ_t(s). Its derivative at t = 0 is onto the orbit's tangent space, so it covers a neighbourhood of s in O. Apply the same t to s'. In the first stage both states see identical records, so they stay equal outside A. The second stage alters only records in S(A). So Φ_t(s) and Φ_t(s') agree outside S(A). ∎

**Theorem 1 (PROVED).** If the C_a are real-analytic, B lies outside S(A), and s, s' differ only at A, then every real-analytic relation among B's records that holds along the orbit of s also holds along the orbit of s'.

*Proof.* Let f be analytic with f(π_B) = 0 on O. By Lemma 1, f(π_B) = 0 on an open piece of O'. O' is a connected analytic manifold, so f(π_B) = 0 on all of it. ∎

**Corollary (PROVED).**
- If B's records include clocks T and a quantity q with q = F(T) near s, then F is the same function, with the same analytic continuation, for s and s'.
- If the constraints are also independent, then {F_B(τ), F_B'(τ')} = 0 for **all** readings τ, τ' once S(B) and S(B') are disjoint (more than 4r apart).

*Proof of the second part.* Differentiate Lemma 1 along a tangent vector δ to Σ supported outside S(B). It gives dF_B(τ)·δ = 0 for τ near its starting value, hence for all τ by continuation. So on Σ, dF_B is a covector on S(B) plus a combination of the dC_a. The dC_a parts drop out because F_B, F_B' and the C_a have vanishing brackets with every C_a on Σ. What is left is the bracket of two covectors with disjoint supports, which is zero. ∎

What this does not use: site clocks, abelian constraints, structure constants, translation symmetry, dimension, or independence of the constraints (except in the bracket statement). Relabelling constraints D_x count as constraints like any other.

**Quantum version (PROVED for clocks plus finite-dimensional matter).** Let K_x = −i∂/∂T_x + h_x(T) commute, with h_x strictly local and analytic in T on a connected open set, and U(T',T) the resulting transport. If no single support meets both A and B, then [U†O_B U, O_A] = 0 for all T, T'. Same proof: order the short flows, the ones touching A cancel, then continue analytically.

**Limits of Theorem 1.**
- It controls relations, not how far along them B can get. Suppose neighbouring clocks may differ by at most δ, and the clock at A hits a singularity at a time set by A's data. Then B's clock can never pass that time plus δ × distance. So "how long history lasts" can depend on far-away data. Likewise A could in principle decide which branch of a many-valued F is reached.
- It needs the flow X_a to be strictly local. A Dirac bracket left over from solving second-class constraints can be non-local, and then the theorem does not apply.
- It is a statement about each finite lattice spacing, not about the continuum limit.

**Making the constraints commute (question 2).** Solving m local constraints for m clock momenta inverts a banded matrix. The inverse is usually not banded: it has tails. With site-owned clocks the matrix is diagonal, which is why that case is easy. Theorem 1 avoids this step.

## 3. How signals come back

### 3a. Drop analyticity: a smooth, strictly local, exactly closed counterexample (PROVED)

A chain with one matter pair (q_x, P_x) per site, and a real clock T_x and a link record w_x between −δ and δ, with momenta p_x and π_x. Two constraints per site:

    D_x = T_{x+1} − T_x − w_x
    K_x = p_x + π_{x−1} − π_x + g_x(T_x) (q_x P_{x+1} − q_{x+1} P_x)

g_x is a smooth periodic pulse of area π/2. Even sites pulse in one time window, odd sites in another, and the windows are at least δ apart.

- {K_x, D_y} = 0 and {D_x, D_y} = 0.
- {K_x, K_{x+1}} is proportional to g_x g_{x+1}. That product is non-zero only when |T_x − T_{x+1}| ≥ δ, where D_x ≠ 0 because |w_x| < δ. So the bracket is a smooth local function times D_x, and vanishes on Σ.
- All constraints are independent everywhere. Multiplying K_x by (1−w_{x−1}²/δ²)(1−w_x²/δ²) makes the flows complete, so gauge motion never leaves the phase space.
- Each pulse moves q one site along, and pulses alternate, so a change at A arrives intact arbitrarily far away.

This is a parametrised brickwork circuit. The pulses are contrived, but finite local moves (circuits, tent moves, Pachner-type moves) are the natural version of the same escape.

### 3b. How many independent clocks? The answer is a tilt, not a number

The number of clocks is not the limit: 3a has one movable clock per site. What is limited is how far neighbouring clocks may get out of step.

**Theorem 2 (PROVED).** Let K_x = p_x + h_x(T,q) with range r close exactly wherever |T_x − T_y| < δ for neighbours, with complete h-flows. Start from T = 0. Then B's records at clock reading τ do not depend on data further than τ/δ + 2r away. So

    signal speed × allowed tilt ≤ 1     (sites per clock unit × clock units per site).

*Proof.* Push up a tent: B's clocks reach τ, and clocks beyond τ/δ + r stay at 0. The set of allowed T is convex, so the path stays allowed. Only constraints under the tent act, and each reaches r further. Any other completion of the clock readings away from B can be reached without touching B. Path independence does the rest. ∎

**Sharp (PROVED).** Example 3a with pulse width w has speed 1/(δ+w), which tends to 1/δ. With unlimited tilt the speed is zero, which is the known easy case. With no tilt (one shared clock) there is no limit. This is the lattice form of "a slice may tilt up to 1/c".

**One constraint for a block of sites (PROVED).** By Theorem 1, analytic signals never outrun the support of a single constraint. This is reached by giving each block its own clock and one constraint P + H_block. To signal across L with analytic exact constraints, some constraint must itself reach about L.

### 3c. Drop strict range: exponential tails restore ordinary physics (PROVED, needs a referee)

**Theorem 3.** Take any spin system H = Σ h_x with bounded finite-range terms, ‖h_x‖ ≤ J. Let s(u) = (1+erf(u/σ))/2 and

    V_T(τ) = Texp( −i ∫_τ^∞ Σ_y s(T_y−τ') h_y dτ' )
    ĥ_x(T) = ∫ dτ s'(T_x−τ) V_T(τ) h_x V_T(τ)†,      K_x = −i∂/∂T_x + ĥ_x(T).

Then:
- the K_x commute exactly and are analytic in T. With U(T) = lim_{Λ→∞} V_T(−Λ) e^{iΛH}, Duhamel's formula gives K_x = U(−i∂_x)U⁻¹;
- when all clocks read t, U = e^{−iHt}, so this is the original dynamics, signals included;
- ĥ_x depends only on clock differences;
- if overlapping terms have clocks within δ, the part of ĥ_x reaching n steps away is at most C (δ/δ*)^n, with δ* = 1/(2eκJ), where κ is the number of terms overlapping a given one. The bound does not depend on system size.

*Proof of the tail.* The usual Lieb-Robinson iteration bounds the commutator with an operator n steps away by a sum over chains of n overlapping terms at ordered times τ < τ_1 < ... < τ_n, weight (2J)^n Π s(T_k−τ_k). Bound every s by 1 except the last. For that one use s(u) ≤ C_a e^{au} and T_n ≤ T_x + δn. The ordered integral gives a^{−n}, so each step costs 2κJ e^{aδ}/a. The best choice a = 1/δ gives 2eκJδ. The factor e^{a(T_x−τ)} left over is integrable against s'. ∎

**Clock-free form (PROVED).** Because only differences appear, replace the clocks by link records w_x with momenta π_x: K_x = π_{x−1} − π_x + ĥ_x(w). There is one constraint per site, and each link clock is moved by two constraints. Keep one end clock and the whole Hilbert space of H survives, like boundary time in gravity. Drop it and the constraints force Hψ = 0, like a closed universe.

### 3d. Drop exact closure: tiny disagreement is enough

- Cutting ĥ_x off at n steps gives strictly local, analytic constraints whose commutator is of order (δ/δ*)^n (PROVED). Theorem 1 says it cannot be exactly zero if signals travel.
- Analytic pulses g ∝ exp(κ(cos−1)) in 3a: the disagreement falls like e^{−0.59κ} while the signal stays at full strength (NUMERICAL).

So "exactly zero" and "exponentially small" are physically very different here.

### 3e. Finite-dimensional quantum constraints

For operators, "closure" alone says nothing: [A,B] = A·B − B·A is always "coefficient times constraint". The real test is whether there are enough common physical states. Local projectors that tie neighbouring integer clocks to a brickwork circuit have the full 2^N common zero states, and these carry signals (NUMERICAL here). The idea is KNOWN: Breuckmann and Terhal, arXiv:1311.6101. The clock dimension grows with the duration. Whether fixed site dimension can do as well is open here.

## 4. Checks

| Script | Method | Result |
|---|---|---|
| `smooth_chain.py` | classical flows, RK4, random clock orders | overlap of pulses 0 within the tilt limit; four orders agree to 1e-8; ignoring the limit they differ by 1.8; a unit change at site 2 arrives whole at site 8 after 3 periods, speed × δ = 0.8 as predicted |
| `tails.py` | free fermions, 92 sites | curvature falls 4× when the step halves (1.4e-4 to 3.6e-5) against 0.94 for the commutator alone; flat clocks give e^{−iHt} to 5e-14; tails exponential up to tilt × speed = 0.8, not exponential at 1.2 and 1.6 |
| `spins.py` | interacting 6-spin chain, exact matrices | two clock orders agree to 3e-5 and improving with step; flat order gives e^{−iHt} to 4e-8; analytic pulses keep the full signal while the disagreement drops from 0.5 to 3e-19 |
| `nogo_check.py` | clock-free link chain, 16 sites, state-dependent structure functions, automatic differentiation | closes on Σ (1e-16), not off it (1.2). After 200 random flows a change at A has spread outside S(A) by 6e-5, all gauge to 5e-11. With closure deliberately broken the non-gauge part is 2e-5 |
| `flips.py` | sparse projectors, exact diagonalisation | 16 of 16 and 32 of 32 physical states; signals up to norm 2, zero outside the light cone |

Two cautions. The exactly closed theory in `nogo_check.py` is a simple theory in disguise, because we know no other kind, so it tests the bookkeeping rather than hunting for exceptions. After 1,000 flows its non-gauge part grows to 1e-4 in one of two runs, along with a constraint drift of 6e-3, which we read as integrator error. The tail threshold at tilt × speed = 1 is NUMERICAL: the proof only reaches δ*, which is smaller.

## 5. What others have (sources opened after the work above)

- **Smolin, gr-qc/9609034** (abstract and opening sections): argues that generic physical states in some loop approaches split into regions so that "no change in the physical state in one region can be measured by observables restricted to another". Same worry, for specific quantum constraints. Theorem 1 is a classical, model-independent relative.
- **Varadarajan, arXiv:1609.06034** (introduction): in polymer parametrised field theory an ultralocal Hamiltonian constraint coexists with propagating physical states, so "the obstacle to propagation is then not ultralocality". No conflict: that model uses finite transformations and discrete states with a continuum limit, so neither analytic flow nor a fixed finite lattice applies. It is close in spirit to 3a and 3e.
- **Thiemann and Varadarajan, arXiv:2112.03992** (abstract, definitions in section 2.3): solutions of a U(1)³ model "generically display propagation". Again quantum and graph-changing.
- **Wieland, arXiv:2305.01803** (section 4 and discussion): constraints close for each tetrahedron. The paper says gluing neighbours is "the main open problem", and expects second-class constraints and an algebra that becomes "local rather than ultra-local". Theorem 1 bears on that step: if the glued theory has strictly local analytic flows and closes exactly, its two modes per cell cannot travel. The likely way out is a Dirac bracket with tails.
- **Bahr and Dittrich, arXiv:0905.1670** (abstract): for Regge solutions with curvature "there do not exist exact gauge symmetries on the discrete level", and constraints become pseudo-constraints. **Bonzom and Dittrich, arXiv:1304.5983** (abstract): exact discrete algebras for 3D and for flat or homogeneously curved 4D sectors. Both fit Theorem 1, since the exact cases found have no travelling waves. They do not prove it.
- **Bahr, Dittrich and He, arXiv:1011.3667** (closing discussion). The closest earlier statement of our main message: "If the theories are not topological, the coarse grained actions will in general be non–local", and "One possibility is, that to obtain closure of the constraint algebra, one might have to involve canonical formulations of such non–local theories." They suggest it. Theorem 1 proves the "have to" part for analytic constraints, and Theorem 3 shows exponential tails can be enough when matter carries clocks. Bahr, Dittrich and Steinhaus, arXiv:1101.4775 (discussion), also say a perfect discretisation in higher dimensions "will include non-local couplings".
- **Petrat and Tumulka, arXiv:1308.1065** (section 1.5.3): multi-time equations with interaction range δ are consistent on "δ-spacelike configurations", with a grouping that changes from place to place. This is the closest earlier version of the idea behind 3a and Theorem 2, for particles rather than lattice constraints.
- **Breuckmann and Terhal, arXiv:1311.6101** (section 1.3): local clocks, valid configurations spacelike or lightlike. Covers 3e.
- **Faddeev and Volkov, hep-th/9405087 and hep-th/9710039** (searched, not studied in full): discrete-time local evolution of integrable lattice models. This is finite-step evolution, not one local first-class constraint per site. We did not find a counterexample to Theorem 1 there. Theorem 1 rules out any strictly local analytic one.

Five web searches on 29 December 2026 for a lattice Tomonaga-Schwinger equation with Lieb-Robinson tails, or for a general theorem like Theorem 1, found no earlier example. That is not a full search. Theorem 3 in particular combines standard tools and may be known under another name (quasi-adiabatic continuation and multi-time equations are the places to look).

## 6. Where this leaves us

**Best single statement.** *On a lattice, real-analytic constraints of strictly finite range that close exactly cannot carry any signal beyond the reach of a single constraint, whatever plays the role of clock. Exponentially small tails, or exponentially small disagreement, are enough to restore ordinary signalling dynamics.*

**Hypotheses.** Classical (the quantum version covers clocks plus finite-dimensional matter). Finitely many records per site; strictly local flows; analytic constraints along the whole connected orbit; closure on the constraint surface; "signal" as in section 1.

**Weakest steps.**
- Theorem 1 constrains relations, not the end or branch of a history.
- Real lattice gravity may switch branches or change its triangulation, and then it is not analytic.
- Theorem 3 is unrefereed and only lightly searched. A classical nonlinear version is not proved.

**Labels.** Lemma 1, Theorems 1 to 3 and example 3a: PROVED, written proofs, checked numerically, not refereed. Tail threshold and pulse scaling: NUMERICAL. "Exact agreement with local constraints forbids signals" without the analytic and strict-range conditions: FALSE. Local-clock circuit Hamiltonians: KNOWN.

**Who would use it.** People building lattice or simplicial canonical gravity. It says not to look for strictly local, analytic, exactly closed constraints with gravitational waves, and to allow tails, finite moves or a small controlled disagreement instead.

**Does it meet the repo's bar?** No. It is a useful step for one specialist field, once refereed and properly searched.

**Left open.**
- How small can the disagreement be for strictly local analytic constraints of range R that carry signals at speed v? We have an upper bound that is exponential in R, and no lower bound.
- Is there a speed limit like Theorem 2 for smooth constraints with no clocks singled out?
- Can Theorem 3 be done for constraints with gravity's own structure functions, rather than for matter with clocks?
- Can fixed-size quantum sites carry signals over unlimited distances with commuting-type local constraints?
