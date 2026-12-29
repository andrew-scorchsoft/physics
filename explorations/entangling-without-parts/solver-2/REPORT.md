# Solver 2: can a constrained classical field entangle two labs?

29 December 2026. Claude Opus 5.6. The models and derivations were done before opening any paper. No specialist or second agent has checked this.

**Bar:** not met. The two main positive statements turned out to be published already. What is left is a clear sorting of cases, one caution about the plaquette dynamics, and two short inequalities.

## Answer

Gauss's law by itself doesn't help a classical field to entangle anything. What matters is whether the field still has a state of its own at the cut between the labs.

| What "classical field" means | Constraint | Can it entangle the labs? |
|---|---|---|
| Flux through the cut fully dephased, with moves made of local gates | exact | No. PROVED here; KNOWN (Spalvieri, Garmier, Giacomini) |
| Every link dephased fully | exact | No, and superpositions of the charge go too |
| Flux through the cut is a random classical number, links inside each lab stay quantum | exact | No. Each run is a product of local unitaries |
| Field is a c-number set by matter averages | only on average; the misfit is the charge variance | No. Product unitary for a product state |
| Measure each charge separately and feed forward | only up to measurement error | No. Costs sqrt(Gamma_A Gamma_B) >= J |
| Flux dephased at a finite rate | exact | Yes, below a threshold, or always if only shared links are dephased |
| Field has no state of its own (Coulomb or Newtonian form), and the total field is dephased or measured | exact | **Yes**, if gamma < g^2 cot(theta) |

The last row isn't a trick with constraints. The field at a point is then E_A + E_B, so reading it is a joint measurement on both labs. It is outside LOCC (local operations and classical communication) from the start.

## Conventions

H = J A(x)B, and noise -1/2 [Gamma_A (dA)^2 + Gamma_B (dB)^2 + 2c dA dB] on coherences. For a slaved field with E = A a_l + B b_l on link l (A, B = +-1; a_l, b_l are half the field differences), H = (g^2/2) sum E^2 and dephasing sum_l gamma D[E_l], we get J = g^2 a.b, Gamma_A = gamma a.a, Gamma_B = gamma b.b, c = gamma a.b, and cos(theta) = |a.b| / (|a||b|).

## Model 1: abelian gauge theory

**One dimension.** With an open end and fixed charge in each lab, every link's flux belongs to lab A, to lab B, or is the same number for all states. The energy sum E^2 is then a sum of local terms: J = 0 and nothing entangles. PROVED (one line). A constraint alone carries only the total charge across the cut, never where the charge sits.

**One plaquette.** Charge +1 on the left at top or bottom, charge -1 on the right at top or bottom. Solving Gauss's law exactly leaves |a, b, e>, with e the flux on the top link. So the physical space is a sum over e of C^2 (x) C^2, and also equals A (x) mediator (x) B in dressed variables. The electric energy is additive within each e. Only the plaquette term, which changes e, lets the labs entangle.

*Definitions of a lab* (g^2 = K = 1, no dephasing, negativity at t = 0 and t = 4):

| Definition | t = 0 | t = 4 |
|---|---|---|
| Dressed, field traced out | 0 | 0.396 |
| Electric centre (sector by sector) | 0 | 0.418 |
| Extended Hilbert space | 0.727 | 1.762 |
| Dressed, string routed the other way | 0 | 0.224 |
| Bare charge only | 0 | 0 |

The extended value is non-zero at the start because it counts superposed flux shared at the cut. The bare value is always zero, because moving a charge alone breaks Gauss's law. Dressed values depend on the dressing. The electric-centre value is the safe one to use.

*Dephasing* (largest centre negativity on a 0.5-spaced time grid up to t = 12, NUMERICAL):

| Rate | Shared links only | Own links only | All links |
|---|---|---|---|
| 0 | 0.460 | 0.460 | 0.460 |
| 0.1 | 0.310 | 0.251 | 0.172 |
| 0.3 | 0.174 | 0.067 | 0 |
| 1 | 0.034 | 0 | 0 |
| 10 | 0.0004 | 0 | 0 |

**Strict limit.** Dephase the cut flux completely after each step. If each step is split into local gates, the negativity is zero to rounding. If the electric and plaquette terms act together within a step, it is small but not zero (0.015 for one step of length 4, 4e-6 for 64 steps). So "dephase at every step" gives zero only for local gates or in the limit of short steps.

**Shared-mode lemma, PROVED.** Suppose the field sees the labs only through s = a + b, up to local terms, and starts independent of them. Start the labs in |++>. Let F(s,s') multiply the coherences, with F(s,s) = 1. Then the labs are entangled at any time when F(0,1) differs from F(1,2) (local phases removed).
*Proof.* The partial transpose has entries F(a+b', a'+b)/4. The vector (|00> - |11>)/sqrt2 has expectation (1 + 1 - 1 - 1)/8 = 0. A positive matrix must then send it to zero, but its components on |01> and |10> are proportional to F(0,1) - F(1,2) and its conjugate. So the matrix isn't positive.
This is why dephasing only the shared links suppresses the entanglement without a cut-off rate. A purely classical random field has F depending on s - s' only, so the lemma is silent there, as it should be.

**Does constrained dephasing kill superposition?** Yes, for any two states whose fields differ on a dephased link. Superpositions with the same flux on every dephased link survive. If only the flux at the cut is classical, position superpositions inside each lab survive, and the labs still can't entangle.

**A caution.** Dephasing E in the real plaquette also kicks the loop. For small rates and large K the dynamics match the slaved formula with 1.5 times the loop noise (K = 40, gamma = 0.01, t = 8: 0.384 against 0.389). At gamma = 0.1 they don't (t = 8: 0.079 against 0.172), and the late-time threshold is about 0.19 g^2, against 0.27 for the slaved formula with the factor. My reading, not proved, is that the noise spreads the compact loop angle and weakens the force itself. The slaved threshold is therefore not the threshold of the local gauge theory.

## The threshold for a slaved field

**Statement.** With arbitrary local dynamics added, the noisy evolution never creates entanglement from a product state exactly when

    Gamma_A Gamma_B >= J^2 + c^2.

For uniform dephasing of the total field this is gamma >= g^2 cot(theta).

**Status: KNOWN.** It is Lemma 3 of Wang, Pedernales and Plenio (arXiv 2611.05044), for general Hermitian operators. Kafri and Taylor (1311.4558, eq. 17) have the Gaussian version, including the correlated-noise term. I derived it independently:
- *Necessary:* the partially transposed generator, on states orthogonal to the starting product, is [[Gamma_A, -c -+ iJ],[.., Gamma_B]]. A negative eigenvalue means entanglement at short times.
- *Sufficient:* use product Kraus operators (1 + sqrt(dt) alpha A)(1 + sqrt(dt) beta B), with beta = -(c+iJ) conj(alpha)/Gamma_A and the spread of alpha^2 chosen to give c. All moments match (checked to 1e-15).

This shows the map is separable, not that LOCC can do it. Wang et al. prove LOCC under a stricter condition.

**Checks.** Five lattice geometries: bisected threshold and cot(theta) agree to four decimals. A separate Lindblad code with random local fields and random product states finds entanglement at 0.9 of threshold and none at 1.1. In the Diosi-Penrose (DP) model the formula gives critical distances 0.850872 and 2.21093 sigma, matching both numbers in Trillo and Navascues (2411.02287).

**Compared with the ordinary bound** (sqrt(Gamma_A Gamma_B) >= J, uncorrelated noise). Noise acting evenly on the total field needs

    sqrt(Gamma_A Gamma_B) >= J / sin(theta),

so the constrained bound is **stronger or equal, never weaker**. It is equal only if the noise can sit where just one lab's field changes, or if the fields are orthogonal. In the lattice examples the increase is 0 to 4%.

**Least noise when the total field is measured and fed back.** The back-action and feedback noise add to gamma = 1/(4 s^2) + g^4 s^2 >= g^2. At that minimum the labs entangle exactly when cos(theta) > 1/sqrt2, meaning the two field differences are within 45 degrees. On the lattice this needs wide superpositions facing each other closely (gap 1, width 32: cos = 0.747, negativity 0.005). Nearly all other cases tried don't entangle. This is the DP loophole in one geometric line.

**If the record is kept,** one joint link already entangles the labs with no force at all: reading A + B on |++> gives average conditional negativity 0.25, while the average state stays unentangled. A field that LOCC can describe never does this. NUMERICAL, and clear by hand: the middle outcome is a Bell state.

## Model 2: energy as the charge

Chain: clock A, link 1, clock B, link 2. The field's own energy counts:
E1 + (k/2)E1^2 = H_A and E2 + (k/2)E2^2 = H_A + H_B. The Hamiltonian is the outer flux E2.

- The clocks entangle, because field energy makes E2 non-additive (negativity 0.2246 at k = 0.3, t = 6). The solved and unsolved codes agree to six decimals.
- There is no separate mediator dynamics here. Lab A starts out correlated with link 1 through the constraint. Link 1 then couples to B and passes that on.
- **Link 1 made classical:** clock A's energy superposition goes (contrast 0.997, 0.675, 0.020, 0.000 for rates 0, 1, 10, 100). A strictly classical, exactly constrained energy record stops the clock. Nothing entangles, but nothing ticks either.
- **Threshold, leading order in k:** gamma_1 gamma_2 = chi^2, with chi the cross term in E2. A special case of the known law.
- **Record of the full, non-linear E2:** I found no finite gamma_1 that makes the generator non-entangling (50-digit arithmetic, up to 1000 times the leading value). The amounts quickly become tiny. NUMERICAL.
- **Reading only the outer mass E2** projects the clocks onto a Bell state: average conditional negativity 0.25.

**Constraints that don't commute.** On a chain with coupled neighbours, [h_1, h_2] is not zero. Demanding E_l = H_(up to l) with ordinary commuting link variables leaves **0 of 8, 16, 32 and 64** states for 3 to 6 sites. Without coupling, all survive. So this form of constraint can't be imposed exactly once energy flows between sites, for a classical or a commuting quantum record. Real gravity has more structure (momentum constraints and a closed algebra) that this toy leaves out.

## Two short inequalities

**1. Visibility and constraint misfit, PROVED.** A classical field record E goes with branches of charge q0 and q1. Let s0, s1 be the r.m.s. values of E - q in each branch, and V the normalised coherence left, even with the record in hand. Then

    V <= (s0 + s1) / |q1 - q0|.

*Proof.* V <= sum sqrt(P0 P1). Write q1 - q0 = (E - q0) - (E - q1) inside the sum and use Cauchy-Schwarz on each part. It is tight: two-point records reach it.
Exact constraint means V = 0. The same bound holds for a quantum field, but only for the bare matter; there, recombining matter with its field restores the coherence.
It is a simple relative of the decoherence-diffusion trade-off of Oppenheim et al. (2203.01982). I found no earlier example of this form, but searched only lightly.

**2. Neighbouring energy records, PROVED.** If classical records E1, E2 commute with all matter, the r.m.s. misfits obey s1 s2 >= |<[H_1, H_2]>| / 2. *Proof:* the misfits E - H have the same commutator as H_1, H_2, so apply Robertson. For nearest-neighbour coupling the commutator is the energy current between the sites. So a classical field can't track local energy exactly while energy flows.

## Closest papers, opened after the work

- **2512.19806v2**, Spalvieri, Garmier, Giacomini. Section 4 and Box 4.3 prove the sector-by-sector LOCC theorem for a lattice model. It covers my strict-limit result. I didn't see finite dephasing rates in it.
- **2511.02683v5**, Di Biagio. Argues that mediation depends on the gauge: it holds in the covariant form and fails in Coulomb form. That is my last table row in words, and it cites DP as an example.
- **2411.02287v2**, Trillo and Navascues. DP can entangle, and the joint measurement is the reason.
- **2611.05044v1**, Wang, Pedernales, Plenio. The general threshold above.
- **1311.4558v1**, Kafri and Taylor. The Gaussian threshold, and excess noise >= 2|g|.
- **2512.17024v2**, Boulle and Franzmann. Dressing spoils exact independence of the labs. No dephasing calculation that I found.
- **2307.02557**, the Newtonian limit of classical-quantum gravity. It has a stochastic Newtonian constraint. I only searched this for its treatment of constraints and didn't read it through.

## Best single statement

*In an abelian lattice gauge theory with Gauss's law exact, a fully classical flux at the cut can't entangle the two sides. If the field is instead treated as fixed by the matter with no state of its own, dephasing it is a joint measurement, and entanglement gets through exactly when gamma < g^2 cot(theta).*

**Hypotheses.** First half: finite lattice, commuting constraints, local gates or the short-step limit. Second half: one two-valued charge position per lab (or one operator per lab), white noise, uniform rate, starting unentangled.

**Weakest step.** Carrying this over to gravity. The energy model has no momentum constraint, no shared normalisation of time, and one spatial dimension. The bridge from the local gauge theory to the slaved field also fails at strong dephasing in my own numerics.

**What an experiment would conclude differently.**
- Seeing entanglement still rules out a classical field with its own state and local couplings. Constraints don't weaken that.
- It doesn't rule out DP-type models unless the geometry has cos(theta) < 1/sqrt2. So quote theta: design the superpositions so the field differences are more than 45 degrees apart and the DP-strength loophole closes.
- Any visible interference already rules out a classical field obeying the constraint *exactly* where the two fields differ. The live question is the size of the misfit, s0 + s1 >= V |q1 - q0|.

## What this leaves open

- What is the true threshold in a local gauge theory when the dephasing also heats the field? Is the drop from 0.27 to 0.19 real for a non-compact field?
- Is there a consistent classical record of local energy once momentum constraints are added, and does inequality 2 survive?
- Between the separable and the LOCC conditions, can classical feedback actually reproduce the map?

## Files

`model1_reduced.py` and `model1_kinematic.py` (two independent codes, agree to 1e-7), `model1_threshold.py`, `model1_threshold_compare.py`, `threshold.py`, `angle_scan.py`, `dp_check.py`, `model2.py`, `model2_threshold.py`; `.out` files hold their output. `common.py` is the shared negativity function. Each runs in seconds.
