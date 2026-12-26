# Referee report: T05-08

Refereed on 26 December 2026 by an agent that took no part in the work. It attacked the claims before opening the folder, then read PROOF.md line by line.

## Verdict: holds, with changes

The proofs in PROOF.md are right. The README isn't, because it drops a condition the proof needs.

**The trade-off (claims 3, 3b and 3c) is only proved for starting states where A and B aren't already entangled. For entangled starts it's FALSE.** PROOF.md says "for any product input state". The README's table, its short answer ("The rule holds over any length of time, however complicated the theory's memory") and its laboratory section leave this out.

Three smaller faults:

- The no-force result needs a field that starts out knowing nothing about where the bodies are.
- "Variance" has to be read as an operator difference, not as two measurements.
- A closely related published bound, 2611.17642, is described wrongly in the log and missing from the README.

| Claim | Verdict | Label |
| --- | --- | --- |
| 0. Headline already in 2501.13030, Theorem 5 | Right | KNOWN |
| 1. Exact conservation, no force that varies with distance | Holds if reworded | PROVED |
| 2. Classification for Markovian position-diagonal noise | Holds, one small wording fix | PROVED |
| 3. `Var(dP_A) Var(dT)` bound, with ħ² or ħ²/4 | Holds for unentangled starts only | PROVED there, FALSE for entangled starts |
| 3c. `Var(dP_A) Var(dP_B)` version | Same | PROVED there, FALSE for entangled starts |
| 4. Can't be improved, and no floor on the leak alone | Holds | PROVED |

## The attack that worked

Take ħ = 1 and a shared coin with chance w of heads.

- **Heads:** read `p_A` and `p_B`, then output momenta `p_A/w` and `p_B/w`.
- **Tails:** read `x_A` and `x_B`, then output two packets with momenta `+F(x_A - x_B)` and `-F(x_A - x_B)`.

This uses shared dice and local measurements only, so hypothesis S holds. The average total momentum is conserved exactly for every state (m = 0). The mean impulse on A is exactly `(1-w) F(x_A - x_B)`, the same wherever the pair is. So every condition listed for the ħ² bound is met.

Now start A and B entangled, with a sharp relative position and a widely spread centre, so that T is close to zero. T is still close to zero afterwards. With `F(r) = r` and w = 1/2, on a grid:

| Spread of the centre | Var(dP_A) | Var(dT) | Product | Claimed minimum |
| --- | --- | --- | --- | --- |
| 1 | 0.8125 | 0.250 | 0.203 | 0.25 |
| 3 | 0.7569 | 0.0278 | 0.0210 | 0.25 |
| 10 | 0.7506 | 0.0025 | 0.0019 | 0.25 |

The product goes to zero while the claimed minimum stays put. By hand, `Var(dT) = <T²>(1-w)/w`. A small finite example (four levels per body) gives exactly 0 against a claimed 1.

**The A-B version fails too.** Give the same entangled state a phase `exp(iwr²/2)` and use w = 0.9. The product is 0.0011 against a claimed 0.01.

**Why.** The proof transposes B's half of the state. A product or separable state stays a state when you do that. An entangled one may not.

**What survives without the condition.**

- The part that doesn't use S: `Var(dP_A) Var(dT) >= (ħ²/4) <d_A g + d_B g - d_A m>²`, for any state. For a translation-independent pair force this says nothing.
- The full bound, if all branch operators depend only on position, because then only the probability of each position matters. My channel isn't of that kind. The README's Newtonian formula for that kind of noise isn't affected.

## Claim by claim

**Claim 1.** I derived this without the proof, and the two agree. Exact conservation makes each branch operator commute with T, up to the field's jump. A product operator that does so must have factors that each shift momentum by a fixed amount. It holds for entangled starts too. Three things are missing from the wording.

- **A field that already holds a record.** The theorem holds the field's starting state z fixed. If z starts out correlated with where the bodies are, the push can follow the distance. For example `K = exp(iF(d)(x_A - x_B))`, with d read from z, is a product, conserves T exactly, and pushes by F(d). So a field told the bodies' positions beforehand can work out Newton's force for them and conserve momentum exactly. It just can't respond to where they really are. Corollary 1.1 and the README's "no force that varies with distance, Newton's included" should say "for a field whose starting state doesn't depend on the bodies' positions".
- **Every starting state.** "Never changes" has to mean for every starting state. PROOF.md says so, and the README should.
- **Linear evolution.** Schrödinger-Newton type theories aren't linear, so they're outside. The README should say so.

**Claim 2.** Every step follows: the form of Phi, the first-order test vector, the null vector (1, -1) and the converse. One gap in wording: "Phi depends only on r and r'" is false if a local Hamiltonian contains an outside potential that Phi cancels. Assume that local potentials are counted in Phi, or that the local Hamiltonians conserve momentum by themselves. The README's "separate motion" needs the same limit. Corollary 2.1 is right: I rechecked the placement and signs.

**Claim 3.** I got both signs of the inequality independently, by a direct expansion for product operators. The removal of means, the transposed cross term and the step to separable mixtures all follow. Corollaries 3.1 and 3.2 follow for unentangled starts. My tests, in dimensions 2 and 3:

- 3,000 random local channels on product states, and 3,000 on separable mixtures, with a classical carrier: no violation.
- An optimiser on product inputs reached 0.9986 of the limit and never passed it. On entangled inputs it reached 1.78 times the limit.

As the proof says, it assumes finite second moments and existing derivatives. It doesn't prove the operator-domain details.

**What "variance" means here.** P at the end and P at the start don't commute, so "the variance of the change" is ambiguous. The definition used is `<(P_out - P_in)²>` minus the mean squared, with both as operators in a larger closed system. That's consistent. It isn't the spread you'd get by measuring P twice, because the first measurement would wipe out the position information the bound relies on. Nor is it the growth in the variance of P, which has an extra correlation term. The README should say this in one line.

**Claim 4.** I worked out the measure-and-push model by hand and checked its position kernel by numerical integration. It gives exactly the potential `±Kr²/2`, plus `D_T = 2k` and `D_A = k + K²/(2k)`. The product is `K² + 2k²`, so the limit is approached, and D_T can be made as small as you like. The line about "a local quadratic Hamiltonian removes any unwanted self-force" isn't needed, because nothing is left over. It's also risky: a separate outside potential would break average conservation.

**Claim 5 (headline KNOWN).** Correct. I opened 2501.13030v3. Its Theorem 5 is titled "Total momentum statistics change". Its classicality condition is about sectors that collapse, and it says "it neither includes nor excludes LOCC". The README describes this fairly.

**Scripts.** I ran both. `verify.py` passes and its numbers match the README. `attack.py` reached 0.9986, as stated. **Both test the trade-off only on product or separable starts, and the README doesn't say so.** That's why the scripts didn't show the fault.

**Numbers.** I recalculated the thresholds for 1 mg and 1 g, the heating figure and the LISA Pathfinder leak. All agree. The "below 2 fm/s² per mass" figure is in 2405.05207, section IV.

## Exact changes needed

1. README, claims 3, 3b and 3c: add "for starting states in which A and B aren't already entangled (product or separable). It's FALSE for entangled starts".
2. README, "Memory doesn't help": add the same condition.
3. README, "What a laboratory could look for" and "Where it stops": say that the general bound needs the two masses to start unentangled. The formula for position-only Markovian noise doesn't.
4. README claim 1 and PROOF.md Corollary 1.1: add that the field's starting state doesn't depend on the bodies' positions, that conservation holds for every starting state, and that evolution is linear.
5. PROOF.md Theorem 3: after "It also holds for separable inputs", add that it fails for entangled ones, with the example above. Say the same at Corollaries 3.1 to 3.3.
6. PROOF.md Theorem 2 and README claim 2: count any local potentials in Phi, or require the separate motion to conserve momentum.
7. PROOF.md Proposition 4: delete the sentence about removing self-force.
8. README, under the table: one line on what the variance means.
9. LOG.md and the README's "Earlier work": correct and add 2611.17642.
10. README, "How to check it": say that the scripts test unentangled starts only.

## Earlier work

Searched on 26 December 2026, on the web and with arXiv abstract queries. Topics: classical gravity with momentum conservation, total-momentum diffusion, local operations with conserved charges, Wigner-Araki-Yanase theorems with local operations, and noise bounds with memory. I opened these as PDFs and read the relevant parts, not every page.

| Paper | What it has | What's left |
| --- | --- | --- |
| 2501.13030v3 | Theorem 5: the total-momentum distribution must change. Theorem 6: the centre of mass diffuses | A number, and a no-entangling assumption in place of collapse |
| 2603.26075 | Eqs. (25) and (26): necessary noise for any Galilean-invariant, time-local model that is Newtonian on average | Memory, and exact conservation |
| 2605.26215 | Eq. (11): enough noise to be imitated by local operations, under Born-Markov assumptions and for separable inputs | Same |
| **2611.17642** | Eq. (60) and Appendix A: `S_A S_B - |S_AB|² >= 4ħ²K²` (one-sided spectra) for linear monitoring-and-feedback models with independent local ancillas. It's a relation between noise spectra | Models that aren't linear, finite times, exact conservation |
| 1311.4558 | The product noise bound, taking the "Markovian limit" for the carrier | Memory |
| 2311.08971 | Theorem 1, with separate conservation at each half-step. The README's reading is fair | As the README says |
| 2205.00198, 2506.15291 | A single-probe theorem, and a toy model that loses angular momentum | As the README says |
| 2611.31247 | A causal Schrödinger-Newton theory, made consistent with energy-momentum conservation by a corrector field | It conserves expected values, not whole distributions, so it doesn't contradict claim 1. Worth citing |

LOG.md calls 2611.17642 "a determinant bound for Markovian local channels". The paper works with input-output spectra and isn't framed as Markovian. So part of "Kafri-Taylor without the memoryless assumption" is there already, for linear models. README claim 3c should say so.

I found no earlier example of claims 1 or 2, or of the finite-time trade-off for general product channels. The tools are standard: Cauchy-Schwarz for a channel and for its partial transpose, and the fact that an exactly conserved unitary commutes with every branch operator.

## Not checked

- Operator-domain details in infinite dimensions, for Theorems 2 and 3.
- The aside that eq. (36) of 2603.26075 may have a misprint, beyond seeing that the script's arithmetic gives 6.3e-10 Hz.
- The rotation remark, beyond noticing that the algebra carries over.
- The follow-on idea in proposals.jsonl.
- Whether a bound with other constants holds for entangled starts under extra conditions.

## Code

- [referee/attack.py](referee/attack.py): written before the folder was opened. Random channels, the finite example and the entangled counterexample on a grid.
- [referee/attack2.py](referee/attack2.py): the A-B counterexample, my optimiser and the check of Proposition 4.
