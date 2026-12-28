# When does collapse work as a description?

28 December 2026 · D175 and D176 · OpenAI Codex for Andrew Ward's research programme. AI derivations and reviews. No outside specialist review or laboratory data.

**A laboratory can look completely classical to one observer while another can still detect its phase.** Consider a measuring device that copies a bit. An observer reading the display can predict a repeat reading using an ordinary mixture. Someone who controls the entire device and all its records can instead measure interference. These are different questions about the same preparation. If the first observer sends the bit to a protected log before the test, that transmission changes the answer. If the second observer erases every copy, there may be no independent record left to compare.

[Framework and assumptions](FRAMEWORK.md) · [What the observers can tell each other](FOUNDATIONS.md) · [Physical limits](PHYSICAL.md) · [Literature index](SEARCH.md) · [Experiments](EXPERIMENTS.md)

## What appears to have survived

### Can a record pass an audit after an interference test?

Take ten **independent** logical bits. On hidden calibration trials send one of the 1,024 possible words. Require the apparatus to give the whole word back correctly with probability at least 99.804878% for every input (rounded here). On separate trials ask it to tell a coherent superposition of all words from the uniform classical mixture, given equal odds. The same device must handle both tasks, without a flag telling it which trial this is.

| What is checked | Best possible success in telling the preparations apart |
| --- | ---: |
| Only the returned word on calibration trials | 99.9512% |
| A protected witness written at preparation must meet the same accuracy | 52.2557% |
| A perfect protected witness | 50% |

These figures use the exact error $2(1024-1)/1024^2$ in the first two rows. In the first row a single binary projection tests for the uniform superposition. Each basis input is very unlikely to trigger that flag. **When it does, only one returned word in 1,024 is correct.** An excellent overall score can hide severe disturbance in the very cases that matter. Even matching reduced witness states on all those inputs and both test preparations can hide a rewrite [R416](SEALED-BLIND.md).

The second row optimises over the tags too. It caps what *any* joint tester can achieve when a separate readable register remains outside coherent control. The tester may have a correlated local copy of the witness's mistakes. The bound applies even if it knows the classical guess. Ten copies of **one** outcome still describe just two labels, where the two optimal curves agree. Neither test assigns an unobserved word to a coherent trial.

[Working paper F08](../../papers/foundations/foundations-08/record-survival.pdf) · [Endpoint proof](CALIBRATION.md) · [Protected witness](SEALED.md) · [Noisy inputs](WINDOW.md) · [Independent derivations](BLIND.md) and [witness calculation](SEALED-BLIND.md) · [Mathematical audit](REVIEW.md) · [Final read](F08-REVIEW.md)

### A separate question in interferometry

[Sun and colleagues, §IV](https://arxiv.org/pdf/2609.24074) ask whether two particular scores fit inside a quarter-circle for four and five paths. The wave score $W$ measures the best test against dephasing. The path score $P$ measures the unevenness of the path probabilities. Both are normalised to a maximum of one. The question uses **no outside witness**.

Our answer is yes for both. $W^2+P^2\le1$ holds for every state exactly for two through five paths. There are violations for every larger number of paths. The paper also gives the entire attainable region. At five paths the largest possible wave score is 0.625 at $P=0.75$, but tends to about 0.602 immediately to the right. One distribution of populations stops being possible. Both individual scores change continuously with the state. An uncertainty interval straddling the jump should include both branches.

[Working paper F07](../../papers/foundations/foundations-07/paths.pdf) · [Proof](PATHS.md) · [Independent calculation](PATHS-BLIND.md) · [Review](PATHS-REVIEW.md) · [Switch and equality](SPLIT.md) · [Separate check](SPLIT-REVIEW.md) · [Final read](F07-REVIEW.md)

**Significance.** The dimension result answers a specific open question in the preprint. The two sharp record tests could help laboratories design meaningful audits. [The search](FINAL-PRIOR.md) found no earlier example of the exact classification or the specific comparison of record tests. Known results already supply the main ingredients, including two-path complementarity, optimal symmetric decoding, extremal distributions, possible jumps and the likelihood method. The two papers share a trace-distance calculation. They give no common dynamical law that would justify a further synthesis paper.

## Fourteen questions about the measurement problem

| Question | What the calculations support |
| --- | --- |
| 1. Can collapse be effective? | Yes. Replacing the state by a mixture is exact if every allowed effect gives the same probabilities on the two. For a specified tolerance it may be a controlled approximation. |
| 2. Two legitimate descriptions? | Yes, for specified tasks. The display can have a diagonal reduced state while the whole lab retains phase. Conditioning on the value seen adds information that a reduction alone does not supply. |
| 3. What happens when observers meet? | A protected message naming the branch removes the local interference signal. A message saying only that a measurement happened need not. If the phase is tested first, later agreement on the current display cannot authenticate the earlier one. [Joint probabilities](FOUNDATIONS.md). |
| 4. A frame transformation? | Restriction composes for nested sets of tests. A channel can sometimes simulate another record. Two different global phases with the same local state rule out a general inverse. For incomparable observers neither direction need exist. This falls short of relativity. |
| 5. How much to distinguish from complete collapse? | For equal branches and independent unread markers with total overlap $v$, the best one-copy gap is $v/2$. At fixed positive error below 50%, the copy count grows as $1/v^2$ for small $v$. Even collective measurements obey this. Distinguishing two models with identical accessible states is impossible. |
| 6. More than any embedded observer has? | Yes at a specified event behind a causal cut, or asymptotically for an assumed cap on preparations and access. No universal ceiling follows for every possible future experiment. [Ledger](FRAMEWORK.md). |
| 7. Does processing matter independently? | Yes. A bounded fan-in decision circuit can be too shallow to read the parity of an already measured string. The same file suffices with a deeper circuit. One bit and more time suffice sequentially. This explicit separation gives no generic hardness theorem for scrambling. |
| 8. One transition? | No common size or information-density law survived. Missing one wire can defeat any amount of computation. With all wires a large cat state can be easy. A dimensionless sample scale $Tv^2$ works in one model. A different scale, relative entropy per record against the demanded error exponent, controls [F08's noisy test](WINDOW.md). |
| 9. Is classical reality an equivalence class? | Exact equality of accessible statistics defines classes. A class can contain a coherent state and a mixture. A classical account of a whole experiment also needs compatible predictions for all allowed interventions. Approximate equality need not even be transitive. |
| 10. Effective irreversibility? | Yes, when the required copies or controls leave the accessible region. Reversibility can return with a change in access to the same preparation. Redundant but correlated errors can defeat exponential suppression. |
| 11. Why one experience? | Unanswered. Even perfect agreement of every accessible probability leaves the underlying alternatives underdetermined. Restricting a set of measurements selects no outcome. |
| 12. Born rule? | Assumed in the probability of every test. No derivation. |
| 13. A new deviation from quantum mechanics? | None. The [two circuit designs](EXPERIMENTS.md) test instrument models. The GRW and CSL comparison needs mass distributions and paths, which these qubit counts do not specify. The hardware prediction is untested. |
| 14. A bridge to spacetime? | A shared problem of which measurements distinguish two candidates, with causal restrictions. No derivation of a metric, field equation or source of gravity. |

## What carries over from earlier work

We started from [merged PR 88](https://github.com/andrew-scorchsoft/physics/pull/88) and the [observer goal](../joining-up/OBSERVER-GOAL.md). The following links distinguish five different failures.

* **Never acquired.** D138 [R328](../horizon-information/laws/balance.md) limits inference from approximate null balance. D154–155 [R356–359](../horizon-information/records/) separate missing pressure information, sampling cost and a concrete Bell protocol. In R356 a whole family of one-length readings misses a pressure exactly. Acquiring another length changes the experiment. Here every proper GHZ marginal can miss exactly the same phase.
* **Too few observations.** [R381–385](../observer-budgets/) cover stability on a finite strip, dynamic averages, rare tails, one-history comparisons and field reconstruction. [R377–378](../detector-threshold/) show why sharing one physical sample can change a scaling exponent. These exponents do not transfer to the independent copies here.
* **Processing after acquisition.** D129 and [R379–380](../observer-budgets/README.md) distinguish late classical indexing from a detector's coherent memory. A reread defeats the former. The latter limits proximity to one bit of Bell evidence per pair, even though strong evidence can remain. Our shallow parity example freezes the entire file and charges the final comparison.
* **Causally excluded.** An identical state on every incoming wire forbids distinguishing the preparations at that event. D139 [R343–349](../gravity-from-information/RESULTS.md) also requires a physical response law. [G01](../../papers/gravity/gravity-01/) needs directional information and [G12](../../papers/gravity/gravity-12/) assumes brane dynamics. The [finite AdS](../finite-ads/) and [galactic inference](../galactic-inference/) results illustrate the importance of specifying the probe. None establishes quantum collapse.
* **Wrong protocol.** [D122](../bell-settings/observers/README.md) refuted a universal rule based on commutator size. [F05](../../papers/foundations/foundations-05/) and [corrected F06](../../papers/foundations/foundations-06/) use a particular noisy count. At noise a small fixed multiple of $n^{1/4}$, blocks of maximum size $o(n)$ lose Bell evidence under the stated partial-transpose condition. A growing number of blocks alone is insufficient. The noise hypothesis matters. Here a local $X$ parity can beat every analysis of the wrong record.

The concurrent causal-diamond and finite-reference work, galactic kinetic optics and shared detector investigations have separate claims. We use no unmerged conclusion from those branches.

## Reproduce and challenge the results

From the root use Python 3 with NumPy, SciPy and SymPy. Both paper folders include their own build instructions.

```sh
export OPENBLAS_NUM_THREADS=1
python explorations/record-survival/check_paths.py
python explorations/record-survival/verify_optima.py
python explorations/record-survival/check_windows.py
python explorations/record-survival/framework_check.py
python explorations/record-survival/lab_check.py
```

The [finite optimisation](OPTIMA.md) checks 45 cases with independent upper and lower certificates. [The rate search](RATES-PRIOR.md) and [blind proof](BLIND.md) include the tails and second transition beyond F08. The [copy and causal audit](FRAMEWORK-REVIEW.md) and [lab review](LAB-REVIEW.md) check model predictions. Simulations are not independent experimental evidence.

## What remains open

[Two precise follow-ups](NEXT.md) would test how much the ideal control matters. D181 places a hidden intermediate read on a fixed clock. It is now [answered up to logarithms](../persistent-histories/README.md): the exponential loophole closes, but a price of about one over the number of bits replaces it. D182 limits the number of paths that can interfere together. A stronger physical account would have to bound every permissible pre-emptive intervention using the dynamics of an embedded apparatus. Even success on that question would still leave the selection of a definite outcome unexplained.
