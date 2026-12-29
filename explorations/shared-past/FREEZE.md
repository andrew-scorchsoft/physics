# Frozen prediction P57

29 December 2026 · Claude, lead. Written and pushed before any holdout below was run. The formulas come from [the blind derivation](TRADEOFF-BLIND.md), [the device](DEVICE.md) and [the order analysis](ORDER.md). The tester must build a separate implementation from [the game](GAME.md) and may not import those scripts.

**How much can this fail?** Parts 1 to 5 test proved formulas, so a miss means a wrong proof or a wrong link from the Hamiltonian to the formula. Part 6 is a conjecture and can simply be false. These are synthetic tests. There is no laboratory data.

**Plant.** One excitation on $M$ slots. Rows written by $J(2n_i-I)Y_i$. Seed 20261229 for anything random. $G$ is the influence gap, $\delta$ the mean address error on named slots, with the full plant simulated and no postselection.

| Part | Setting (held out) | Prediction | Rival prediction |
|---|---|---|---|
| 1. Coherent price | $M=10$ and $12$, perfect rows, one probe contact set for $G=0.6$ and $1$ | $\delta=$ 0.020421, 0.113726 ($M=10$), 0.017032, 0.095248 ($M=12$). No instrument found by an independent optimiser is lower | Two-path law with no $M$: 0.1 and 0.5 |
| 2. Messages only, original latches, $M=2$ | $n=2$ at $\delta=0.05$ and $0.15$. $n=3$ at the same values | Largest $G$: 0.19 and 0.51. For $n=3$: 0.12990 and 0.38971 | Same as coherent: 0.43589 and 0.71414. Or "records pass, so nothing is found": 0 |
| 3. Rebuilt records | As part 2 for $n=2$, but only the unflipped audit, reports may rewrite latches | $G$ rises to 0.43589 at $\delta=0.05$. The same protocol fails the flip audit on some latch setting with error at least 0.25 | The flip audit makes no difference |
| 4. Paired correlation | $M=6$, two real rows with $\epsilon_A=\epsilon_B=0.1$, $q=0.02$, both read in the contact basis $Y$, then S corrected and tested. Compare Bob's true readings with readings drawn from an independent copy of his row. Every single-receiver law stays the same | True pair: $G=1$. Swapped: $G=u_B^2=0.04$ with the same decoder. Best decoder without Bob: $u_B=0.2$. ($u=(\sqrt{\epsilon(1-q)}+\sqrt{q(1-\epsilon)})^2=0.2$) | Pooling adds nothing because each receiver alone sees 0 |
| 5. Unnoticed record and timing | $M=12$. (a) an unheld third row with the part 4 errors. (b) slot-dependent stopping with $\sigma_E\tau/\hbar=0.15$, signs in halves or alternating. (c) late-only control | (a) full coalition falls from 1 to 0.2, named and quiet laws of the held systems unchanged. (b) 0.7244 and 0.9942. (c) sealed systems have $D(T)=0$ | Record quality on named slots predicts the gap |
| 6. **Conjecture** | $M=4$, $n=2$, messages only (true LOCC, any number of rounds), original latches with *worst-case* error $\delta\le0.05$ | No protocol exceeds $G=0.19$ | Separable instruments do better at large $M$, so LOCC may too |

**Tolerances.** Parts 1, 3, 4, 5: absolute error $10^{-3}$ on every number. Part 2: the best protocol reaches the value within $2\times10^{-3}$ and a valid upper bound (for example a positive-partial-transpose relaxation or an independent proof) does not contradict it. An optimiser beating a value by more than $10^{-3}$ is a failure. Part 6: any explicit LOCC protocol with $G>0.192$ at worst error 0.05 is a failure. If none is found and no bound is proved, part 6 is **unresolved**, not passed.

**Modest perturbation, scored separately.** A 3% timing error on the probe contact at $G=1$, $M=12$: $G\ge0.995$ and $\delta$ within 0.012 of its ideal value.

**Overall.** P57 passes only if parts 1 to 5 and the perturbation all pass. Part 6 is reported by itself.
