# The common game, frozen before the teams split

29 December 2026 · Claude for Andrew Ward · D254 and the output-contact part of D240. Every team uses this file. Any change is listed at the bottom with a reason.

## Plant

* **Signal S.** F20's even flat bank: $M$ equal slots, one A excitation, $|c\rangle=M^{-1/2}\sum_i|i\rangle$, the common C spectator present in every setting, and the quiet input (no A, same spectator).
* **Acquisitions.** Two distinct channels, held by Alice and Bob. Each is a row of $M$ separate pointers written by F20's contact $H=\sum_{i}J(2n_i-I)Y_i$, with its own switch, own coupling $J_A,J_B$, own blank pointers and own readout time. $K$ rows in the scaling test. Both named errors are measured on each row: miss $\epsilon$, false hit $q$.
* **Physical time is supplied.** The contacts can be gates in F20's autonomous chain. Preparation, routing and the clock are priced there and are not counted as contact time.

## Interventions, drawn afresh after setup

1. *Quiet or packet.* F20's occupation challenge.
2. *Address.* A named slot $i$, uniform.
3. *Phase pair.* The sender at port X applies the identity or a balanced sign $D_z$ to the packet ($\sum_i z_i=0$). This is the **influence bit** $x$. It changes no occupation. Everything else is held fixed.
4. *Latch flips and erasures.* Each latch independently, immediately before sealing.

## What is sealed at T

S (or its measured outcome), Alice's row, Bob's row and any key share each of them retains. Nothing prepared later may enter except as declared communication or shared entanglement. At $T'\ge T$ the coalition compares. The sender's setting is revealed afterwards, only to score.

*An influence $x\to R$ exists by $T$* means: the unconditional states of $R$ at $T$ under the two settings of $x$, all else fixed, have trace distance $D_R(T)>0$. No postselection. The late-only control has $D_R(T)=0$ for the sealed systems.

## Two scores on the same run ensemble

* **Retention.** After the comparison, audit the original latch. Name the kind of record: *bit* (any slot occupied), *block* (which of several blocks), *address* (which slot), *reference* (a quantum system entangled with the address). Error $\delta$ is the mean probability, over uniformly named slots, that the audit is wrong. A row that is never touched ("untouched original") is reported separately from a row that was handled and still reads correctly ("handled original"). A record rebuilt from another copy counts as a substitute.
* **Influence gap.** $G=\Pr(\hat x=1|x=1)-\Pr(\hat x=1|x=0)$ on all runs, with one fixed instrument that does not know whether the run is named, quiet or phase.

F16's forward algebra-inclusion test stays separate. A hit on a packet, or a gap $G$, does not establish it.

## Policies compared

| Policy | Allowed |
|---|---|
| Alone | one receiver, with the total budget |
| Untouched | the coalition acts on S and all rows but one |
| Classical | local instruments with unlimited classical messages, adaptive |
| Coherent | any joint instrument on S and both rows |

Prices: contact action (energy × time over ħ), rows touched, entangled qubits consumed, classical messages, trials, stored bits, keys.

## What would kill the main idea

(a) A known theorem gives the full answer. (b) A coalition can see the influence with no effect on any address record, at any M. (c) The gap between policies disappears when the classical coalition gets the same total budget, including the entanglement the coherent coalition uses.
