# What "a lasting history" can mean, and what each meaning buys

28 December 2026 · D181 and D194 · Claude. Definitions, assumptions, failed ideas and links for [this investigation](README.md). Proofs are in [THEOREM.md](THEOREM.md).

## Seven meanings of "the record lasted"

A record is a register $R$ with orthogonal words $P_x$. "Gap" is how much better than chance, doubled, a test can tell a superposition of all words from their ordinary mixture, when the word is also read at the end.

| Meaning | Definition | What follows for the gap |
| --- | --- | --- |
| 1. Good at the end | For each definite input $x$, a final reading gives $x$ except with probability $e$ | At most about $\sqrt{2^ne}$ for $n$ bits. An error of $2/2^n$ still allows almost everything ([F08](../../papers/foundations/foundations-08/record-survival.pdf)) |
| 2. Good every $\tau$ steps | The same after every $\tau$-th layer of gates | The needed reliability, in bits, grows as the volume a signal can cross in $\tau$ (Theorem 4) |
| 3. Good at every step | The same after every layer, with nobody reading | At most about $\sqrt n\,T\sqrt e$ after $T$ layers (Theorem 2) |
| 4. Never seen to change | Someone reads after every gate. The logged word ever changes with probability $Q$ | At most $2\sqrt{WQ}+Q$. Watched and unwatched runs differ by at most $\sqrt{WQ}+Q/2$ (Theorem 1) |
| 5. Written event by event and kept | Each event goes to its own cell, on a schedule that is itself recorded | The same bound, whatever the number of histories (Theorem 3). Imperfect writing adds $\sqrt{\sum_k\varepsilon_k}$, where $\varepsilon_k$ is the chance of misreading a fresh record of event $k$ (Theorem 5) |
| 6. Good on superposed inputs too | The reading matches for every input, including halves of entangled pairs | Nothing left to see. This *is* dephasing, so it assumes the answer |
| 7. The same physical record all along | The register was never emptied and refilled | Not testable from any fixed list of check times ([proof](ARROW-AND-SELF.md)) |

Two further properties are separate from all seven. **Redundant** means several places each hold the word. **Sealed** means a copy lies outside the tester's control. Sealing removes the $2^n$ in row 1. Redundancy alone does not decide what is recorded: one state can hold two incompatible facts, each several times over ([ADVERSARY](ADVERSARY.md), objection 7).

**Could be read, was read, and is held out of reach** are three different things. Most confusion in this topic comes from swapping them.

## What we assume

| Assumption | Where it's used | If it fails |
| --- | --- | --- |
| Quantum theory and the Born rule | Everywhere. $e$, $Q$ and the gap are Born probabilities | Nothing here derives them |
| A fixed register and fixed words | All theorems | Choosing the words is the preferred-basis problem. We don't solve it |
| The word is read at the end | Theorems 1 to 5 | Rotate the word at the very end and the full gap appears with $e=0$ |
| Every word is tested, not an average chosen by the tester | Theorem 2 | A test confined to rare words hides easily |
| Gates of bounded size, in layers | Theorems 2 and 4 | One global gate has fan-in $2^n-1$, and F08's limit returns |
| Bounded strength of the coupling that changes the record | Continuous time | $Q$ alone says nothing, by the Zeno effect |
| A new entry goes to a cell fixed in advance or by earlier entries | Theorems 3 and 5 | FALSE without it. The time of writing carries hidden coherence |
| A fresh fragment for each event | Theorem 5 | Fragments shared between events are open |
| Blank memory at one end of time | Making any copy | This is where an arrow of time gets put in. We don't derive it |

## Ideas that failed

| Claim | Verdict | Why |
| --- | --- | --- |
| Lasting, redundant, checkable records force a classical world | **FALSE** | A 1,000-bit word can be 99.75% readable after every step while a test sees its superposition with gap 0.9975 |
| Only the entries matter, not when they were written | **FALSE** | A superposed choice of writing time gives gap 1/2 with no entry ever seen to change. Our first three wordings of Theorem 3 all fell to this |
| Good reading at every step rules out seeing interference | **FALSE** | It sets a price. An error of about $1/(nT^2)$ per word, up to logarithms, is enough to see it |
| Record-keeping gives time a direction | **FALSE** | The condition reads the same backwards. We built an observer who remembers the future beside one who remembers the past |
| An observer inside the system faces a different limit from one outside | **FALSE** | Once you list which registers each can reach, the limits are the same |
| Checks can show a record really lasted | **FALSE** | Every set of results at fixed times also fits a record that was wiped and rebuilt in between |
| A small chance of ever seeing a change shows that watching is harmless | **FALSE** | Watch often enough and the chance goes to zero while the difference stays |
| Keeping records separately saves an exponential number of copies | **FALSE** | It brings the number needed from proportional to $L$ events down to $\ln L$. Part of that was already in Strasberg's formula |
| Our watched-record law is a general law of its own | Demoted | Its skeleton is published, and in continuous time it is ordinary interaction strength |

## How it compares with F08

| | F08 | Here |
| --- | --- | --- |
| When must the word be readable? | Only at the end | At every step, every $\tau$ steps, or as each event happens |
| Error at which $n$ bits can still show a gap of one half | About $1/2^n$ | About $1/n$, up to logarithms, in $\log n$ layers |
| What a sealed copy adds | Removes the $2^n$ | Not needed: frequent readability already does it |
| Shared rule | $\sqrt{(2^n-1)e}$ | $\sqrt{WQ}$, where $W$ adds up how many different words each step can turn into the same one. One global step has $W=2^n-1$ |

F08's results stand. They answer a different question, and both sets of numbers are ends of one rule.

## Links to the rest of the project

* **[Diamond observers](../diamond-observers/README.md), D178, R420–421.** Those also price interference by integrated interaction strength. There a charge must cross $d$ steps, so early signals are exponentially small. Here each bit moves one step.
* **[Record survival](../record-survival/README.md), D175–176.** Its warning that good averages hide rare disasters is the reason for asking about every step.
* **[Bell tests with coarse counts](../../papers/foundations/foundations-06/).** Both show that keeping the wrong record hides what a better one shows. No calculation carries over.
* **Gravity from information, D139, and causal diamonds, D161.** No link survives. Theorem 4 counts qubits in a region of space. It has no metric, area or entropy ([SIDEWAYS](SIDEWAYS.md), items f and g).
* **Listed open problems.** We read twelve that looked relevant. None is moved.
