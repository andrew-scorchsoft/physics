# What is already known about finding an influence when no clock is right (D266)

29 December 2026 · Claude, literature search only · nothing is proved here, and no specialist has checked it. It extends [SEARCH-CLOCKS](../round2/SEARCH-CLOCKS.md) and [SEARCH-FINAL](../round2/SEARCH-FINAL.md). "Opened" means I downloaded the text and read the part quoted.

> **Correction by the lead, same day.** Item 3 below, and the lines that say a joint test does "no damage to the records", are **FALSE** as we define damage. The published tests preserve the *packet*. Our records are checked on runs that name one slot, and there the joint question "flat or not?" misreads the slot with chance $2(M-1)/M^2$, about $2/M$ (checked for $M=4,8,48$). That is small and doesn't depend on any clock, but it isn't zero.

## Verdict

| Strand | Verdict |
|---|---|
| **1. Detecting a balanced sign that sits in an unknown place** | **KNOWN**, exactly and with certainty. It is the Deutsch–Jozsa problem (1992), and its shared version dates from the late 1990s |
| **2. Doing it with local measurements when every row is shifted** | **Corollary** of the standard GHZ test, whose check commutes with every shift. Not found written down |
| **3. Doing it jointly without harming the records** | **Corollary** of published non-destructive GHZ verification |
| **4. What messages alone must cost readable records when S is uncertain too** | **No earlier example found.** This is the only part of D266 that looks open |
| **5. Blocks balanced for many shifts at once** | The general problem is **KNOWN** and named: *indecomposable zero-sum sequences*. A November 2026 paper has a sharp threshold for random signs. Our version, with shifts of one sign and slots kept apart, was **not found** |

**What this means for the plan.** The lead's first thought is right in kind and old: "flat or not?" doesn't care where a balanced sign sits. So don't present detection with an uncertain signal clock as a result. The price in records is all that could be new, and it seems to turn on strand 5.

## 1. The unknown pattern

| Source, opened | What it has | What it lacks |
|---|---|---|
| [Cleve, Ekert, Macchiavello and Mosca, quant-ph/9708016](https://arxiv.org/abs/quant-ph/9708016), section 3, which describes Deutsch and Jozsa (1992) | A flat superposition picks up signs $(-1)^{f(x)}$. If $f$ is balanced the amplitude to return to the flat state "is zero. Therefore … it can be determined with certainty whether $f$ is constant or balanced." It holds for **any** balanced $f$, so a shifted one is included | One holder. No records, no clocks |
| [Brassard, Cleve and Tapp, quant-ph/9901035](https://arxiv.org/abs/quant-ph/9901035), Theorem 4 and its proof | **Closest to strands 1 and 2.** Two parties share $\sum_i\lvert i\rangle\lvert i\rangle$ and put on signs $x_i$ and $y_i$. After local Hadamard transforms the outcomes always agree if $x=y$, and never agree if $x$ and $y$ differ in exactly half the places. Neither needs to know the other's pattern | Two parties, aligned labels, and the measurement destroys the labels. It's used to show a communication cost |
| [Hashimoto, Soeda and Murao, 2208.12519](https://arxiv.org/abs/2208.12519), version 2, Proposition 2 and Appendix E | "Identity versus Haar-random" unitary, including the one-sided test where "random" is never said falsely | Averages over all unitaries, not a balanced sign. No local limit, no records |
| [Montanaro and de Wolf, 1310.2035](https://arxiv.org/abs/1310.2035), section 4.2.1 | Testing equality to a fixed pure state by projecting on it | No local limit, no disturbance |

Shift-finding algorithms, such as [quant-ph/0211140](https://arxiv.org/abs/quant-ph/0211140), solve the opposite task: they look for the shift.

**Scope to watch.** This needs a flat packet and a sign balanced over the whole packet. If the shift isn't round a circle, a shifted sign may no longer be exactly balanced, and certainty goes.

## 2 and 3. Local and joint tests of a GHZ-like state

* [Li, Han and Zhu, 1909.08979](https://arxiv.org/abs/1909.08979), section III.B, Eqs. (16) and (17). The best local test of a many-valued GHZ state mixes one check that reads the labels ($P_0$) with checks that read only phases. With every $r_k=0$, the phase check is that the outcomes of $X$ on each row sum to zero modulo $d$. **$X$ is the shift itself, so offsets on any row can't affect this check.** I take that from their formula, for shifts round a circle. The paper assumes $d$ is an odd prime for this scheme. It doesn't discuss clocks or shifted rows. It covers one-way messages too (section on "GHZ-like states"). The phase check destroys the label it is run on.
* [Liu, Shang, Han and Zhang, 2005.01106](https://arxiv.org/abs/2005.01106), Theorem 1 and Appendix G. Checks can be made one after another through a helper system, so that "the target states are preserved". For GHZ states the checks include $XXX$. This is a **joint** measurement: the helper touches all three rows. So a joint test should find the sign with no damage to the records, whatever the offsets. The lead should confirm that in one line for $M$ slots.
* I read the titles of papers since June 2024 that cite these two (30 and 11). None mentions misaligned frames or clocks. The nearest by title, "Verification of Entangled States Under Noisy Measurements" ([2406.01470](https://arxiv.org/abs/2406.01470)), is about measurement noise, by its abstract.

**No published test here puts a price on the labels.** The local scheme reads labels or phases on a given copy, never both.

## 4. Nobody's clock agrees with the event

| Source, opened | What it has | What it lacks |
|---|---|---|
| [Bartlett, Rudolph and Spekkens, quant-ph/0302111](https://arxiv.org/abs/quant-ph/0302111) and [review, quant-ph/0610030](https://arxiv.org/abs/quant-ph/0610030), sections II.C and III.A | If the whole set of systems is turned by one unknown amount, information in their **relative** state survives. "The relative state of the qubits carries information regardless of the existence of a SRF" (shared reference frame) | This covers an unknown offset common to all three. It doesn't cover separate offsets, an influence tied to an outside frame, or records |
| [Marvian and Spekkens, 1312.0680](https://arxiv.org/abs/1312.0680), section II | A state splits into "modes of asymmetry", and symmetric processing can't mix them. This is the natural language for asking which scales of a sign survive a clock window | No local limit, no record error |
| [Laing and others, 1003.1050](https://arxiv.org/abs/1003.1050), Eqs. (2) and (3); GHZ version [2606.12284](https://arxiv.org/abs/2606.12284), June 2026, Eq. (14) | Key sharing with unknown, slowly changing **phases**. A quantity $C$ built from several settings "is independent of the relative angle" | Assumes the time or path basis is shared ("we set $Z_A=Z_B$"), which is just what we lack. Needs many runs with the same offset |
| [Jannessary and others, 2303.17549](https://arxiv.org/abs/2303.17549) | Entanglement witnesses without aligned axes | Uses up shared singlets, so it isn't messages alone |

**Laboratory work.** The nearest set-up is *nonlocal modulation*. In [Chapman and others, 2407.17330](https://arxiv.org/abs/2407.17330), two photons entangled in frequency show correlations that "depend on the cumulative temporal phase modulation experienced by both". So a phase pattern put on one photon is found by comparing both. There the clocks that matter are the ones driving the two patterns, because the aim is to make one cancel the other. It treats offset as a fault to remove. [2609.35488](https://arxiv.org/abs/2609.35488), September 2026, models clock error in time-bin entanglement as events put in the wrong bin. Neither asks what the test does to a time record.

**Communications theory.** An unknown delay is routine. [Jayaram and Murthy (2013)](https://ece.iisc.ac.in/~cmurthy/Papers/media/chandrasekhar_taes_2013.pdf) treat it as a composite test and say timing uncertainty "leads to a loss of signal energy, it does not impose a fundamental limit on signal detection". That agrees with strand 1. The signal can be copied and searched cell by cell, so it has no counterpart to our record price.

**So the price is the open part.** DATED.md needs S to name a block that is balanced in the event's frame. I found nothing that covers that step when S is unsure of the frame.

## 5. Balancing one block for many shifts

Take each slot and list the sign it would have for each of the $d$ shifts S allows. That gives a vector of $d$ signs per slot, and all of them add to zero. A block that works for every shift is a subset that also adds to zero. So the question is how far a zero-sum list of sign vectors can be split.

| Source, opened | What it proves |
|---|---|
| [Kuhlmann, Oertel and Wengiel, 2611.14140](https://arxiv.org/abs/2611.14140), 10 November 2026, Theorems 1.1 and 1.2. **The most useful find** | The longest zero-sum list of $d$-long sign vectors that can't be split has length about $d^{d/2}$, up to factors exponential in $d$. For **random** sign vectors there is a sharp change at length $d\log d/\log4$: shorter lists almost never split, longer ones almost always do |
| [Alon and Vu](https://web.math.princeton.edu/~nalon/PDFS/av1.pdf), Theorem 3.5.1 | The older form, "indecomposable hypergraphs", with $D(n)=n^{(1/2+o(1))n}$ |
| [Alon and Berman (1986)](https://web.math.princeton.edu/~nalon/PDFS/Publications/Regular%20hypergraphs,%20Gordon's%20lemma,%20Steinitz's%20lemma%20and%20Invariant%20Theory.pdf), Proposition 3.2 | A short proof of an upper bound by Steinitz's lemma. Its method carries over to blocks |
| [Manurangsi and Meka, 2504.18489](https://arxiv.org/abs/2504.18489), October 2026 | Splitting into $k$ classes that are each **nearly** balanced for $d$ patterns: the error needn't exceed order $\sqrt d$ per class (credited to Doerr and Srivastav), and that can't be improved in the worst case |
| [Alon and Graur, 2006.16613](https://arxiv.org/abs/2006.16613) (abstract and introduction) | Necklace splitting: $n$ bead colours shared equally among $k$ people with at most $n(k-1)$ cuts |

**What none of them has:**
* Our vectors are neighbouring windows of *one* sign, not independent. The random threshold may not carry over.
* Theorem 1.2 says a list can be split once. It doesn't give a full split into blocks of a chosen size.
* Our slots must also sit at least $w$ apart. No source has that together with balance.
* The necklace theorem controls the number of cuts, and makes no promise about spacing.

**A lead, not a result.** Blocks in DATED.md have at most $M/w$ slots. If the random threshold is a fair guide, exact balance needs $M/w$ to be above roughly $d\log d$. With $d\approx w$ that means windows of up to about $\sqrt M$ slots, give or take a logarithm, not a fixed fraction of the packet. Near-balance may do much better: order $\sqrt d$ in a block of $M/w$ slots. So test exact and near balance separately. My guess is that smooth and rough signs will behave very differently. That would be the "something in between" that the plan hopes for.

## Does anyone ask the question?

**Not this one.** The nearest is still Bartlett, Rudolph and Spekkens (2007), section VII:

> "What is the answer to such questions in the case where one has an imprecise RF or two parties share RFs that are only partially correlated?"

"One has an imprecise RF" fits S's uncertain clock better than it fitted round two. They mean information tasks in general. They don't mention hidden influences or records. [Giovanakis and others, 2612.29554](https://arxiv.org/abs/2612.29554) (abstract), 17 December 2026, "raise the question of which information is accessible relative to frames whose resources are limited", again in general. Nobody was found asking for blocks balanced over shifts.

## Safe wording

"That a flat state reveals any balanced sign, known or not, is due to Deutsch and Jozsa. The phase check used in GHZ verification isn't affected by shifts of the rows. We found no earlier example of the cost in record error when the signal's own clock is uncertain (searched 29 December 2026)."

Don't claim detection with an unknown pattern, detection with unknown offsets, or a harmless joint test.

## What was searched, 29 December 2026

* **arXiv:** about 85 title and abstract queries. Ten newest-first lists (15 each, to 28 December) covered reference frames, state verification, time-bin entanglement, clock synchronisation, channel discrimination, superselection, local operations and messages (two lists), quantum clocks, and hypothesis testing with symmetry.
* **Web:** ten searches. **Zenodo:** 21 public GET searches with no key. The first six matched too loosely to be useful. The rest found nothing close. **GitHub:** seven repository searches. Only teaching code for Deutsch–Jozsa came up.
* **Citations:** OpenAlex, June 2024 on, read by title: 1909.08979, 2005.01106, 1003.1050, 1312.0680 and 2407.17330.

**Gaps.** Many exact-phrase queries returned nothing, which is weak evidence. I didn't open Deutsch and Jozsa (1992), Doerr and Srivastav, or Huckemann, Jurkat and Shapley. They're described only through the papers above, and I didn't try to get them. Open the first two before a paper cites them directly. No source I tried to read was closed to me. I read named theorems and their scope, not whole papers, and checked no proofs. The balancing literature is large, and I searched it only briefly: try "zero-sum", "Graver basis" and "Steinitz" again if strand 5 becomes the result.
