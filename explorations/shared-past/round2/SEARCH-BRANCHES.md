# Do hard pairs of branches mean a hard whole? Reading and search

29 December 2026 · Claude, reader and searcher. This checks "The survivor" in [SIDEWAYS.md](SIDEWAYS.md). I took no part in that note. No specialist has checked this, and nobody has refereed my own derivations below.

## Verdict

* **The principle is KNOWN.** Cryptographers proved in 2022–23 that testing a superposition against its mixture is the same task as interfering two *groups* of branches, split by one bit of the label. Consistent histories has had the same warning about pairs, with the same factor $(n-1)\epsilon$, since 1995.
* **The fault in Taylor and McCulloch is real but smaller than claimed.** One of the three criticisms is an error in an appendix. One is an unstated assumption. One isn't a criticism.
* We found no earlier note of either point about their paper. Taylor's later PhD thesis couldn't be opened, so this isn't settled.
* **Recommendation: not a round of work.** It is worth at most a one-page remark. It doesn't meet the bar.

## 1. What the paper says

[Taylor and McCulloch, 2308.04494v4](https://arxiv.org/abs/2308.04494), 10 March 2025. The text extracted from [the published PDF](https://quantum-journal.org/papers/q-2025-03-25-1670/) is identical to v4. $C_I$ is the cost in gates of interfering two branches, and $C_D$ is the cost of telling them apart.

**Definition 4.** A decomposition is good "if $C_I(|\psi_i\rangle,|\psi_j\rangle,\epsilon)-C_D(|\psi_i\rangle,|\psi_j\rangle,1-\epsilon)\gg1$ for all $i\neq j$, where $\epsilon$ is a sufficiently small constant ($\ll\frac12$)."

**Eq. (46)**, section 8:
$$|P(m|U,\rho)-P(m|U,\rho_{\rm diag})|\le\sum_{i>j}\sqrt{p_ip_j}\,\big|P(m|U,|{+_{ij}}\rangle)-P(m|U,|{-_{ij}}\rangle)\big|$$

Two sentences follow it.

* The words: if telling $|\pm_{ij}\rangle$ apart is infeasible for all pairs, "then so is discriminating between $\rho$ and $\rho_{\rm diag}$."
* The numbers: if every pair costs at least $C$, "it must take at least $C$ gates for the the probability of any outcome to be different … by at least $\sum_{i>j}\sqrt{p_ip_j}\Delta$."

SIDEWAYS.md quoted the first sentence and left out the second. The second is correct and prints the factor in full.

**Eq. (53)**, Appendix B. "Suppose the initial state $|\Psi_0\rangle$ has low entanglement between distant regions", such as a product state. Then the pair cost "approximately lower-bounds the complexity of reversing":
$$C_I(|\psi_i\rangle,|\psi_j\rangle,\Delta)\lesssim C(|\Psi_t\rangle,|\Psi_0\rangle,\Delta)\ \text{ for all }\Delta$$
The premise is that all pairs are good at $\epsilon$. The proof ends: "since $|\Psi_t\rangle=\sum_ic_i|\psi_i\rangle$, the relative complexity … must be at least as large as the right hand side". The only approximation they discuss is the cost of preparing $|\Psi_0\rangle$.

**Limits the authors do state**

| Topic | What they say |
|---|---|
| Natural evolution | The claim is for "any local operators after natural time evolution". That includes "specifically directed" evolution, but not frequent, precise error correction |
| Feasibility | "just because an operation requires many gates doesn't mean it's infeasible". They lean on noise, which spoils long circuits |
| Tiny signals | Section 2.3: "If the interference complexity is high even for getting tiny probability differences", then no phase information comes cheaply. This is for two branches |
| Precision | Footnote in section 6: "it would be useful to have upper bounds on how complexity … can increase as the tolerance $\Delta$ is decreased" |
| Weights | Appendix D.1 keeps unequal weights $p$. Appendix D.2 shows good coarse splits give good fine splits, for three branches |
| Depth | Footnote in section 2: results should carry over to other measures "so long as they capture total circuit size rather than just depth" |
| Number of branches | Never tied to $\epsilon$. The conclusion expects "exponential proliferation of branches" |

**Fairest reading.** They have two branches in mind, or a tree split two ways at a time ("the branching of branches … can be performed independently"). They mean "no useful signal at all" by infeasible, and claim only that nature won't undo the state. On that reading the physical picture stands.

## 2. The three criticisms

| Criticism | Verdict | Why |
|---|---|---|
| 1. The sum over pairs isn't small | **Survives as an unstated assumption** | Eq. (46) and the sentence with numbers are right. But a fixed $\epsilon$ in Definition 4 doesn't deliver the words. The authors never say $\epsilon$ must shrink as branches multiply |
| 2. Eq. (53) uses a false step | **Survives as an error in the appendix, with a different counterexample** | See below. The intended message holds for exact reversal when two branches carry comparable, sizeable weight |
| 3. A ceiling on the guarantee | **True, but not a criticism** | It is Eq. (53) repaired. Any test of the whole state costs at most one reversal plus a check, so no guarantee could promise more |

### The arithmetic, checked

* **Criticism 1.** For $M$ equal branches, testing "are we back at the start?" gives each pair a signal $2/M$. The bound is $\frac{M(M-1)}2\cdot\frac1M\cdot\frac2M=1-\frac1M$, which is exactly the true difference. So the numbers in SIDEWAYS.md are right.
* With any weights, the factor is $\frac12(M_{\rm eff}-1)$, where $M_{\rm eff}=(\sum_i\sqrt{p_i})^2$. The guarantee says something only while $\epsilon<2/(M_{\rm eff}-1)$.
* **Criticism 2, the step.** A sum can be simpler than its parts, with gates counted and no conjecture. Write $|0^n\rangle$ in the basis given by the columns of a Haar-random unitary. The sum costs nothing, while its terms are exponentially hard.
* **Criticism 2, the statement.** Eq. (53) also fails as printed for *two* branches, in the paper's own example 3.2. Take $\Psi=(|0^n\rangle+|\eta\rangle)/\sqrt2$, with $\eta$ random and orthogonal to $|0^n\rangle$. Doing nothing already gives overlap $0.707$ with $|0^n\rangle$. So at $\Delta=0.7$ the reversal costs zero gates, while $C_I$ is exponential and $C_D$ is small.
* **Cause.** Eq. (55) treats a map of accuracy $\Delta$ as a test of strength $\Delta$. For two equal branches it only guarantees strength $2\Delta^2-1$.
* **Repair.** An exact reversal, plus a check of all $n$ qubits, interferes branches $i$ and $j$ with signal $2\sqrt{p_ip_j}$. So good branches do imply hard exact reversal if some pair has $2\sqrt{p_ip_j}\ge\epsilon$. Many small branches escape this.

### Faults in SIDEWAYS.md

* Its cluster-state example counts **depth**, which the paper excludes. It also has easy pairs. It shows nothing about the paper's gate count. Use the examples above.
* "Two branches of equal weight are safe" holds only for accurate reversal ($\Delta$ well above $0.71$).
* Its conjectured cost $\epsilon\sqrt M$ for $\sum_x|x\rangle|f(x)\rangle$ doesn't match the best method I found. Alternating reflections give signal about $2T^2/M$ after $T$ rounds, so $T\approx\sqrt{\epsilon M/2}$ is enough (NUMERICAL, $M=10^2$ to $10^6$). Search bounds give only the lower limit $\epsilon\sqrt M$. They agree at fixed $\epsilon$.
* $C_I$ is the smallest circuit for a *fixed* pair, so it can have facts about $f$ built in. A count of uses of $f$ alone doesn't bound it. Also, if circuits with short advice could solve every problem in PP, each branch of an easily made state would be easy to make too. So a large gap in plain gates needs a complexity assumption (my sketch).

## 3. Who already has it

Everything here was opened as full text unless marked.

| Source | What it has | What it lacks |
|---|---|---|
| **[Dall'Agnol and Spooner, TQC 2023](https://doi.org/10.4230/LIPIcs.TQC.2023.2)**, Theorems 2 and 28, Claim 30 | You can't tell a superposition of messages from its measured mixture **if and only if** you can't switch a chosen *bit* of the message. Advantage $\varepsilon$ becomes $(\varepsilon/2\ell)^2$ for $\ell$ bits, so the loss goes with the log of the number of branches. Claim 30, for $N$ outcomes at once, loses a factor $N$ | Commitments, not branches of matter. We make the translation |
| **[Gunn, Ju, Ma and Zhandry, 2210.05138](https://arxiv.org/abs/2210.05138)**, Remark B.4 | The same result with sign flips $\{I,Z\}^{\otimes n}$: random sign patterns *are* the packets | Same |
| [Cao and Xue, CRYPTO 2022](https://eprint.iacr.org/2022/671), **abstract only** | "when the size of preimages of each hash value is bounded by some polynomial", the pair property (no collisions) and the whole property (collapsing) "must hold simultaneously". The gap "is sensitive to the size of preimages" | Pairs there means *finding two*, not interfering two |
| **[McElwaine, quant-ph/9506034](https://arxiv.org/abs/quant-ph/9506034)**, Eqs. (2.4) and (3.13), Theorem 6 | For $n$ histories with pair overlaps at most $\epsilon$, sums can be out by $\epsilon(n-1)$. A bound on each unnormalised pair alone "is not sufficient for any $\epsilon(\delta)>0$" | Overlaps, not gate costs |
| [Yi, Ye, Gottesman and Liu, 2310.04710](https://arxiv.org/abs/2310.04710), Eq. (3) | Code error $\tilde\varepsilon$ and local variance $\varepsilon$ obey $\varepsilon/4\le\tilde\varepsilon\le2^{k/2}\sqrt\varepsilon$ for $k$ logical qubits, so size enters | Not about pairs of codewords directly |
| [Bostanci, Nehoran and Zhandry, 2411.00529](https://arxiv.org/abs/2411.00529), Theorem 5.1 | Extends the swap rule for two states to group actions on many states | Doesn't discuss pairs against the whole |
| [Aaronson, Atia and Susskind, 2009.07450](https://arxiv.org/abs/2009.07450), Theorem 2, Corollary 1 | For two states, swap cost is at most the cost of preparing the sum, "ignoring constant factors and $\varepsilon$". This is the step Appendix B stretches | More than two branches |
| [Ambainis, Magnin, Roetteler and Roland, 1012.2112](https://arxiv.org/abs/1012.2112), introduction and Theorem 29 | "straightforward" to prepare $\sum_x\lvert x\rangle\lvert f(x)\rangle$, but erasing the index takes $\Theta(\sqrt N)$ uses of $f$ | Branch language |
| [Strasberg and others, 2601.19703](https://arxiv.org/abs/2601.19703), introduction | "discrimination errors can accumulate when considering the totality of histories" | Records, not interference |
| [2609.30148](https://arxiv.org/abs/2609.30148), Eq. (2.30) | Already defines branches by a *total* interference summed over all pairs | Few-site tests only |

[Riedel, 2506.15663](https://arxiv.org/abs/2506.15663) repeats the pair rule. It says which-branch information survives noise "of complexity up to $C_I:=\min_{i,j\ne i}C_I^{i,j}$", up to error $\epsilon$, without noting the number of branches.

**The authors' own code already adds up all pairs with weights.** See `benchmark_decompositions.py` in [Taylor's repository](https://github.com/jordansauce/wavefunction_branching), for up to four branches. So the people most likely to act on this mostly wouldn't need to.

## 4. The narrow statement, and who asks

**Elementary, and KNOWN in substance.** Let $\delta$ be the largest difference between the state and its mixture for circuits of a given size.

* Some split of the branches into two packets has pair signal at least $\delta$. Proof: the mixture is the average over random signs, so some sign pattern differs from the state by at least $\delta$.
* If branches split two ways at a time, and every split has signal at most $\epsilon$, then $\delta\le\frac\epsilon2\times$ (depth of the tree). The loss is a logarithm, not $M/2$. I checked this on 4,000 random cases.

So the repaired definition asks for hard interference at **each split of a tree**, or between all packets, instead of between final pairs.

**What is left to prove.** "Assuming a standard hard function, there are states with $C_D=O(\log M)$ and every pair costing more than any polynomial at fixed $\epsilon$, yet reversal costs polynomially many gates." This is probably routine for cryptographers. It would show Definition 4 alone can't give irreversibility.

**What physicists would care about.** In thermalising matter, do pair signals add up, or do they cancel like random numbers? If they cancel, none of this matters in nature.

**Who asks**

* Riedel, section IV: "What quantum computing resources are needed to simulate (and potentially reverse) a purportedly irreversible process?"
* Riedel, section III: "little is known about how the branch structure behaves as the error is varied."
* Taylor and McCulloch's own footnote on tolerance, quoted above.

Nobody we found asks about pairs against packets.

## 5. What would change my mind

* **Up:** a thermalising model where all pairs stay hard but two packets become easy to interfere.
* **Up:** a published result that relies on Definition 4 with many branches and a fixed $\epsilon$. I found none.
* **Down:** Taylor's thesis already fixes $\epsilon$ against the number of branches, or states Eq. (53) with accuracy near one.
* **On Eq. (53):** a reading in which $C(\cdot,\cdot,\Delta)$ isn't Definition 1's overlap condition. I saw none.

## Searches, 29 December 2026

* **Citations.** OpenAlex: 19 works citing Taylor and McCulloch, 7 citing Riedel and 45 citing Aaronson, Atia and Susskind. I read all the titles and opened the likely ones. Semantic Scholar refused requests.
* **arXiv API**, about 35 queries, newest first where it mattered: branches, interference and swap complexity, collapsing hashes, commitments, subset states, pseudorandom mixtures, decoherent histories, recoherence, function inversion with advice. Also by author: Riedel, Ranard, von Keyserlingk, Weingarten, McCulloch, Hauru.
* **Web**, nine searches, including for a comment, a correction or the unpublished Riedel, Ranard, von Keyserlingk and Hauru work. Riedel's [blog post of January 2024](https://blog.jessriedel.com/2024/01/21/) credits discussions with them. I read its opening only, and it is about subspaces.
* **Zenodo** public search, five queries, one of which failed. The loose ones returned noise. **GitHub** public search, three queries. Nothing relevant beyond the repository above.
* **Not opened:** Taylor's thesis, *Non-Interfering structures in wavefunctions* ([10.14264/4293248](https://doi.org/10.14264/4293248), 2025), where the library blocked access. This is the likeliest place for a correction. Also the full text of Cao and Xue.
* An empty search is weak evidence, because exact phrases often return nothing on arXiv.
