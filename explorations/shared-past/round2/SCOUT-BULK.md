# Is a joint-only influence the same thing as a meeting point in the bulk?

29 December 2026 · Claude, scout for line 3 of [round two](../ROUND2.md) · [Toy check](scout_bulk.py), two seconds. Nothing here has been refereed, and no specialist has checked it.

**Verdict.** **Dead as asked.** Joint-only influences don't mark meeting points. In holography they mark a connected wedge, which is already published. Our price for keeping records needs at most about $n$ shared entangled pairs for an $n$-qubit label, and bounds of that size add nothing to the connected wedge theorem. The converse of that theorem gets no help from us. **One small thing is alive, and it answers a different question:** in a random toy, seeing a joint-only influence through messages needs shared entanglement of about $S_{AB}-\max(S_A,S_B)$. It is worth one short calculation, not a programme.

## 1. What the papers say

I opened every paper in this section and read the parts quoted, not each paper in full.

**The theorem and its converse.** [May, Penington and Sorce](https://arxiv.org/abs/1912.05649) prove that bulk-only 2-to-2 scattering needs a connected entanglement wedge between the two decision regions $V_1,V_2$, so their mutual information is of order $1/G_N$. On the converse they write that "the entanglement wedge can be connected even when no bulk scattering region exists", and give a counterexample. Take a vacuum set-up right at the transition, then add matter. The delay removes the meeting region, and the wedge stays on the edge of connecting.

**What is known about the converse now.**

| Source | Result |
|---|---|
| [Caminiti, Lima and Myers](https://arxiv.org/abs/2509.03597) | The 2-to-2 converse **holds in pure AdS3**. Matter can break it. For $n>2$ it fails even in the vacuum |
| [Caminiti and others](https://arxiv.org/abs/2404.15400) | In some geometries scattering is controlled by comparing two surfaces, one of them possibly non-minimal |
| [Leutheusser and Liu](https://arxiv.org/abs/2411.04183) | Replace the meeting region $S$ by $S_E=E[V_1V_2]\cap E[W_1W_2]$. A connected wedge means the algebra of $V_1V_2$ is **bigger** than what $V_1$ and $V_2$ generate separately |
| [Lima, Pasterski and Waddell](https://arxiv.org/abs/2509.26264) | Prove one direction of that and find counterexamples to the other. A modified region gives an "if and only if" |
| [Zhao](https://arxiv.org/abs/2509.23119) | A geometric proof of a slightly modified version |
| [Arayath and Pasterski](https://arxiv.org/abs/2604.22612) | New upper and lower bounds on the mutual information from entropies of bulk regions |

The open question, in the words of Lima, Pasterski and Waddell: "it remains an interesting open question whether one can formulate criteria which are sufficient for ensuring bulk scattering and which make reference exclusively to the entanglement structure of the CFT state."

**Nonlocal computation.** [May's book-length review](https://arxiv.org/abs/2605.02840) gives three facts that decide most of this.
* Every channel can be done without meeting, given enough entanglement (Chapter 5).
* "Any linear or sub-linear lower bound on NLQC can be enforced in the bulk by the CEB", the covariant entropy bound (Section 12.3). Only a bound that grows faster than linearly would say something new about gravity.
* "Coherent function evaluation" (eq. 4.3.1) computes $f(x,y)$ while keeping both inputs coherent. That is already "learn the joint fact and keep the records".

General entropic lower bounds exist too: [Cleve and May](https://arxiv.org/abs/2602.00255), controllable correlation, and [Hasegawa and May](https://arxiv.org/abs/2611.23378), which shows that bound is non-zero exactly when a unitary needs entanglement. Exact protocols can fail to exist at all: [Folkertsma and others](https://arxiv.org/abs/2609.40228).

**What a connected wedge can be used for.** [Mori and Yoshida](https://arxiv.org/abs/2411.03426) argue that it need not contain entanglement that one-shot, one-way messages can distil. They propose $S_A-E_W$ as the leading amount, with $E_W$ the wedge cross-section between $A$ and the purifying region. Two-way messages they leave open. They add that the known scattering protocols "generally fail without access to clean EPR pairs".

## 2. Claim one: the equivalence

> A setting that is invisible to $V_1$ and to $V_2$, visible to both together, and detectable by them without meeting and with lasting records, exists if and only if there is a bulk meeting point.

**FALSE as a statement about tasks.** Two regions with enough usable shared entanglement and one exchange of messages can carry out any such test to any accuracy, with no geometry at all. Success can only point to a meeting point if the task costs more entanglement than the regions have. Ours is cheap (claim two), so it is a poor detector.

**The half that survives is KNOWN.** "Visible to $V_1V_2$, to neither alone" is an operator in the joint algebra that the separate algebras lack. That is Leutheusser and Liu's superadditivity, which goes with a connected wedge. Their counterexample geometry has such influences and no meeting region.

**The correlation term in [ORDER.md](../ORDER.md) doesn't help.** It says the records must share at least one bit given the setting. That concerns the message, not the entanglement available to process it. It is one bit, against the order $1/G_N$ already known.

## 3. Claim two: the record price as an entropic lower bound

> Finding a locked joint-only influence with certainty, while each record misreads at most a fraction $\delta$ of the time, needs $E(\delta)$ ebits, and this bounds the mutual information a meeting point requires.

**First half: true, but mostly ours already.** [Round one](../TRADEOFF-BLIND.md), Q4, has $K\ge(1-2\delta)^2/\delta$ for a shared state of Schmidt rank $K$, and a protocol using blocks of $K$ slots. At $G=1$ there is a slightly sharper form.

$$\delta\ \ge\ \frac1{K+1}$$

*Short argument, PROVED for perfect rows, a flat packet, independent secret shifts, and S joining by messages only. Not refereed.* Split a branch by how far each row is moved from its correct label. This gives a matrix $a_{ss'}$ of rank at most $K$. The branch must vanish for one setting, so $|a_{00}|\le|\sum_{s\ne0}\pm a_{ss}|\le\sqrt K\,\|N\|$, where $N$ is the part with both rows wrong. If the total weight is 1, the two error rates add up to $1-|a_{00}|^2+\|N\|^2\ge 2/(K+1)$. At $K=1$ this is one half, which matches the locked theorem at $G=1$. NUMERICAL: a direct search over such matrices gives best errors 0.499, 0.395, 0.316 and 0.249 for $K=1$ to 4, against bounds of 0.500, 0.333, 0.250 and 0.200. The 0.499 comes from a soft penalty in the search.

So the entanglement needed is $\log_2(1/\delta)$ up to a constant. It depends on how gently you want to test, not on the number of alternatives. A close relative is known. [Aharonov and others](https://arxiv.org/abs/1410.0951), Theorem 1, test a maximally entangled state of any dimension with $(2+o(1))\log_2(1/\varepsilon)$ qubits sent.

**Second half: dead.** With $M=2^n$ alternatives, the best possible $\delta$ is about $1.17/M$, so the lower bound never passes about $n$ ebits. That is what it costs to route $n$ qubits, so it is linear, and May's remark applies: the area bound on the region enforces it already. Repeating the test on many copies only gives the $1/G_N$ of the original theorem again, much as the published task does.

Two gaps. Our block protocol uses several rounds, while scattering allows one, and I did not find the one-round cost at $\delta\sim2^{-n}$. A bound growing faster than $n$ there would matter, but it would be a bound on coherent *equality testing* (are two hidden strings equal?), an existing kind of problem in that field. Nothing from round one bears on it. Also, the bound is on Schmidt rank, not entropy.

## 4. What is left: the inside of a connected wedge can be hidden from messages

Claim one assumed the regions can use their correlation. In a random toy they often can't.

**Toy.** $A$ and $B$ have dimension $d$ each. A bit $x$ picks one of two orthogonal random states of rank $s$ on $AB$, with $2s\le d^2$. This imitates a random tensor with $S_A=S_B=\log_2 d$ and $S_{AB}=\log_2 s$. The bit is fully visible jointly, and nearly invisible to $A$ or $B$ when $s$ and $d$ are large.

**CONJECTURE for holography; the toy version has a standard short argument.** *To find $x$ with a fixed gap by any number of messages, $A$ and $B$ need shared Schmidt rank $r$ with*
$$\log_2 r\ \ge\ S_{AB}-\max(S_A,S_B)-O(\log\log d).$$
*Argument.* With such help, each outcome is a sum of projectors on vectors of Schmidt rank at most $r$. For one such vector, a random rank-$s$ projector has its mean value $s/d^2$ to relative error $\varepsilon$, except with probability $e^{-c\varepsilon^2s}$. There are about $(d/\varepsilon)^{O(rd)}$ vectors to check. So once $s\ge C\,rd\log d/\varepsilon^2$, every outcome is within $\varepsilon$ of blind, and the gap is at most $\varepsilon$.

NUMERICAL. In the simplest one-way protocol, $B$ measures at random and $A$ does the best test. The gap depends only on $s/(dr)$.

| $s/(dr)$ | 0.25 | 0.5 | 1 | 2 | 4 | 8 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Gap by messages, $r$ from 1 to 12, $d$ from 8 to 24 | 0.89 to 0.91 | 0.75 | 0.56 to 0.58 | 0.41 | 0.30 to 0.31 | 0.22 | 0.17 |
| Gap if they meet | 1 | 1 | 1 | 1 | 1 | 1 | 1 |

This shows the protocol meets the bound's scaling. It doesn't test the bound itself. My search for the best rank-$r$ vectors was too small to show hiding. It gave limits on the gap between 0.7 and 1 or more, which rule out nothing much. The bound rests on the argument.

**A warning about toys.** In a stabiliser code, such as the pentagon codes, a logical Pauli is a product of a Pauli on $A$ and one on $B$. Two local readings and one message find it with gap 1, however large $s$ is. In 39 of 40 random codes the bit was hidden from each side alone, and all are read this way. Stabiliser toys therefore get this question wrong.

**What is known.** This is data hiding with random states, close to [Hayden, Leung, Shor and Winter](https://arxiv.org/abs/quant-ph/0307104), Lemma III.2 and Theorem III.3. The amount is the usual cost of handing $B$'s share to $A$. The nearest neighbour is one day old: a [Zenodo record of 28 December 2026](https://zenodo.org/records/25701597) says one-way messages on one copy of a random three-party state give no key and no entanglement once $c\ge Kd\sqrt{\ln d}$, almost the same threshold. I read its abstract only. I found no earlier statement that the inside of a connected wedge is hidden from messages, or of this amount of entanglement, in the searches below. It is a corollary, not a discovery.

**What it says about our question.** For equal regions it points away from the original idea. In pure AdS3 a meeting point appears exactly when the wedge connects. Mori and Yoshida's proposal says that just past that point one-way messages get nothing at leading order. If both carry over, there is a window where a **meeting point exists and one-way messages find nothing at leading order**.

**Who would care.** People working on what holographic entanglement can be used for, and those who use stabiliser codes as models of the bulk. It feeds one question: which bulk events can observers holding separate boundary regions ever establish?

**First decisive calculation.** Vacuum AdS3, two equal intervals, a random tensor network with fixed areas. For a bulk point $p$ inside the connected wedge but outside both separate wedges, find the least cut $E(p)$ giving the entanglement needed to read $p$ by messages. Then ask whether the scattering region lies in the part with $E(p)>0$.
* **Kill it if** $E(p)$ diverges at the cut-off (then it says nothing about $p$), or if it just restates $S_A-E_W$, or if [bulk teleportation by measurement](https://arxiv.org/abs/2209.12903) already draws the same region.
* **Keep it if** $E(p)$ is finite, varies with $p$, and is positive over the scattering region.

Read the Zenodo paper in full first.

## Failures kept

| Idea | Outcome |
|---|---|
| Joint-only influence, found without meeting, means a bulk meeting point | FALSE |
| Joint-only influence means a connected wedge | KNOWN, Leutheusser and Liu |
| The record price gives a new necessary condition for a meeting point | FALSE. It is at most linear in the size of the label |
| The one-bit correlation term gives a condition | FALSE. It constrains the message, not the resource |
| The price of a lasting record grows with the number of alternatives at fixed error | FALSE. About $\log_2(1/\delta)$ ebits do |
| Stabiliser toys can decide what messages reveal about the bulk | FALSE. They always say yes for a logical Pauli |

## Searches, 29 December 2026

* **Web:** converse of the connected wedge theorem; sufficient conditions and non-minimal surfaces; nonlocal computation lower bounds and f-routing in 2026; nondemolition and instantaneous nonlocal measurement; connected wedge and distillable entanglement; data hiding with entanglement wedges, random tensor networks and state merging; bulk teleportation by measurement; entanglement cost of breaking data hiding; tests of maximally entangled states.
* **arXiv listings by date:** "connected wedge"; LOCC with holographic or entanglement wedge. Two further listing queries, on data hiding, returned nothing at all, which may be a fault in the query.
* **Zenodo:** "connected wedge" holographic; data hiding with holographic terms (none); random tripartite states; nonlocal quantum computation.
* **Skimmed, not relied on:** [2512.07963](https://arxiv.org/abs/2512.07963), [2210.13500](https://arxiv.org/abs/2210.13500), [2204.00908](https://arxiv.org/abs/2204.00908), [2105.08094](https://arxiv.org/abs/2105.08094), [2512.06815](https://arxiv.org/abs/2512.06815), [2502.04437](https://arxiv.org/abs/2502.04437), [2612.13158](https://arxiv.org/abs/2612.13158), [2402.18446](https://arxiv.org/abs/2402.18446), [2606.30853](https://arxiv.org/abs/2606.30853).
* **Not done:** GitHub, and papers citing Mori and Yoshida. Do both before anyone calls section 4 new.
