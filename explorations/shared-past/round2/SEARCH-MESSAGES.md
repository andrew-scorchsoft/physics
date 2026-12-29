# What does a certain test cost by messages alone? Literature search for D262

29 December 2026 · Claude, search only, nothing derived · about [MESSAGES.md](../MESSAGES.md), open item 1 · no specialist has checked it.

**The question.** Two holders and a source share $\sum_i z_i|i\rangle|i\rangle|i\rangle$ on $M$ slots, with $z$ all ones or a balanced sign. They may only act locally and send messages (LOCC). They must tell the two apart for certain, yet each must still return its own label with worst-case error at most $\delta$, whether or not the labels agree. Known here: LOCC reaches about $0.77/\sqrt M$, separable measurements reach at most $2.24/M$, and a joint measurement needs $1.17/M$.

"Opened" means I downloaded the text and read the part quoted. "Abstract" means only that.

## Short answers

* **(a) Is the exponent already known?** We found no earlier example, under this or any other name. Nobody we opened asks for the label back with a worst-case error on unequal labels.
* **(b) Best route to a lower bound:** a *price function that cannot improve at any single step of the message tree*. This is the "local concavity" method of information complexity. Best route to a better protocol: the matching **buzzers** protocol, meaning many tiny alternating tests instead of one large one.
* **(c) Would anyone care?** Some specialists in LOCC against separable measurements, mainly for the method. No published paper that we found asks this exact question. Two ask closely related ones, quoted below.

## The closest work, opened

| Source | What it says | What it leaves |
|---|---|---|
| [Lim, Hhan and Kwon, 2308.16032v3](https://arxiv.org/abs/2308.16032), Theorem 1 | For **separable** operations, guess × fidelity is at most $d_Ad_B\max_z p_z\xi_z^4$ | Scores the whole state, not the label. A bound for separable operations can't split them from LOCC |
| [Lim, 2610.04288v1](https://arxiv.org/abs/2610.04288), Theorem 1, 3 October 2026 | Any $k$ orthogonal maximally entangled states can be told apart in two messages if $d\ge Ck^4[\log(2k)]^\nu$. One-way LOCC can fail at $k=4$ for every $d\ge4$ | A polynomial gap, but between one-way and two-way LOCC. No damage is counted. Two states are always easy |
| [Hayashi and Owari, 1409.3897v4](https://arxiv.org/abs/1409.3897), Theorem 4 | Testing a **flat** entangled state against white noise: one-way, two-way and separable are exactly equal | A warning: for the nearest standard test of a flat state there is no gap at all |
| [Li, 2608.06308v2](https://arxiv.org/abs/2608.06308), Theorem 1.1 | The best data-hiding ratio is $\min\{n,m\}$ for separable **and** for LOCC | Worst-case hiding doesn't separate the two classes either |
| [Childs, Leung, Mančinska and Ozols, 1206.5822](https://arxiv.org/abs/1206.5822), Theorem 2, Corollary 1, Lemma 9 | LOCC error is at least $\frac{2}{27}\eta^2/n^5$ for $n$ states. For the domino states, which a separable measurement identifies perfectly, at least $1.9\times10^{-8}$. For orthonormal product states $\eta\le2$ | A real LOCC bound, but it weakens as the problem grows |
| [Chitambar, Cui and Lo, 1106.1208v2](https://arxiv.org/abs/1106.1208), Figure 4 | Separable beats LOCC by up to about 37% in distilling pairs from W-type states | The gap is found with quantities that LOCC can't raise but separable operations can. That is the style of proof we need |

**This limits what we could claim.** The domino states already have separable error 0 and LOCC error above 0, so an unbounded *ratio* is old. Proving $M^{-1/2}$ would give a gap with a known growth law in a simple flat family. In absolute terms both costs still go to zero.

## (b) Which tool fits

### For a lower bound

**First choice: a price function checked one message at a time.**

* [Filmus, Hatami, Li and You, 1703.07833](https://arxiv.org/abs/1703.07833), Theorem 3 (credited to Braverman, Garg, Pankratov and Weinstein) and Theorem 5. If a function has the right end values, and no single message can beat it, it bounds every protocol of any length.
* **Why it fits.** It uses the order of messages, which separable measurements don't have. It also has no factor that worsens with the number of rounds. MESSAGES already computes the same kind of object, a separately concave envelope, for one pair of slots. The task is to extend it to a whole block, with equal and unequal labels both priced.
* **A trap they found.** Checking only very small steps is not enough unless the step size is controlled near the boundary. They show that the original proof had this gap.
* **It has probably been used for LOCC against separable already.** [Zenodo 25634525](https://zenodo.org/records/25634525), 13 December 2026 (abstract, not peer reviewed), reports a "separately submodular certificate" that "cannot decrease along an LOCC tree". Its gap has no numerical size. Read the full text before claiming the method.

| Other tool | Verdict |
|---|---|
| Stop halfway and charge the damage. [Kleinmann, Kampermann and Bruß, 1105.5132](https://arxiv.org/abs/1105.5132), Proposition 1. [Chitambar and Hsieh, 1311.1536](https://arxiv.org/abs/1311.1536), Theorem 1 | Good for a yes or no. Chitambar and Hsieh say it has "no additional condition that relates the individual" outcomes. MESSAGES already records one version failing here |
| Continuous paths of product operators. [Cohen, 1912.02330](https://arxiv.org/abs/1912.02330), Theorem 1. For instruments, [2310.05362](https://arxiv.org/abs/2310.05362), Theorem 3 | Uses order, and covers instruments. States only what must hold when error vanishes, so it needs a version with error. His error bound ([2207.03573](https://arxiv.org/abs/2207.03573), Theorem 1) is "extremely challenging" to compute |
| Rectangle and cut-and-paste arguments | Can't work alone. Every product effect obeys $p(k,k)\,p(l,l)=p(k,l)\,p(l,k)$ on fixed labels, so separable measurements obey it too (our remark, elementary) |
| Quantum information potential. [Yao and Zhou, 2609.39328v2](https://arxiv.org/abs/2609.39328), Theorem 1.1 | Tight $\Omega(1/r)$ for AND in $r$ messages. A good second choice for a **fixed number of rounds**. The bound fades as $r$ grows |
| Trees against partitions. [Kothari, 1512.01210](https://arxiv.org/abs/1512.01210) (abstract) | The classical cousin: a protocol tree can cost almost the square of $\log$ of the best rectangle partition. It counts bits sent, not damage. An analogy only |

### For a better protocol

**Buzzers.** In the best protocol for AND, each player with a 0 waits a random time and then buzzes (Filmus et al., section 5 and Theorem 6). It exists only as a limit of ever finer rounds. [Braverman's ICM 2014 survey](https://mbraverm.princeton.edu/files/ICM-2014-Braverman.pdf) states that stopping after $r$ rounds costs an extra $\Theta(1/r^2)$. Protocol 1 in MESSAGES has the same shape: tilt a little, compare, and damage only on a yes.

* Hashing in more rounds, as in [Sağlam and Tardos, 1304.1217](https://arxiv.org/abs/1304.1217), Theorem 1, saves bits. For us, hashing alone just picks a smaller block. The tilts have to be mixed in with it.
* Search numerically at $M=4,6,8$. [Leung, Winter and Yu, 1904.10985](https://arxiv.org/abs/1904.10985), Theorem 7, shows that $d^2$ outcomes per step are enough for state discrimination. Their Theorem 4 covers instruments. Check that it carries over to our worst-case audit.
* The [referee's report](REVIEW3.md) found that extra messages help little on random pairs at $M=4$ (0.259 with two, 0.274 with four). So a change of exponent, if there is one, probably needs larger blocks.

## (c) Who would use an answer

**The community** is quantum information theorists who study LOCC, separable measurements and nonlocality without entanglement. Quoted questions near ours:

* Childs et al. 2012, section 7: the gaps their method shows "are rather small". "A major open question raised by our work is the following: does there exist a sequence … of sets of orthonormal product states such that" the LOCC error tends to 1? **Ours doesn't answer this.** Our states are entangled, and our error falls with $M$. We found no paper that settles it.
* [Childs et al. 2013, 1306.5992](https://arxiv.org/abs/1306.5992), section 5: "is it possible that the optimal protocol for some task is intrinsically continuous-time?" **A buzzer-type optimum here would speak to this directly.**
* Chitambar, Cui and Lo: "We conjecture that much larger gaps between SEP and LOCC exist than the ones shown in this article." That is about distillation.

People who measure parities across separate modules are a weaker audience. [Chu and Jiang, 2609.39705v3](https://arxiv.org/abs/2609.39705) want the state back, so one shared pair is the relevant price, not $\delta$.

**Frank view.** This is worth a short, bounded attempt. A better protocol would be a small result. A matching lower bound, with a method others could reuse, would be a meaningful step in a narrow field. Neither is a breakthrough.

**Suggested kill test.** Compute the price function for one block at $M=4,6,8$, with equal and unequal labels both charged. If the best cost keeps improving with rounds and falls faster than $M^{-1/2}$, look for the protocol. If it settles on the square root, guess the function and prove it.

## Names checked with nothing closer

* **Gentle or non-destructive tests, verification that keeps the state:** the papers in [FINAL-SEARCH.md](../FINAL-SEARCH.md) are still the closest.
* **Quantum money and Hidden Matching:** [Gavinsky, 1109.0372](https://arxiv.org/abs/1109.0372) (abstract and theorem list) verifies coins by classical messages. It is about forgery, not about two holders' labels.
* **Boolean hidden hypermatching and Zarankiewicz:** titles only. They were about streaming, bits sent and graph counting.
* **Rounds of LOCC:** [Liu, George and Chitambar, 2204.00781](https://arxiv.org/abs/2204.00781) treat distillation. [Cohen, 1409.4807](https://arxiv.org/abs/1409.4807) shows that infinite-round measurements are dense in LOCC.
* **Zenodo, abstracts only, not peer reviewed:** [24677687](https://zenodo.org/records/24677687) (a strict LOCC–separable gap for four two-qubit states), [25434370](https://zenodo.org/records/25434370) (a separable channel that LOCC can't match, using a bound on "an interactive classical transcript"), [25671648](https://zenodo.org/records/25671648) (deciding exact infinite-round LOCC is extremely hard). The second is worth reading before a proof attempt.

## How it was searched

All on 29 December 2026.

* **arXiv:** about 90 title and abstract queries. Also the newest entries, to 28 December, for LOCC, local operations, non-destructive tests, separable measurements and operations, communication complexity, information complexity, which-path and local discrimination.
* **Web:** ten searches in plain and technical words.
* **Citations:** Semantic Scholar for 1206.5822, 1306.5992, 1106.1208, 2207.03573 and 2308.16032. OpenAlex, four searches from 2024 on.
* **Zenodo:** nine public searches and the records above. **GitHub:** three repository searches.

**Gaps.** The ECCC site was down, so I didn't open Braverman, Garg, Pankratov and Weinstein (TR12-171) or Braverman's paper on interactive information (TR11-123). What I say about them comes from Filmus et al. and the ICM survey. Citations of Cohen's 1912.02330 couldn't be fetched. No Zenodo PDF was opened. arXiv's search missed several papers I knew existed, so an empty result there is weak evidence.

**Safe wording:** "We found no earlier example of this trade-off between a certain message-only test and the readability of the labels (searched 29 December 2026)."
