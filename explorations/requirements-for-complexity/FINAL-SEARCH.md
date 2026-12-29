# How much of the decoding bound was already known?

29 December 2026 · OpenAI Codex · D212. I searched for the claims in [BOUND.md](BOUND.md) and the final section of [BLIND.md](BLIND.md), then for the proposed trade-off between total support and distinct storage. This is a literature check. It does not certify any proof.

**KNOWN** for independent binary symmetric noise, no clean advice and one message, the order $k\ln k$ of the minimum sum of decoding neighbourhood sizes and the associated depth obstruction. A preprint submitted a week ago gives these consequences. The price of disjoint blocks was already known in another model. The sharp constants are the interesting part.

**We found no earlier example** giving the optimal sum of arbitrary overlapping binary supports through the $k\ln\ln k$ term, or the proposed lower bound on total support plus distinct storage. We also found no match for the joint extension to protected information, a sublinear allowance of wrong answers over many epochs and a conditional noise floor. These statements concern the specific guarantees and costs below. Indexing, especially of recent preprints, is incomplete.

## The closest block converse

[Briët, Buhrman, Castro-Silva and Neumann, full paper, §2.1, Theorem 2.1 and §7](https://homepages.cwi.nl/~jop/qccodes.pdf) take a uniform binary message, arbitrary encoder, independent binary symmetric channel (BSC) and simultaneous recovery. At bounded depth even with unbounded parity gates, success vanishes. They conjectured exponential decay. [Lu, He and Tang, 22 December 2026](https://arxiv.org/abs/2612.37062) settle that conjecture. Their [full text](https://arxiv.org/pdf/2612.37062) is the essential comparison.

* Theorems 1 and 3 bound block success by coordinate degrees and joint polynomial degrees. Write $q$ for binary crossover, $s=q/(1-q)$ and $C=\ln(1/s)$. A Boolean function of $d_i$ inputs has degree at most $d_i$. Applying Theorem 1 and convexity of $x\mapsto\ln(1+s^x)$ gives, with $L=\sum_i d_i$,
  $$
  P_{\rm succ}\le\prod_i(1+s^{d_i})^{-1}\le (1+s^{L/k})^{-k}.
  $$
  Thus even fixed success 0.9 requires $L/k\ge(\ln k-O(1))/C$. At $q=0.1$ this gives about $0.455\ln k$ per output. The leading coefficient in the present work is $1/A\simeq1.958$, where $A=-\ln(2\sqrt{q(1-q)})$. The gap is strict for every fixed $0<q<1/2$. Degree and support measure different properties. A parity can have degree one and use every input.
* Corollaries 7 and 8 cover exponential decay and lists of maps. For fixed supports one can also try all $2^b$ advice values and all output corrections of weight at most $f$, multiplying the product bound by at most $2^b\sum_{j\le f}\binom{k}{j}$. This loses the desired threshold for linear $b$. Proposition 9 treats full-support memoryless channels. Erasure flags give zero transition probabilities, and the conditional laws in BOUND.md can have dependent coordinates.
* Theorem 10 attains logarithmic neighbourhoods by using separate short blocks at every fixed positive rate below capacity. Corollary 11 gives $\log_2\ln k+O(1)$ AND depth with free XOR. Proposition 12 counts pairs of AND gates and reachable outputs. The present cost counts pairs of noisy input cells and outputs. Their model allows large support at very low nonlinear depth.
* Their degree bound also applies to a binary decision tree of worst-case depth $d$, since expanding each successful leaf as a product of at most $d$ literals gives degree at most $d$. Thus the **order** of the worst-case adaptive query lower bound already follows for the ordinary BSC without advice. A tree can use many more distinct inputs across all branches. Neither an exact coefficient for adaptive paths nor an expected probe cost follows from this observation.

### Does the stronger joint-degree estimate already give the storage trade-off?

Here is a test of Theorem 3, equation (5), on the decoder as given. Put $d=\lceil\ln k/A\rceil$, $a=\lfloor c\ln k\rfloor$. In each group of $a$ outputs take $d-1$ common input bits and one private bit per output. Output the AND of all its $d$ bits. Groups have disjoint inputs. A product of $j>0$ outputs from a group has exact reduced degree $d-1+j$. These degrees are monotone, so they already give the smallest admissible joint costs in (4). For full groups their generating function is

$$
 Z=\big[1+s^{d-1}((1+s)^a-1)\big]^{k/a}.
$$

A final shorter group adds at most one more factor of the same size. For any small fixed $c>0$ with $c\ln(1+s)<C/A-1$, $Z\to1$. The upper bound $1/Z$ therefore tends to one despite $L=kd$ and only $O(k)$ distinct inputs. These deliberately poor decoders test the strength of the inequality alone. They do not achieve reliable decoding. Further constraints on successful decoders would be needed.

## Where the factor two already occurs

For one message, no advice and no tolerated mistakes write $H=k\ln k/A$ and let $m$ count distinct noisy cells. The proposed inequality $L+m\ge(2-o(1))H$ would force nearly $H$ distinct cells when $L\sim H$, and $L\ge(2-o(1))H$ whenever $m=O(k)$. There is an important classical precedent for the second number.

[Merhav, pp. 3–4, equations (1)–(5)](https://arxiv.org/pdf/1406.7092) recalls the zero-rate reliability formula for memoryless channels whose zero-error capacity vanishes. For both the BSC and binary erasure channel the Bhattacharyya distance between the two input laws is $A$. Maximising $2t(1-t)A$ gives $A/2$ as the rate goes down to zero through fixed positive rates. Binary testing of two antipodal codewords instead gives exponent $A$. This distinction explains why independent almost-zero-rate blocks can approach the coefficient two, while repetition achieves one for a single bit.

In detail, choose a fixed small positive rate with achievable exponent $E$ arbitrarily close to $A/2$ from below. Use independent blocks of length just above $\ln k/E$ and a union bound. This gives $m=O(k)$ and $L/H$ arbitrarily close to two from above. One may expurgate the worst half of each codebook to convert average to maximal error with negligible rate loss. The rate can depend on the desired slack. This argument does not establish equality at a prescribed positive rate. The implication for arbitrary overlapping supports is the part worth checking independently. Classical reliability optimises a whole block of a given length and gives no partition of an overlapping decoder into such blocks.

## Other close comparisons

| Source inspected | What it controls |
| --- | --- |
| [Grover and Sahai, Theorem 5, Eq. (34), p. 18](https://users.ece.cmu.edu/~pgrover/papers/ComplexityITPaper.pdf#page=18) | A lower bound on average bit error in terms of rate and average neighbourhood size fixed in advance. Success 0.9 on the whole word only guarantees mean bit error at most 0.1. It need not force $O(1/k)$ bit error. Their estimate alone cannot make the required conversion. |
| [Tanabe, Supplementary Note 2, (S7)–(S8)](https://borowiecki.dev/pdf/2611.35518#page=23) | Simultaneous success under a conditional error floor, including Gibbs noise, for disjoint one-bit decoders. The paragraph following the bound explicitly limits its scope. See [earlier check](STORAGE-SOURCES.md). |
| [Mazumdar, Chandar and Wornell, §IV and Theorem 8](https://arxiv.org/pdf/1305.3224) | Logarithmic blocks and a BSC block-error converse on how many encoded bits can change when one message bit changes. This is a cost of writing. Lu et al. cite the construction. |
| [Ly, Soljanin and Whiting, Theorems 1–2 and Remark 2](https://arxiv.org/pdf/2601.08765) | Sufficient availability for majority logic with disjoint repair groups per target. The resulting block bound is an achievability guarantee for that architecture. |
| [Error-Correcting Data Structures, Definitions 2–3](https://arxiv.org/pdf/0802.1471) and [Local Decoding in Distributed Compression, p. 3 and footnote 2](https://arxiv.org/pdf/2204.07518) | The former bounds probes per request against corruptions within a Hamming radius. The latter distinguishes adaptive paths from fixed sets for compressed correlated sources. Neither success test asks all outputs to survive the same noisy readout. |

## Search and judgement

I checked indexed web results and arXiv full-text search under noisy decoding, shallow circuits with parity, locality of decoding functions, neighbourhood size, block success, approximate recovery, source compression, read amplification, noisy storage, local query complexity, adaptive probes, update efficiency, zero-rate exponents and positive-rate locality. I followed the conjecture forward from Briët et al. and references back from Lu et al., checked their title and identifier for later work, and ran recent-week searches and separate indexed GitHub and Zenodo checks. The latter surfaced implementations and decoder analyses. I found no direct match. The earlier [general screen](PRIOR.md) and [storage screen](STORAGE-SOURCES.md) cover more distant candidates. This was a targeted search, with no exhaustive citation database or repository crawl.

**Worth writing as a coding-theory paper if the sharper proofs survive review.** Decoder designers deciding between repetition and shared storage could use a sharp distinction between minimum support and minimum space. Lead with the storage trade-off if independently verified, then the sharp support cost. Credit the known order, the depth antecedent and the classical zero-rate exponent. No inference to a spacetime dimension, heat cost or a special role for observers follows. The remaining design question is the best coefficient at a *specified* positive storage rate, including whether overlap can beat separate short codes at that rate.
