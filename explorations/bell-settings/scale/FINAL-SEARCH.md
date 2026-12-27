# D106 · Priority check on the finished bounds

27 December 2026 · Independent AI-assisted search of the statements in
[BLIND](BLIND.md), [SCORE](SCORE.md) and [CONTROL](CONTROL.md). This supplements
the earlier searches on [phase errors](PRIOR-PHASE.md) and [control](PRIOR-CONTROL.md).
It is a literature comparison, separate from checking the proofs.

**We found no earlier example** in these searches of the comparison with **every
local strategy** for the noisy half-overlap experiment, or of the matching
decay order for its distance to that whole set. The entropy threshold, critical
square-root term, exponential rate and even the power of $n$ all have close
classical precedents. The choice of comparison law matters most when the
distance tends to zero.

## What the game already gives

* [Bankston](https://arxiv.org/pdf/2212.09933), Definition 15 and Corollary 2,
  gives the half-overlap game $Z_{n/2}$ and exponential classical decay.
  Definition 20 and Theorem 5 concern a different game with one hidden
  shared observable. [F01](../../../papers/foundations/foundations-01/conspiracy.tex),
  Corollaries 7–8 and “Bad pairs”, already bounds perfect agreement by
  $6\cdot 2^{-m}$ at exact half overlap and uses a union bound over fixed
  Pauli errors for the independent-extension game. A fixed shift is a
  permutation of Bob's answers. Credit that observation and the list test
  to the earlier argument.
* [Van Dam, Gill and Grünwald](https://arxiv.org/pdf/quant-ph/0307125),
  §IV, supply the statistical objective. [Grudka et al.](https://arxiv.org/pdf/1209.3745),
  Appendix C, Theorem 3 (C9), reduce a relative-entropy minimisation to
  symmetric competitors by averaging over relabellings. Here the common
  Pauli shift averages within a syndrome fibre. The local competitors
  still have to realise their syndromes by separate answers to the questions.
* [Bodor et al.](https://borowiecki.dev/pdf/2612.12092), Definitions 14–15
  and (7), study success probabilities in noisy line–point and line–line
  games. [Homa, Bodor and Bernád](https://arxiv.org/pdf/2509.18033),
  abstract and introduction, compare regions of state space exhibiting an
  advantage. [Zhao et al.](https://arxiv.org/pdf/2512.16654) and
  [Hart et al.](https://arxiv.org/pdf/2512.16886), abstracts, treat
  many-player stabiliser tests with single-site measurements.

The extra step in D106 is to identify the **full** likelihood ratio
$P/U=2^m q_M(z)$, where $U$ gives independent uniform answers. The average
of the shifted tests bounds $\mathbb E_L[P/U]$ by six for every local $L$.
Consequently $F-\log_2 6\le K\le F$, with $F=D(P\Vert U)$ and
$K=\min_L D(P\Vert L)$. An earlier result for a general family of
relabelled games proving this comparison would count as a match. An additive
constant alone gives no positive lower bound once $F$ becomes small.

## The closest quantitative matches

1. [Hayashi and Tan](https://arxiv.org/pdf/1504.02536), (24), (46), Theorems 1–3
   at (47), (55)–(56) and (72). With no side information, the divergence to
   uniform for a random map with pairwise collision probability at most
   $2^{-m}$ already has the positive-part rate and the critical coefficient
   $\sqrt{V/(2\pi)}$ in front of $\sqrt n$, for information variance $V$
   in squared bits. Their Theorem 2 also covers the exponent here. At
   $R=m/n=1/2$ it maximises
   $g(s)=-\log_2(p^{1+s}+(1-p)^{1+s})-s/2$ on $[0,1]$.
   The rate condition $R\ge\widehat R_1$ reads $1/2\ge a(q_2)$ in BLIND's
   notation. At an interior maximum the tilted probability
   $p^{1+s}/(p^{1+s}+(1-p)^{1+s})$ equals $q_*$, giving
   $g(s)=d_2(q_*\Vert p)$. The [2024 correction](https://doi.org/10.1109/TIT.2024.3355506)
   identifies issues with the converses for (49), (50) and (74) in its
   abstract. The KL statements used here are (47), (56) and (72).
2. [Yassaee](https://arxiv.org/pdf/1902.07956), Theorem 2 (9)–(10) and
   §V.A (95), gives the **same polynomial factor** for expected output KL
   with an independently sampled random codebook. Use a binary symmetric
   channel of crossover $p$, uniform input and code rate $1/2$ bit. Its
   information density in bits is $1+\log_2 P_E(E)$ per use. Thus (9)
   gives exactly $g$ above after conversion to bits, and the right side of
   (95) becomes SCORE's $B_m$. For an interior optimiser (10) gives
   $\Theta_p(n^{-1/2}2^{-ng(s)})$. At optimiser one that ensemble loses
   the $n^{-1/2}$ factor. Its independently drawn codewords do not describe
   the random commuting Pauli checks. Its endpoint conclusion cannot
   settle the Bell prefactor at $p_2$.
3. [Pathegama and Barg](https://arxiv.org/pdf/2405.04406), Lemma III.6,
   explain the syndrome and noisy linear-code correspondence by constancy
   within cosets. Their [earlier paper](https://arxiv.org/pdf/2308.11009),
   Remark 2 and Theorem 4.1, gives the Bernoulli smoothing capacity and a
   closely matching counterexample to an entropy-only rule. They mix a
   half-weight atom with a uniform source, whereas BLIND puts the uniform
   part on the other labels. Credit the counterexample mechanism to them.

The lower bound needed for $K$ tests the union of syndromes for phase
patterns of weight at most $\lfloor nq_*\rfloor-c$. Each retained pattern
has enough mass to beat its shifted local bound by a fixed factor.
This yields the matching order **after minimising over local models** for
$p_c<p<p_2$. The constants in the order estimate need not converge.
At $p_2$ only the exponential rate matches. We found no result settling
the remaining polynomial gap or the best-local rate above $p_2$.

## Scores and the alternative measurement

* [Zhang, Glancy and Knill](https://arxiv.org/pdf/1108.2468), (16)–(20),
  derive the optimal ratio using a closest local law. Their
  [simplified protocol](https://arxiv.org/pdf/1303.7464), (5) and the
  following paragraph, explicitly mixes standardised Bell functions with
  the constant one. SCORE's $(1+2^m q_M(z))/7$ gives weight $1/7$ to one
  and $6/7$ to the mixture of shifted tests normalised by the F01 bound.
  What needs the specific game is the guarantee within $\log_2 7$ bits of
  $K$ for any specified error law. This guarantee concerns expected log
  score. It need not resolve an exponentially small $K$.
* [Grünwald](https://arxiv.org/pdf/math/0406077), Example 2.19 (2.31),
  describes Laplace's Bernoulli mixture. Integrating $p^k(1-p)^{n-k}$
  over a uniform $p$ gives $1/((n+1)\binom nk)$, exactly the uniform
  choice of weight followed by a uniform string. The extra
  $\log_2(n+1)$ guarantee is the usual cost of this choice. No optimality
  of that cost is claimed.
* [Levkovich-Maslyuk](https://arxiv.org/pdf/0812.3736), (10), (16)–(18),
  gives the dephased Bell-pair CHSH maximum $2\sqrt{1+|r|^2}$, with
  $r=1-2p$ here up to a change of Bell basis. [Rao](https://homes.cs.washington.edu/~anuprao/pubs/parrep.pdf),
  Theorem 7, and [Araújo, Hirsch and Quintino](https://arxiv.org/pdf/2005.13418),
  pp. 7–9, already give the threshold argument for linear evidence at any
  fixed positive win gap. [Ambainis](https://pdfs.assets.alphaxiv.org/2608.16439v1.pdf),
  Theorem 1, and [Jain and Kundu](https://arxiv.org/pdf/2603.07930), Fact 5
  and Lemma 2, give the all-win and subset bounds behind the stronger
  number at $p=0.12$. The useful comparison here is with the vanishing
  half-overlap evidence on **the same state**.

## Finite programs and noisy layers

[King](https://arxiv.org/pdf/quant-ph/0204172), Theorems 1–3, gives the
depolarising capacity and minimum output entropy. [Beigi and Mehrabi](https://arxiv.org/pdf/2610.28902),
Theorem 2 (8), give the sharp fixed-input-entropy inequality that iterates
through arbitrary unitary layers. [Nelson, Rajakumar and Gullans](https://arxiv.org/pdf/2510.06346),
Lemma 3.1, treat entropy contraction on subsets. [Kundu and Lalonde](https://arxiv.org/pdf/2609.05122),
Theorems 4–5, bound noisy repeated-game win probabilities. Each is a
precedent for part of the comparison.

We found no earlier example combining the reversed measurement channel on
one arm and forward channel on the other with [D45 §2](../BOUNDS.md)
and [F03 (1), (S)](../../../papers/foundations/foundations-03/shared-settings.tex)
to bound Bell evidence under a finite program budget. The resulting
$\Omega_c(\sqrt{\epsilon\log(1/\epsilon)})$ fractional deficit balances
two necessary conditions. It assumes fixed readout, at most $cn$ program
bits per arm per layer, fixed width, and independent all-site depolarisation
with $\lambda=1-\epsilon$. It gives no matching construction or general
limit on fault-tolerant computation.

## Coverage and limits

We searched public web and arXiv title, abstract and indexed full-text
results, following references and looking for citations by title and
identifier to Bankston, Hayashi–Tan, Yassaee and Beigi–Mehrabi. Terms
included Pauli agreement, pseudo-telepathy, stabiliser games, twirling,
relative entropy of contextuality, Bell statistical strength, prediction
ratios, syndrome smoothing, intrinsic randomness, exact soft covering,
Bernoulli mixtures, CHSH under dephasing, noisy circuit depth and setting
cost. We checked indexed GitHub and Zenodo results and repeated recent
queries over the last four to five weeks. December papers inspected also
include [Barizien et al.](https://arxiv.org/pdf/2612.24527) and
[Zhang, Wang and Chen](https://arxiv.org/pdf/2612.26335), both Theorem 1,
on existence of finite-copy violation. We checked relevant passages,
including the correction abstract, without a comprehensive citation graph
or exhaustive code and deposit search. Unindexed work can change the assessment.
