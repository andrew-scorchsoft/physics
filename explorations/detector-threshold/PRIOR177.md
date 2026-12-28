# Can a larger overlap repay the cost of two readings?

D177 · Independent search before calculation · 28 December 2026 · [Plan](PLAN177.md) · [D167 review](FINAL167.md) · [Accessible points in D90](PRIOR90.md)

A simulator has a fixed number of scalar wave solves. Should it reuse a sprinkling for two labelled poses when distinguishing the [R375 profiles](COST134.md)? In the material checked we found no earlier example giving a finite advantage or a uniform exclusion for this pair at appreciable overlap with specified noise and placement tolerance. The information bounds and threshold methods below are **KNOWN**. The numerical size of the advantage for these poses needs a separate calculation.

**What would rule a design out?** If even the complete accessible point pattern cannot reach the target success, neither can the readings. A second check compares the shared and fresh laws at each profile after noise, as in [R403](NOISE167.md). A small change there limits the gain from sharing, even when fresh samples already distinguish the profiles. A large bound in either check leaves the design undecided.

## What the wave studies measure

* [Tsilioukas et al., Figs. 5–6](https://arxiv.org/pdf/2612.35925#page=9) examine link counts, propagation and phase error correlations, including a check using the operator on the exact wave. Following their [references 56–57](https://arxiv.org/pdf/2612.35925#page=15) leads to [Moradi, Yazdi and Zilhão, §3.3, (3.36)](https://arxiv.org/pdf/2407.03395#page=15), where an occupied point changes an interval count and shared and private volumes both enter, and [Dowker, Henson and Sorkin, §3.2](https://arxiv.org/pdf/1009.3058#page=9), where the signal is proportional to the number of direct links. A correlation at one intensity does not determine its change between two intensities.
* [Johnston, abstract](https://arxiv.org/pdf/0806.3083), [Nomaan X, Dowker and Surya, p. 17](https://arxiv.org/pdf/1701.07212#page=17) and [Hinrichsen and Kastrati, abstract](https://arxiv.org/pdf/2604.24812) treat propagators, including mean responses. Nomaan X et al. explicitly leave fluctuations open. [Aslanbeigi, Saravani and Sorkin](https://arxiv.org/pdf/1403.1622) study the family of discrete wave operators. The [CausalSetCurvature example](https://github.com/cdPfeiffer/CausalSetCurvature) applies the operator and its square, while [q5m](https://github.com/q5m-ai/causal-sets) describes a programme on the continuum limit of the action. The statistic here uses the full sampled inverse.
* [Zenodo 21894198, description](https://zenodo.org/records/21894198) uses information in the underlying sprinkling to bound curvature estimation and considers directional chain counts. [Bai, indexed description](https://zenodo.org/records/22810458) lists thinning, covariance, source–detector quadrature and reconstruction using counts. The latter record was marked embargoed. Neither description gives a margin for two ordinary noisy readings. I could not inspect the archived material or the [wave repository](https://github.com/stelios-tsilioukas/swerving_gravitons).

## Which diamonds can reveal the profile?

[Last and Penrose, Theorem 5.2](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf#page=51) gives independent restrictions to disjoint sets. Reveal the one pattern $E$ in the union $W$ of all endpoint windows, where the alternatives agree. For pose $i$, take the union $D_i(E)$ of open causal diamonds joining its sampled active sources to its sampled active receivers, excluding $W$. These sets are measurable. On each finite endpoint count the test for membership is a finite union of pairs of causal inequalities. Every chain and every point counted in its edge intervals lies between the corresponding endpoints by transitivity. Keep the whole pattern in $W$ when constructing either inverse, since a point in another window can also lie inside a contributing diamond.

For a fixed $x$ outside $W$, write $S_i$ for the part of the source support of pose $i$ in its past and $T_i$ for the receiver support in its future. At unit density put
$$
 u(A)=1-e^{-|A|},\qquad
 v(A,B)=1-e^{-|A|}-e^{-|B|}+e^{-|A\cup B|}.
$$
These are the one-hit and both-hit probabilities by inclusion–exclusion. Compare the Boolean coverage calculation in [Last and Penrose, Theorem 17.8](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf#page=195). All source regions precede all receiver regions. Consequently
$$
 P(x\in D_A\cup D_B)
 =u(S_A)u(T_A)+u(S_B)u(T_B)-v(S_A,S_B)v(T_A,T_B).
$$
The last product alone gives common reach. For disjoint sets $v(A,B)=u(A)u(B)$, while for coincident sets $v(A,A)=u(A)$. Simply multiplying four hit probabilities would fail once two windows overlap.

With $D=D_A\cup D_B$, [Leskelä, Theorems 4.1 and 5.3](https://arxiv.org/pdf/2404.00294#page=10) give the conditional likelihood and affinity. With $m$ independent **pairs** and equal priors, the [D90 bound](PRIOR90.md) becomes
$$
 P_{\rm correct}\le \frac{1+\sqrt{1-\exp(-mJ)}}2,\qquad
 J=\int(\sqrt{\lambda_{37}}-\sqrt{\lambda_{50}})^2 P(x\in D)\,dx .
$$
Indeed the affinity including $E$ is the average of the conditional exponential with exponent $-\tfrac12\int_D(\sqrt{\lambda_{37}}-\sqrt{\lambda_{50}})^2$. Jensen bounds this from below by $e^{-J/2}$. Affinities multiply, and Cauchy–Schwarz bounds total variation by the square root of one minus squared affinity. Compare against $2m$ fresh readings. This ceiling includes private points. Restricting to common reach alone would discard information.

[Last, Peccati and Yogeshwaran, Theorem 3.2](https://arxiv.org/pdf/2101.07180#page=13) link inspection probabilities to Poisson differences under decision tree hypotheses. [Last and Penrose, Theorem 20.3](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf#page=227) give the common-insertion covariance formula. [Last, Corollary 6.2](https://arxiv.org/pdf/1203.3181#page=17) explains why the laws of the private points must also vary in [the derivative](BOUND167.md). If endpoint patterns are shared, conditional covariance alone can miss the covariance of conditional means. [Polyanskiy and Wu, §2.3](https://arxiv.org/pdf/1405.3629#page=12) allow a coupling bound through additive noise. This requires controlling the change in actual weighted readings. The volume of the intersection gives no such amplitude estimate by itself.

## Choosing two thresholds

[Nguyen, Alpcan and Başar, §§II–III](https://skoge.folk.ntnu.no/prost/proceedings/cdc-2008/data/papers/1219.pdf) optimise decisions for dependent sensors using joint message probabilities. [Fahad and Fuhrmann](https://arxiv.org/pdf/2201.07915) allocate sensing time between individual and combined Poisson counts. [Xiao et al., §II](https://arxiv.org/pdf/2303.16455#page=2) assume Gaussian inputs. [Eamaz et al.](https://arxiv.org/pdf/2203.09460) vary thresholds, and [Dirksen, Maly and Rauhut](https://arxiv.org/pdf/2104.01280) study Gaussian signs and dithering. Gaussian read noise alone does not make the noiseless signal Gaussian.

A practical screen follows from [Pollard, Theorem 7](https://arxiv.org/pdf/1107.3797#page=6) and [Barnes, Han and Özgür, Lemmas 1–2](https://arxiv.org/pdf/1902.02890#page=3). At the homogeneous law let $U=\sum_{x\in D}h(x)-\int_D h$ with $h=g_{37}-g_{50}$. For noiseless sums $Y_i$, independent Gaussian errors of SD $\sigma>0$ and thresholds $b_i$, let $q_i=\Phi((Y_i-b_i)/\sigma)$. The joint exceedance derivative contrast is $c=E[Uq_Aq_B]$. Each marginal derivative vanishes by reversal, so the four cell derivatives are $c,-c,-c,c$ in binary order. The local information in the contrast is $c^2\sum_{j}1/p_j$ for positive baseline cell probabilities $p_j$. A threshold scan can therefore account for rare cells and integrate out read noise. The score uses hidden points for design only.

Freeze the design before testing it on independent groups at both actual profiles. For cell probabilities $p_{37,j},p_{50,j}$, the affinity of $m$ pairs is $(\sum_j\sqrt{p_{37,j}p_{50,j}})^m$. Each error of a likelihood test with the true probabilities is at most this quantity. Estimated probabilities need simultaneous error control, or evaluate a frozen rule directly on held-out draws. [Maurer and Pontil, Theorem 4](https://arxiv.org/pdf/0907.3740#page=2) applies to bounded independent, identically distributed group statistics, including noise-averaged cell probabilities. It does not directly apply to the unbounded score. Recheck reversal and the margin throughout the stated placement range. Pointwise intervals at a few locations cannot establish uniform tolerance.

**Coverage and limits.** I screened over twenty candidates via web and arXiv searches including full text, GitHub, Zenodo, December 2026 and recent-week queries, references and searches for papers citing the link and fluctuation studies. Terms included causal set propagation, interval overlap, finite sprinkling, two-hop connectivity, Poisson stopping sets, coverage, conditional information, distributed detection with dependent sensors, one-bit thresholds and covariance recovery. Recent indexing and archive access are incomplete. Repeat the search for the eventual quantitative claim.

**Open.** Does any specified larger overlap preserve enough signed contrast after attenuation to beat fresh samples at the same cost, throughout a stated interval of placement errors?
