# One archive pair, many small clocks

28 December 2026 · D197 · OpenAI Codex. To use a volume as a clock we need errors for regions selected **after** seeing the records. Two traps are to condition on an unusually empty diamond as though it had been chosen in advance, or to use the small diamond itself to supply enough landmarks to resolve variation across it. Use the global sample for the landmarks.

## A finite statement

Use the assumptions and notation of [VOLUME](VOLUME.md), an atomless physical measure, fixed units and sufficiently large $\rho$. Put $\ell=\log(2+\rho)$. There is an estimator using just the two orders and matches such that, with probability at least $1-O(\rho^{-2})$, **simultaneously for every pair of matched events** $i,j$, the volume $v_{ij}$ of their open order interval obeys

$$
|\hat v_{ij}-v_{ij}|\le C_* \left(\sqrt{v_{ij}\ell/\rho}+\ell/\rho\right). \tag{3}
$$

A non-forward pair has value zero by convention. This targets the continuum volume between the sampled tips, not the number of realised missing records. Constants depend on the global class. We use the global Lipschitz and packing hypotheses only, with no corresponding assumptions inside narrow intervals.

## Proof

**One split at intensity $r\ge1$.** Colour the whole sample as in [VOLUME](VOLUME.md), using red targets *inside* a fixed region $D$ of volume $v$ and blue matched anchors from the entire space. Keep at most $b_*=\lceil r^{1/4}\log(2+r)\rceil$ anchors by independent random priority. Use all group sizes through $n$, the number of red targets in $D$. For an empty target set return zero. The claim for the split, with normalisation $2/r$, is

$$
\|\hat v-v\|_2\le C'\left(\sqrt{v/r}+1/r\right). \tag{4}
$$

Here are the uniformity details. In [the capped anchor proof](REVIEW-VOLUME.md#fewer-anchors), $n$ now has mean at most $rv/2$, while the opposite global anchor mean before capping is still comparable to $r$. On $n\le C_0 r$ and at least half the global anchor mean, the conditional bound for $\|E^2\|_2$ there is $O(1/\sqrt r)$. Consequently the $L^2$ cost of $nE^2$ on this event is $O((rv+\sqrt{rv})/\sqrt r)=O(1+\sqrt{rv})$ since $v$ is bounded. Choose $C_0$ above the global volume bound. The complement costs $O(1)$ by the same Poisson tails, uniformly in $v$. Summing the group errors and the incomplete groups as in [the proof](VOLUME.md#3-proof) now costs $O(1+\sqrt{rv})$ before scaling. The oracle variance is at most $rv/(2a)$. These prove (4).

**Fixed tips.** Insert two fixed matched events, exclude both from all fitting and use them only to select the open interval in each list. This is possible even for an interior point observed by only one list, since either list contains both tips. Give all remaining visible events independent uniform colours in $1,\ldots,k$, shared across matches, with $k=\lceil64\ell\rceil$ and $r=\rho/k$. Each colour is a separate Poisson experiment. Apply (4) independently in each colour and use the median. Within a colour we may average both split directions before taking the median, since the triangle inequality preserves (4). The chance a single estimate exceeds four times the right side of (4) in absolute error is at most $1/16$. At least half the estimates must fail to invalidate that bound for the median. A union over subsets bounds this probability by $2^k(1/16)^{k/2}=2^{-k}$. This proves (3) for inserted tips with ample slack.

**All sampled tips.** Average the number of bad ordered pairs of matched tips. For a Poisson sample, this expectation is the integral of the inserted-pair failure probability against the product of the two matched intensities. Indeed, conditional on total potential count $N$, sum over $N(N-1)$ ordered choices, fix their locations and marks, and use $N(N-1)\Pr(N)= (\rho V)^2\Pr(N-2)$ for the remaining count (probabilities refer to the same Poisson law). The remaining events have exactly the original law after this sum. Random colours, priorities and splits can be reused for all pairs, always deleting both tips before selecting the anchors. Thus the expected number is at most $(\rho V)^2 2^{-k}$. Markov's inequality proves the simultaneous assertion. In particular the user of the archives can choose tips after seeing the records.

**A further order test.** For any pair of visible events without a supplied cross-comparison, report forward influence in the order if a matched event lies strictly between. There are no false positives for transitive exact order. In a fixed forward interval of volume $v$ the inserted-pair miss probability is at most $\exp(-a^2\rho v)$. The same pair argument gives probability $O(\rho^{-2})$ of *any* missed forward relation with $v\ge 4\ell/(a^2\rho)$. Smaller intervals can remain ambiguous. This tests order reachability given trustworthy comparisons. A common cause does not create such a comparison.

## Physical reading

In a causally convex subset of Minkowski spacetime of dimension $2\le d\le4$ the proper time separation of matched tips is $(v_{ij}/\kappa_d)^{1/d}$ for forward pairs, with the [flat coefficient](RIGIDITY.md#what-a-diamond-count-calibrates). For $v\le\ell/\rho$ both the estimate and true separation are $O((\ell/\rho)^{1/d})$. Otherwise divide the error in (3) by $\kappa_d^{1/d}v^{1-1/d}$ using the factorisation of a difference of powers. The same absolute bound follows for **all** matched pairs. For non-forward pairs return zero. These times all refer to one common metric. The calculation does not fit coordinates or prove that arbitrary input records are Minkowskian.

For a nested small curved diamond with a separately calibrated proper duration $T$, a relative volume term of order $T^2$ with coefficient bounded and bounded away from zero would exceed this counting error asymptotically if $\rho T^{d+4}/\ell\to\infty$ and the remainder is $o(T^2)$. This is a scale comparison for available windows. It requires control of the tips, the calibration and the curvature expansion. It does not guarantee a particular set of windows, a clock, or the duration itself. A relative clock error of order $T^2$ could mimic the term.

[Madsen, Definition 2.1](https://arxiv.cnoctave.top/pdf/2610.36695) uses simultaneous counts for **every** admissible test diamond and a common counting measure. Here the tips are matched samples. Recomputing groups inside each interval need not give an additive estimated measure. The fit below corrects this for matched tips only. No curvature reconstruction theorem transfers on that basis. The bound on the number of anchors for one estimate is a sufficient query budget after matching. Repeating this procedure for all tips can cost much more.

**Open.** Can a single positive weighting of matched events achieve (3) for all regular test diamonds, including windows whose tips were never observed?

## Additivity for all sampled matched tips

In fact one can assign **one positive weight to each matched event**, paying only a constant in (3). Supply the efficiency lower bound $a$. This uses a standard balancing idea (compare [Wang and Zubizarreta, §2](https://arxiv.org/pdf/1705.00998)). Here the constraints come from estimated local volumes, and we need no consistency of the individual fitted weights.

Include the whole domain as one extra row in (3), by the same median construction without deleting any tips. For each row $D$ write $h=\ell/\rho$ and $b(x)=\sqrt{hx}+h$. On the simultaneous event, $b(\hat v_D)$ and $b(v_D)$ are within constant factors. Indeed $\hat v_D\le v_D+C b(v_D)$ gives one direction by $\sqrt{hx}\le(x+h)/2$. For the reverse, either $v_D$ is a bounded multiple of $h$ or $C b(v_D)\le v_D/2$.

Fit weights $1\le z_i\le a^{-2}$ for matched events only by minimising
$$
 \max_D \frac{|\rho^{-1}\sum_{i\ \mathrm{matched\ in}\ D} z_i-\hat v_D|}{b(\hat v_D)} .
$$
This is a finite linear programme after introducing an upper bound on the objective. Break ties deterministically, e.g. lexicographically given the common random numbering. The constraints read only the matched order and the calculated estimates.

To prove a bounded objective is possible, use the **unavailable** weights $1/(p_i q_i)$. For fixed $D$ their Poisson sum divided by $\rho$ has mean $v_D$, variance at most $v_D/(\rho a^2)$ and jumps bounded by $1/(\rho a^2)$. Its deviation exceeds
$\sqrt{2v_D t/(\rho a^2)}+2t/(3\rho a^2)$
with probability at most $2e^{-t}$. For example, integrate $e^{\lambda y}-1-\lambda y\le \lambda^2 y^2/[2(1-|\lambda|/ (3\rho a^2))]$ for jumps $0\le y\le1/(\rho a^2)$ against the intensity, then apply Chernoff for either sign with $|\lambda|<3\rho a^2$. Take $t=6\ell$ and apply the same inserted-pair argument. Open intervals exclude their tips, so the comparison holds on all rows simultaneously except with probability $O(\rho^{-4})$. No independence of the two sets of estimates is needed. On their joint good event the unavailable weights have bounded objective by the triangle inequality and comparability of denominators. Hence so do the fitted weights. A second triangle inequality gives (3) for the resulting additive measure. Its atoms estimate volume, with no claim to count missing events exactly.

This closes the additivity issue **on the tested intervals**. Extending the guarantee to all continuum windows remains a distinct question.
