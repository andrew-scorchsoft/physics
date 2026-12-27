# Can rare samples explain the growing error?

D51 · 27 December 2026 · Mathematical working notes, AI review only

**No, at the proposed test $h=\ell^{3/4}$ the typical detector reading itself fails.** In this model, however many powers of density one allows as an error bar, the chance of landing inside that bar tends to zero. The mean still tends to the correct continuum wave. The proof also covers the whole interval of powers left open by [D49](../smearing-limit).

## The physical distinction

Hold a smooth source and a smooth receiver fixed in flat 3+1 dimensional spacetime. Put the receiver a fixed distance of at least four window widths along a light ray. Increase the density of the underlying random points. One sample supplies the sources, receivers, intervening vertices and the counts used to determine the weights along every path. The reading is a **signed** sum. Large positive and negative outcomes can give a well-behaved average.

Use precisely [the two pulses](../finite-detectors/FIXED.md) and [the six-layer inverse and normalisation](../smearing-limit/PROOF.md). In units of one window width, the spacing is $\ell=\rho^{-1/4}$ and the physical smearing length is $h$. Both shrink, with $h\ge\ell$. For the power rule $h=\ell^\alpha$ the answer is now as follows.

| Exponent | One sample | Mean-square error | Mean |
| --- | --- | --- | --- |
| $0<\alpha\le 2/3$ | Recovers the continuum reading in probability | Tends to zero | Correct in the limit |
| $2/3<\alpha\le1$ | Magnitude grows faster than every fixed power of density in probability | Diverges | Correct in the limit |

For example, reducing the spacing by a factor of 64 reduces $h$ by a factor of 16 on the boundary schedule $\ell^{2/3}$. The schedule $\ell^{3/4}$ reduces it by about 22.6. Repeating such refinements ultimately puts those choices on opposite sides of the test. The proof gives no numerical onset density.

## Precise statement, including logarithmic corrections

Write

$$
 r=1/\ell,\quad T=1/h,\quad \epsilon=(\ell/h)^4,\quad
 L=\epsilon^{-1/2},\quad X=T/L=\ell^2/h^3 .
$$

Let $S$ denote the normalised reading and $S_0$ the positive retarded continuum pulse. There are fixed $0<c<C<\infty$ for the specified experiment with these implications, each along any sequence satisfying its hypothesis eventually.

* If $X\le c\log T$, then $\mathbb E|S-S_0|^2\to0$.
* If $X\ge C\log T$, then $\sup_a\Pr\{|S-a|\le r\}\to0$.
* If $X/\log T\to\infty$, then $\sup_a\Pr\{|S-a|\le r^j\}\to0$ for every fixed $j>0$.

Thus the transition in probability has the same **order** as the [mean-square transition](../smearing-limit/TRANSITION.md). This leaves room for different constants, or more complicated behaviour, inside the constant-factor band.

**Assembly of the proof.** The first implication is [D49](../smearing-limit/PROOF.md), absorbing the fixed apparatus duration into $c$. The correct mean throughout follows from [D49 MEAN](../smearing-limit/MEAN.md). For the two escape implications split the possible densities as follows.

1. If $L\le r^{1/40}$, then $\epsilon\ge r^{-1/20}$. Apply [the earlier uniform escape bound](../smearing-limit/ESCAPE.md).
2. Otherwise put $l=\log L$, so $l\ge(\log r)/40$. If $X\ge l^6$, use [the four-point construction](GEOMETRY.md) with the following uniform choices in place of the fixed-power assumptions. Its central duration divided by $T$ is $O(l^2/X)=o(1)$. The [bypass estimate](BYPASS.md) has $\theta=O(l^{-8})$, so $\theta l=o(l^{-4})$ as required there. Choose $\lambda_{\min} A>1600(C_f+1)$ in GEOMETRY §6. Then $\lambda_{\min}A l^2$ pays the full corner cost $C_f\log^2 r$ with enough left for every fixed power. The geometry uses only $L\to\infty$, $T\to\infty$ and the vanishing ratio of the central duration to $T$. These estimates apply to varying exponents as well.
3. If $X<l^6$ and $X\ge C\log T$, then $l\to\infty$, $X\ge C l$ and $\log T=l+O(\log l)$. Use [the six-point construction](LOG-GEOMETRY.md) and [the shorter propagation estimates](LOG.md). They give escape from intervals of radius $r$, and from every polynomial radius if $X/l\to\infty$.

The estimates apply on their respective subsequences, so the sequence need not stay in one case. For a pure power $X=r^{3\alpha-2}$ and $\log T=\alpha\log r$, giving the table. At $\alpha=3/4$ the ratio $X/\log T$ tends to infinity.

## How the proof works

The [variance lower bound](../smearing-limit/LOWER.md) had left a loophole. Very rare samples could have dominated that calculation. Here the key is to find a large contribution **before seeing the random choices that can activate it**.

| Step | Role in the proof |
| --- | --- |
| [Count changes](COUNTS.md) | Control the error from retaining only the terms in which each inserted point is actually visited. This comparison uses the same Poisson process and sums all orders. |
| [Point response](POINT.md) | In a short interior interval a suitably normalised fluctuation tends to a Gaussian law. The conditional variance concentrates. This statement averages over displacements in a specified cylinder. |
| [Four-point geometry](GEOMETRY.md) | Place many possible short intervals inside the detector experiment. Keep independent presence bits hidden. Each group supplies a large mixed difference. |
| [Paths skipping a point](BYPASS.md) | Bound all paths that depend on a hidden point only because it changes a count. Include the case where two jumps share a vertex. |
| [Six-point geometry](LOG-GEOMETRY.md) and [external fields](LOG.md) | Near the logarithmic scale, avoid the tiny weights at the window corners by making the outer points switches too. Even cross terms between groups cannot concentrate the sum. |

The Gaussian limit is for a **rescaled interior point response**. We do not assert a Gaussian law for the detector. For the detector the conclusion is a bound on the probability of a reading in any given interval.

## Checks and limits

Run from the repository root with assertions enabled.

~~~sh
python explorations/typical-smearing/check_switch.py
python explorations/smearing-limit/check_contacts.py
python explorations/smearing-limit/check_mean.py
~~~

The last script requires `python-flint==0.9.0`. [The switch test](check_switch.py) recomputes the detector for every setting of the hidden bits in 256 four-point and 256 six-point cases. It uses signed integer weights and exact six-layer rational weights. The checks include configurations where ignoring paths that skip a point, omitting a common vertex or ignoring outer count changes gives the wrong coefficient. These are exact finite algebra checks. They do not certify the limiting estimates.

Independent AI readers checked the operator estimates, stochastic integrals, selection of hidden points, treatment of paths across them and the shorter time regime. The [search record](PRIOR.md) credits earlier results and identifies inaccessible material. We found no earlier example of this combined probability bound in the sources checked. This is a working proof awaiting outside specialist review. It gives no direct astronomical prediction or exclusion of causal-set theory.

## Subsequent result

[The detector transition](../detector-threshold) answers D52 and D54 for these same windows. The [combined paper](../../papers/gravity/gravity-21) derives the centre to additive $o(1)$ and finds a Gaussian law for the entire detector on the transition scale. The numerical onset and the effect of other pulse shapes remain open.
