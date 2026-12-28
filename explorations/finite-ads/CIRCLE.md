# How many radii can a finite experiment distinguish?

D166 · 28 December 2026 · A controlled example for deciding which extra measurement to buy. **KNOWN ingredients**, with a worked statistical comparison. No claim of priority or prediction for a real compactification.

## Try a lower-dimensional imitation first

Take a free real scalar of mass $m>0$ in a periodic spatial box times a circle of radius $R$, with $\hbar=c=1$. Keep one particle and zero ordinary spatial momentum. Fourier modes $e^{iky/R}$ for integer $k$ diagonalise the circle Laplacian. The excitation above rest is
$$
 \Delta_k=\sqrt{m^2+k^2/R^2}-m .
$$
Keep only $\Delta_k\le E$ for a given $E>0$. The source supplies independent preparations with probabilities $w_k=e^{-\beta\Delta_k}/\sum_j e^{-\beta\Delta_j}$ on this list, $\beta>0$. This is a truncated one-particle Gibbs mixture. We assume its preparation, including mode selection. A detector energy limit alone need not produce this state.

**FALSE.** Even perfect spectroscopy here establishes an extra dimension against arbitrary lower-dimensional alternatives. Expand the field in real sines and cosines. The quadratic action splits into one lower-dimensional field of mass $m$ and two of mass $m+\Delta_k$ per positive $k$. A model of independent species with these masses through the cutoff, the same populations and the same meter gives identical probabilities for every allowed interrogation. Conditioning on each history proves equality for adaptive protocols. The exact Fourier rewriting counts only once. The simulator requires no geometry for its species labels. Interactions, virtual heavy modes and local probes outside this menu require a fresh comparison.

## A narrower question with an exact threshold

Promise either the circle at a specified $R$ or a single lower-dimensional field of mass $m$. The latter has only $k=0$. Each slot permits one controlled phase $e^{-it(H-m)}$ on the particle, $0\le t\le T$, $0<ET\le\pi$. Prepare a meter qubit along $+X$, control on its computational one state and count $-X$. Conditional on $k$, the minus amplitude is $(1-e^{-it\Delta_k})/2$. The circle click probability is

$$
 p_R(t)=\sum_k w_k\sin^2(t\Delta_k/2).
$$

The ordinary spatial resolution stays fixed. This energy-sensitive coupling supplies information absent from a meter coupled only to ordinary momentum. An experimenter needs coherent control over the prepared system. Treat the whole box and circle as supplied inside the accessible laboratory. For a serial laboratory clock $B$ and fixed overhead $b$ per padded slot, $N=\lfloor B/(T+b)\rfloor$. This charges no fewer resources for shorter choices. The overhead must accommodate preparation and communication. No local implementation or independent causal volume law is assumed.

**PROVED in this experiment.** For $p=p_R(T)$ the smallest possible maximum of the two error probabilities with randomised decisions is
$$
 \frac{(1-p)^N}{1+(1-p)^N}.
$$
Indeed $p_R(t)$ increases weakly throughout the band. The null gives only zeros. At any fixed random seed, the circle's probability of this path is at least $(1-p)^N$. If the null false alarm rate is $a$, average over seeds to get miss probability at least $(1-a)(1-p)^N$. Taking $t=T$ each time, declaring circle after any click and equalising the two errors on zeros attains the bound. One flag bit suffices with a supplied final coin and slot clock. The record is entirely blind for $R<[E(2m+E)]^{-1/2}$. Above or at threshold, both errors can reach $1/3$ with exactly $\lceil\log 2/[-\log(1-p)]\rceil$ slots as the minimum.

In the first band $\Delta_1\le E<\Delta_2$, set $\Delta=\Delta_1$. Then
$$
 p=\frac{2e^{-\beta\Delta}}{1+2e^{-\beta\Delta}}\sin^2(T\Delta/2).
$$
For example $m=R=1$, $E=1/2$, $T=2$ and $\beta=2$ give $p\simeq0.07552$ and nine slots. At $\beta=8$ this rises to 63 slots. At short times and low temperature the test costs order $e^{\beta\Delta}/(T\Delta)^2$. With known independent bit flips at fixed rate $0<d<1/2$, recorded probabilities are $d$ and $q=d+(1-2d)p$. The cost becomes $\Theta_d(p^{-2})$ as $p\to0$. Counting clicks and thresholding halfway suffices by the variance bound, using $O(\log N)$ bits for the tally and $N$ increments or less. Conversely each conditional binary relative entropy against the null is at most $(q-d)^2/[d(1-d)]$ by $\log x\le x-1$. Sum by the chain rule. Total variation must reach $1/3$, hence relative entropy at least $2/9$ by Pinsker. This also covers adaptive times.

## Counting distinguishable models

Fix $N\ge1$ slots at $T$, a calibrated $0\le d<1/2$ and a closed radius interval inside the first band. Set $\theta(R)=\arcsin\sqrt{q(R)}$. Use Hellinger distance $H$ between complete record laws, with $H^2=1-\sum\sqrt{P Q}$. For two radii, multiplying the binary affinities gives $H^2=1-\cos^N(\theta-\theta')$. The largest number of models with all distances at least $0<\rho<1$ is exactly

$$
 1+\left\lfloor\frac{\max\theta-\min\theta}
 {\arccos((1-\rho^2)^{1/N})}\right\rfloor .
$$

Continuity fills the angular interval and equal spacing at the required separation attains the bound. The count grows as $\sqrt N$ for positive angular range. This is a packing, with a pseudometric on model labels. Nearness need not be transitive. It gives neither a simultaneous identification guarantee nor a count of string vacua. In a full dual theory one must transport the probes and identify dual descriptions before counting.

Unknown temperature can mimic a radius change at one time. Near any interior pair $(R,\beta)$ the probability varies strictly with $\beta$, so a small radius change can be compensated continuously. Once bit flips are calibrated, $p_R(T)/p_R(T/2)=4\cos^2(T\Delta/4)$ is strictly monotone in $\Delta$ in this band. A second duration therefore identifies the gap from exact probabilities, even with unknown temperature. Tiny click rates make that ratio fragile.

## Scope and checks

The search covered arXiv and indexed Zenodo and GitHub pages for compact scalar thermometry, KK spectroscopy, binary testing, information geometry and Ramsey measurements, including 2026. [0802.0521 §IV, (14)](https://arxiv.org/pdf/0802.0521) gives the spectrum on setting the extra coupling to zero. [1311.3340 §3.1](https://arxiv.org/pdf/1311.3340) treats torus diffusion. [1301.7021 p. 2](https://arxiv.org/pdf/1301.7021) uses qubit interferometry for work. [1711.09827 §3.3](https://arxiv.org/pdf/1711.09827) discusses gapped thermometry. [2403.16981 §2](https://arxiv.org/pdf/2403.16981) and [quant-ph/0408082 p. 5](https://arxiv.org/pdf/quant-ph/0408082) cover testing and angular distance. [hep-th/9401139 p. 15](https://arxiv.org/pdf/hep-th/9401139) discusses duality. Our threshold concerns a specified record, distinct from temperature estimation and diffusion dimension.

Run [circle.py](circle.py) for synthetic checks. Which additional local probes can distinguish a circle from a specified finite set of unrelated species once interactions and calibration uncertainty enter?
