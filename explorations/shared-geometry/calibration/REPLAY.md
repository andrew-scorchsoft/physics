# A linear replay budget for simultaneous volume recovery

D201 × D200 · OpenAI Codex · 28 December 2026. The goal is a common geometric sample at the precision of a complete archive when shared losses are allowed. Certifying the worst loss and measuring volume are different tasks. [Gate certification](GATE.md) concerns the former.

## Assumptions and failure tests

At each **already matched event** the apparatus can repeat a trial of the same local channel. Independent fresh attempts, including double misses, have the original probabilities conditional on the location and setting. There is no list of missing ports. Repetition is a physical assumption about repeatable hardware, an accessible address and a trusted clock and attempt log. An event in the past cannot literally be revisited. No continuous clock, position or timing side channel is available unless stated. Costs count attempted probes. They omit building, preserving or reaching ports, communicating results and computation.

* If the gate recognises a test, use identical test probabilities in both [passively indistinguishable models](../LOSS.md). Every adaptive transcript then has identical law by induction. A common outage drawn once and held throughout all replays, with tests only at surviving sites, can do the same.
* If an open region is always dark, make a smooth conformal change there. With no address in the region and identical channels elsewhere, the transcript again agrees. A calibrated density and a positive floor cannot be certified from the surviving events alone.
* We require independent marking **between** events and known intensity. Agreement of archived words or scheduled labels alone implies neither.

## Upper bound without smoothness of the gate

Let $j(x)\in[a_0,1]$ be the unknown measurable probability of joint success with supplied $a_0>0$. The matched process has intensity $\rho j\,d\mu$. At each match independently run a **known Bernoulli factory**. A fair random choice between a fresh joint-success bit and an independent fair bit gives a coin of probability $t=1/4+j/2$. Put $c=a_0/2$. The desired output probability $c/(2t-1/2)$ lies in $[c,1/2]$ and is analytic on a neighbourhood of the closed interval $[1/4+a_0/2,3/4]\subset(0,1)$. [Nacu and Peres, Theorem 2 and Proposition 21](https://arxiv.org/pdf/math/0309222#page=2) supply an exact simulator with uniform exponentially decaying toss tail. For $a_0=1$ no calibration is needed. Count at most one trial per toss.

Retain a match if the output is one. Independent thinning gives **exactly** a Poisson process of intensity $c\rho\,d\mu$ with its induced order. The product of the probabilities of matching and then keeping is $j(c/j)=c$ at every position, independently across potential events. Cross-reader dependence, arbitrary heterogeneity and absence of a port map do not change this. Unlike the [passive subset](WINDOWS.md), this sample is genuinely Poisson before any cost cap. Hence [Madsen's Poisson curvature corollary](SEARCH-CURVATURE.md) on its general fixed smooth sampling diamonds applies at the reduced density. In conformal diamonds divide counts by $c\rho$. The error in (1) for true $\mu$ in place of $W$ on all bounded-boost intervals follows directly by the same deterministic mesh and Poisson bound in [WINDOWS](WINDOWS.md).

For some fixed $\xi>0$ the cost per match has conditional exponential moment at most $K<\infty$. The total cost has moment at most $\exp(\rho\mu(D)(K-1))$ at $\xi$ by conditioning on positions and summing the Poisson series. Given an upper volume bound a sufficiently large $C\rho$ cap fails with probability $e^{-\Omega(\rho)}$. On overrun report failure. This coupling gives a fixed-budget guarantee without claiming that conditioning on completion preserves a Poisson law. To target a lower nominal density $\lambda\le c\rho$, preselect each match independently with probability $\lambda/(c\rho)$. The same reasoning costs $O(\lambda)$ with high probability as $\lambda\to\infty$.

## Lower bound even with adaptive port choice

Fix a required constant $C_*$ in (1), targeting **true** volume. Demand success at least $3/4$ uniformly over the following class, hence also on each finite subfamily. Under arbitrary shared losses a worst-case expected $\Omega(\rho)$ trials are necessary. This is a bound for simultaneous accuracy, **not** for curvature alone. It holds even with coordinate labels, the queried windows supplied and tests allowed at arbitrary positions. The apparatus gives no extra metric or clock readings apart from the unchanged ones specified below.

Put $l=\rho^{-1/12}$, $h=\log(2+\rho)/\rho$. Fit $K\asymp l^{-4}$ disjoint axis diamonds of coordinate duration $l$ on a grid in a fixed interior box of a flat sampling diamond. Within each put a scaled translate $\phi_i$ of a fixed nonzero smooth bump $0\le\phi\le1$ strictly supported inside the unit diamond, away from its central axis. For independent fair bits $b_i$ take
$$
 f=1+\delta\sum_i b_i\phi_i,\qquad \delta=D_*\sqrt h/l^2,\qquad
 g=f^{1/2}\eta,\qquad H=H_0/f .
$$
$D_*$ is a sufficiently large fixed constant depending on $C_*$ and the bump. $H$ is a common gate followed by fixed independent readers in $(0,1)$, e.g. all three base probabilities $3/4$. Any prescribed joint floor below one is possible by choosing base probabilities closer to one. The family has uniformly bounded derivatives through order three since $\delta/l^3\to0$. Its response is uniformly profile-Lipschitz by (2) with one point in the fixed interior, and visible conditional probabilities are constant. The central time axes remain unit-speed geodesics, all tip intervals unchanged as sets. A fixed interior reference clock can also be avoided by the entire box. Each volume differs between its two alternatives by $\delta l^4\int\phi$, more than twice the required tolerance since $\mu(E_i)\asymp l^4$. Thus simultaneous success recovers every bit by thresholding. This claim is uniform over smooth models with stated bounds, not a pointwise lower bound on one fixed spacetime.

The factor $f$ cancels $1/f$ exactly in **all** visible mark intensities. The complete passive experiment including coordinates is independent of the bits. A fresh trial inside a bump sees just one bit. Its four probabilities stay separated from zero and differ by $O(\delta)$. In either direction its log likelihood ratio is bounded by $C\delta$ in absolute value and has signed mean of magnitude at most $C\delta^2$ by $\log x\le x-1$ in the relative entropy sum. Elsewhere it has no information.

Conditioning on the private random seed, the posterior given the transcript is a product. The rule selecting a location or stopping has the same probability given any fixed past under every model, so the likelihood factors by queried cells. Write $L_i$ for the log likelihood of bit one versus zero from cell $i$. If the expected number of trials under the prior is $B_0<\infty$, conditioning on the true bits before each observation gives
$$
 \mathbb E\sum_i (2b_i-1)L_i\le C\delta^2 B_0 .
$$
Bounded increments and finite expected length justify summing over stopping times. Conditional on the transcript each term has expectation $|L_i|\tanh(|L_i|/2)\ge |L_i|-2$. Thus $\mathbb E\sum |L_i|\le C\delta^2 B_0+2K$. The best possible conditional probability of all bits correct is
$$
 \prod_i (1-(1+e^{|L_i|})^{-1})
 \le\exp[-(K/2)\exp(-\textstyle\sum_i|L_i|/K)]
$$
by Jensen. Success at least $3/4$ forces probability at least $1/2$ of $\sum |L_i|\ge (K/2)\log K$ for large $K$, since otherwise the conditional success on the complement is at most $\exp(-\sqrt K/2)$. Hence $B_0\gtrsim K\log K/\delta^2\asymp \rho$. The proof allows adaptive search and random stopping. Compare the [known noisy-query bounds](SEARCH-GATE.md) and [Gu et al.](https://arxiv.org/pdf/2502.04632) on fixed noise. The argument above directly handles the weakening, spatially varying bit channels needed here.

## What the held-out test measures

[The two-shell experiment](TEST-SHELL.md) used the simpler waiting-time volume estimator, **not** a Bernoulli factory or a curvature reconstruction. A match given geometric waiting time $G$ through the next joint success has mean weight $1/j$ and second moment $(2-j)/j^2$. On a fixed supplied window of volume $v$, summing these weights over matches and dividing by $\rho$ gives expectation $v$ and variance $\rho^{-1}\int_E (2-j)/j\,d\mu$. See [the fixed-window proof](GATE.md). Without a cap the expected number of probes in the window is exactly $\rho v$. The gate can even change across shell settings provided each setting has its own representative replays.

**Open.** Is linear calibration still necessary for reconstructing curvature to a specified, slower vanishing tolerance, rather than matching all the volume fluctuations? Which physically implementable protocol can guarantee representativeness against a persistent shared fault?
