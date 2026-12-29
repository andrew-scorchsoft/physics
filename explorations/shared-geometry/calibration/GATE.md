# How many replays certify the worst shared loss?

D201 · OpenAI Codex · 28 December 2026 · [Screen before derivation](SEARCH-GATE.md)

A fixed-clock volume experiment needs a way to exclude a detector change as large as its proposed signal. Try to defeat the control first by hiding one bad region, or letting the apparatus recognise a scheduled trial. Both attacks work without additional physical inputs.

**PROVED under the assumptions below.** For a four-dimensional Lipschitz class the worst log ratio can be bounded to width $e$ with failure probability $\beta$ at costs of order

$$
 \underbrace{e^{-4}\log(1/\beta)}_{\text{expected passive matches}},
 \qquad
 \underbrace{e^{-6}\log(1/\beta)}_{\text{scheduled trials}}.
 \tag{1}
$$

Both budgets are necessary in the worst case, even for testing zero against a separated alternative, with a common gate and a trusted central clock. The positive result needs **no locations, estimated distances or search for a cover**. To bound one maximum, a random sample only has to hit one region near the maximum. Repeatedly discarding half the candidates avoids paying for simultaneous accurate estimates at every port. This argument does not produce a map of losses. [Random coverage and median elimination](SEARCH-GATE.md) have established precedents. The question here is what the two budgets buy when the addresses themselves are censored by the apparatus.

## The experiment and what could go wrong

Use the [two induced orders with exact matches](../VOLUME.md) and [general marking law](../LOSS.md). Potential events have Poisson intensity $\rho\,dV$. Conditional on position, marks are independent between events. The probabilities $p,q,j$ denote detection by A, by B and by both. Write

$$
 \lambda=\rho\int j\,dV,\quad
 d\nu=\rho j\,dV/\lambda,\quad
 f=|\log(j/(pq))|,\qquad F=\sup_{x\in D} f(x).
$$

Take one fixed region $D$ and one setting at a time. A gate open with probability $h$ followed by conditionally independent readers gives $f=-\log h$. In this case the largest ratio is $\exp F$. With a positive floor, exponentiating a width-$e$ log band gives the same order of absolute precision. The same proof works for the signed log maximum.

A **port** is a matched entry with a repeatable experimental address. A scheduled trial at that address returns two bits, including 00. Given the latent positions and the history, each fresh draw has the original probabilities at the selected port. This entails a trusted schedule, fresh randomness and response unaffected by selection on a past match. These are extra capabilities. A record of a past event alone supplies no way to repeat it. There is no counter for missed ordinary events. Allow arbitrary adaptive choices among the matches, with at most $B$ trials. Any clocks supplied in the lower examples lie on the central line, with no data from clocks filling the region.

**FALSE without representativeness.** Start from volume $W$, two independent readers of efficiency $1/2$ and a fully open gate. With a smooth $g\ge0$ supported off the clock, replace volume by $\exp(g)W$ conformally and gate efficiency by $\exp(-g)$. The three visible intensities and every comparison are unchanged. If the gate always opens for tests, the entire adaptive transcript has the original law, by induction over choices. Even representative trials lose this information if only successes in the union are kept and neither attempts nor waiting times are logged. Conditional on success the marks have the same law in both worlds. With zero downstream efficiency on an open patch, a conformal bump there is exactly invisible even to honest matched replays. The ratio is then undefined there. Below we also break uniform inference with strictly positive probabilities.

## A sufficient guarantee

Assume $p,q,j\ge a>0$, with a known conservative $a$. For the target scale assume a supplied lower bound
$$
 \nu\{x:f(x)>F-e/4\}\ge m_e>0. \tag{2}
$$
For example, let $d(x,y)$ be the probability that the two ternary chronology rows disagree against an independent match drawn from $\nu$. If $p,q,j$ are $L$-Lipschitz in $d$, then $f$ is $H=3L/a$ Lipschitz. A bound $\nu(B_d(x,r))\ge b r^s$ at each point for $0<r\le r_0$ gives (2) with $m_e=b\min(r_0,e/(8H))^s$ by choosing one point within $e/8$ of the supremum. A constant $f$ gives $m_e=1$. The supremum need not be attained. For a full-measure domain only, interpret it as an essential supremum.

A physical sufficient input is a lower probability of joint transport and recording per event, together with lower local four-volume and an upper total volume. For example, in a fixed bounded flat diamond with volume density between two positive constants relative to coordinate volume, every small Euclidean ball centred in the diamond intersects it in volume at least $c r^4$. Indeed, shrink the whole convex diamond towards the centre of the ball by $r$ divided by twice the diameter. This and $j\ge a$ give the same order for matched mass. Also $d(x,y)\le C|x-y|$ by integrating the two shifted cone time thresholds over a bounded spatial box, since the matched density is bounded above. Thus $s=4$ works. Direct coordinate Lipschitz regularity of $f$ also suffices here. The analyst needs bounds on these constants, with no access to the chart. A time-independent response or a known shape can give a better bound on (2). A packing bound alone gives no lower mass.

For $0<e\le1$, $0<\beta\le1/4$, the following costs suffice for a random $U$ satisfying
$$
 \Pr\{F\le U\le F+e\}\ge 1-\beta:
 \qquad \lambda\ge C m_e^{-1}\log(1/\beta),
 \qquad B\ge C_a m_e^{-1} e^{-2}\log(1/\beta).
 \tag{3}
$$

**Proof.** Use an odd number $J$ of independent blocks, the smallest odd integer above $C_0\log(1/\beta)$. Randomly permute the matched entries independently of all their features. Take $J$ disjoint groups of $K$ ports each, where $K$ is the smallest power of two at least $\log(16)/m_e$. If short of $JK$ ports, report the trivial bound $\log(1/a)$ and count the run as a possible failure. For $\lambda\ge 2JK$ the probability of shortage is at most $\exp(-\lambda/8)$ by the Poisson lower tail. Increase the constant in (3) to make this at most $\beta/2$. Conditional on the count, the permuted locations are independent draws from $\nu$. Ignore their rows and all other entries. Each block misses (2) with probability at most $1/16$.

From $n$ trials at one port, plug the three frequencies clipped to $[a,1]$ into $f$. For any tolerance $t>0$, the chance of error above $t$ is at most
$$
 6\exp(-2n a^2t^2/9).
$$
This follows from the log Lipschitz bound and three two-sided Hoeffding bounds. Dependence of the bits within a trial is allowed.

Within a block follow the [median elimination procedure](SEARCH-GATE.md#adaptive-budget-and-the-quantity-being-certified). At round $i=0,1,\ldots$ with more than one survivor use
$$
 t_i=(e/64)(3/4)^i,\quad \delta_i=2^{-i}/96,\quad
 n_i=\left\lceil\frac{9}{2a^2 t_i^2}\log(6/\delta_i)\right\rceil
$$
fresh trials per survivor. Retain the top half by estimated value, breaking ties in any fixed way. Conditional on previous rounds and locations, a designated current best is underestimated by more than $t_i$ with probability at most $\delta_i$. At least half the estimates overstate their values by more than $t_i$ with probability at most $2\delta_i$, by Markov's inequality. Outside these failures, either a best survives or some survivor overstates by at most $t_i$ and scores at least as high as the discarded best. The maximum therefore drops by at most $2t_i$. Total drop is at most $e/8$ except with probability at most $\sum_i3\delta_i=1/16$. The cost is at most
$$
 C_a K e^{-2}\sum_{i\ge0}(i+1)(8/9)^i.
$$

Estimate the last port with fresh trials to error $e/8$ and failure probability $1/16$, at cost $O_a(e^{-2})$. The block estimate lies between $F-e/2$ and $F+e/8$ except with probability at most $3/16$. Conditional on sufficient count the blocks use independent data. Hoeffding for the number of bad blocks makes the probability of a bad majority at most $\beta/2$ for suitable $C_0$. Return the median plus $e/2$. This proves (3), including a deterministic cap on scheduled attempts. The split into blocks keeps the confidence logarithm from being paid twice.

## Two separate lower bounds in one clock experiment

Use a four-dimensional Minkowski diamond $D$ with fixed central proper duration and flat volume $W$. Choose a small interior patch away from the central clock. For each smooth nonnegative bump $g$ there, use metric $\exp(g/2)\eta$ and gate $h=\exp(-g)$, with two independent downstream efficiencies $1/2$. The metric has volume $\exp(g)W$, unchanged cones and unchanged central clock. It can be extended as flat outside the bump. The clock records elapsed time along its worldline, with no assertion about maximising curves. Even revealing the latent chart positions of all visible records would give no passive distinction. In each world the intensities of 10, 01 and 11 are all $\rho\,dW/4$. Thus $\lambda=\rho W(D)/4$, $\nu=W/W(D)$ and $f=g$.

**Profile regularity of the construction.** Here and in the variants below, the matched density is bounded above throughout and below on a fixed set of witnesses outside the patch. We give details because coordinate smoothness alone need not imply profile regularity. Around the patch centre $o=(o_t,\mathbf o)$ take an annulus $R<|\mathbf z-\mathbf o|<2R$ and times $o_t+R/2<z_t<o_t+3R$, choosing $R$ small enough for this cylinder to lie in $D$. For $x$ close to $o$, the future threshold $T_x(\mathbf z)=x_t+|\mathbf z-\mathbf x|$ lies strictly inside the time window. For $x,y$ close to $o$, disagreement in the future indicator alone bounds $d$ below by a constant times
$$
 \int_{\rm annulus} |T_x(\mathbf z)-T_y(\mathbf z)|\,d^3\mathbf z .
$$
The linearisation at $o$ integrates $|v_t-\mathbf n\cdot\mathbf v|$ for $v=x-y$ and radial unit direction $\mathbf n$. This is a norm since vanishing in all directions forces $v=0$. The derivative with respect to the centre is uniformly continuous for centres near $o$ and witnesses in the closed annulus. On a sufficiently small neighbourhood the line-segment remainder in the difference is bounded by an arbitrarily small constant times $|v|$, proving a lower bound $c|x-y|$ there.

Take the closed patch strictly inside this neighbourhood. For $x$ in the patch and $y$ in the rest of the closed diamond outside the neighbourhood, the same integral with $T_y$ clipped to the window has a strictly positive minimum by compactness. Equality would force $T_y=T_x$ throughout the annulus by continuity and the strict interior range of $T_x$. Differentiating away from the two possible centres would force the same radial direction from both centres on an open set, hence the same spatial centre and time. This proves $d(x,y)\ge c'|x-y|$ whenever $x$ lies in the patch. All constants can be fixed independently of the bumps. This argument uses the chart to verify a family of experiments, never to choose a port.

Pack $M\ge c e^{-4}$ disjoint Euclidean balls of radius $e$ into the patch on a grid, for sufficiently small $e$. World 0 has $g=0$. World $k$ uses a fixed smooth unit-height bump rescaled to ball $k$ and multiplied by $2e$. Uniformly bounded first derivatives and the preceding comparison give fixed profile Lipschitz constants for $p,q,j$. There is a common positive floor, and the lower ball bound already shown applies. Higher derivatives of the metric can grow as $e$ decreases. This class imposes no uniform curvature bound or field equation. The alternatives have $F=2e$ against $F=0$. A width-$e$ upper certificate yields a test by thresholding at $3e/2$.

* **Passive cost.** Couple all visible positions, marks and comparisons. If ball $k$ contains no match, every admissible replay agrees in the two worlds, including all adaptive choices under a common random seed. The sum of testing errors is at least $\exp[-\lambda\nu(\mathrm{ball}_k)]$. As the mass is at most $C e^4$, errors at most $\beta$ each require $\lambda\ge c e^{-4}\log(1/\beta)$, even with unlimited trials.
* **Scheduled cost.** Give the tester the whole visible chart as well, and write $P_k$ for its joint transcript law in world $k$. The four probabilities in order 10, 01, 11, 00 are $(h/4,h/4,h/4,1-3h/4)$. They are bounded away from zero, with differences from the null $O(e)$ inside the ball and zero elsewhere. The one-trial relative entropy from the null is at most $C e^2$ there by $\log u\le u-1$ applied to bound it by the sum of squared probability differences divided by alternative probabilities. Let $N_k$ count queries inside ball $k$. Factoring transcript likelihoods conditionally on the past cancels the initial data, random seed and choice rule. Taking the null expectation gives
$$
 C e^2\,\mathbb E_0 N_k\ \ge\ D_{\rm KL}(P_0\Vert P_k)
 \ \ge\ (1-2\beta)\log((1-\beta)/\beta).
$$
The last inequality groups outcomes into acceptance and rejection of the null by the log-sum inequality, using the two error guarantees. Summing over disjoint balls and using $\sum_k N_k\le B$ gives $B\ge c e^{-6}\log(1/\beta)$. The same bound holds for expected cost under the null for bounded stopping rules.

These bounds establish (1) up to class constants. The hard case has imperfect downstream readers. If both are perfect, a single double miss already excludes a fully open gate under this model. The lower bound also need not apply to a test between two prescribed smooth response profiles.

## Why the archive cannot supply its own coverage premise

Keep the witness cylinder and choose one fixed positive bump inside the patch. Replace both downstream efficiencies $1/2$ by a common smooth function equal to $u>0$ throughout the bump support and $1/2$ outside a slightly larger patch within the comparison neighbourhood. Use a fixed smooth transition with uniformly bounded derivative. Use the same downstream function in both worlds. The passive cancellation still holds, with match intensity $\rho u^2\,dW$ on the support. All probabilities stay strictly positive and uniformly profile Lipschitz. The witness cylinder retains fixed positive density. The maximum differs by a fixed amount, yet with probability tending to one no replay can see the difference if $\rho u^2\to0$. There can be arbitrarily many matches elsewhere.

We can even keep the readers at $1/2$ and a uniform probability floor if the physical mass is unconstrained. Replace $W$ in both worlds by a smooth positive volume form equal to $u W$ on the bump support and $W$ outside the larger patch, via a conformal change, preserving the clock. Now the condition is $\rho u\to0$. The witness argument still works, as does the upper profile packing estimate by bounded matched density. Thus neither positive coverage everywhere, nor a detection floor plus packing alone, certifies (2) uniformly. This uses sequences of experiments. It leaves open identification from an infinite sample at any fixed strictly positive response.

## What the certificate would decide

For a common gate, $dW=h\,dV$ in the [archive invariant](../LOSS.md). On success $W(D)\le V(D)\le\exp(U)W(D)$. Across two settings, the correction to $\log(W_1/W_2)$ lies in $[-U_2,U_1]$. Allow also for statistical error in the two $W$ estimates, clock and intensity calibration, and the theory remainder. One can allocate failure probabilities by a union bound even when the same archives enter both estimates.

For the [central shell control](../REVIEW-METRIC.md#a-held-out-test-with-one-clock), the leading fractional deficit is $4\epsilon\alpha(\langle S\rangle_D-S_0)$, with source amplitude $\epsilon$. A gate on the Einstein side with first-order loss $4\epsilon\alpha(S-S_0)$ can imitate this volume component. If the measured log deficit exceeds the allowed gate correction in its direction plus other errors, that explanation fails. For an almost open gate one can target $e$ a fixed small fraction of the predicted deficit. A genuinely large upper bound can leave the test inconclusive however many replays are made. The worst-case cost in (1) concerns exclusion of arbitrary local loss in the stated class. It is no sensitivity estimate for a laboratory, nor a lower bound on detecting an integrated shell response.

## A cheaper control if only one fixed volume matters

**PROVED in the same replay experiment.** Do not pay (1) to estimate an integral. For a fixed selectable $D$ with physical volume between fixed positive bounds, $j\ge a>0$ and calibrated $\rho$, each budget need only have order $e^{-2}\log(1/\beta)$ to estimate $V(D)$ to absolute error $e$ with failure probability $\beta$. Neither profile regularity nor (2) enters. This uses the elementary inverse probability identity
$$
 V(D)=\frac{\lambda}{\rho}\,\mathbb E_{X\sim\nu}\frac{1}{j(X)}.
$$
At a random match replay until the next joint success, counting that attempt. Conditional on the address $X$ the waiting time $T$ is geometric with mean $\mathbb E[T\mid X]=1/j(X)$ and second moment $(2-j(X))/j(X)^2\le2/a^2$. Conditional on a sufficient passive count, distinct randomly permuted addresses and their waiting times are independent, with this same mixture law. This is why repeated queries at the selected addresses can remove the selection bias.

Take an odd number $J=O(\log(1/\beta))$ of blocks of $k=O_a(e^{-2})$ matches each, with constants also depending on the volume bounds. Estimate $\mathbb E T$ by the median of the block averages. For any fixed $c>0$, Chebyshev makes each error larger than $ce$ have probability at most $1/8$ by increasing $k$. Hoeffding makes a bad majority have probability at most $\beta/4$ by increasing $J$. Stop and declare failure if $B=\lceil2Jk/a\rceil$ attempts run out. By coupling each conditional success to an independent Bernoulli of probability $a$ using the same uniform random number, this has probability at most $\Pr\{\mathrm{Bin}(B,a)<Jk\}\le\exp(-Jk/4)$. These estimates analyse the uncapped procedure and charge the cap separately.

Multiply the median by the passive matched count divided by $\rho$. For $\rho$ at least a sufficiently large constant times $e^{-2}\log(1/\beta)$, the Poisson count is at least $Jk$ and its ratio to $\rho$ lies within $ce$ of $\lambda/\rho$, except with probability at most $\beta/2$ by Poisson tails, since $aV(D)\le\lambda/\rho\le V(D)$. As $\mathbb E T\le1/a$, choosing $c$ small enough controls the product error by $e$. The cap probability can be made at most $\beta/4$. All constants are uniform over the indicated class.

For sharpness, in the same clock diamond use one fixed smooth nonnegative nonzero function $\phi$ in the patch. Compare the flat case to $g=C e\phi$ for a fixed $C$ large enough that $\int(\exp(g)-1)\,dW>2e$. With the cancelling gate and imperfect readers above, each scheduled trial contributes at most $O(e^2)$ relative entropy, so the binary test requires $B\ge c e^{-2}\log(1/\beta)$. For the separate passive lower bound keep both readers perfect and gate open in both geometries. All replays are now deterministic. Even revealing chart positions, the relative entropy from the flat Poisson law is $\rho\int(\exp(g)-1-g)\,dW=O(\rho e^2)$, by taking the expectation of the log likelihood $\rho\int(\exp(g)-1)\,dW-\sum_i g(X_i)$. The same test requires $\rho\ge c e^{-2}\log(1/\beta)$. Both families preserve the central clock. This controls one volume, without ruling out larger local losses that cancel in an average or identifying any field equation.

**Left open.** Can a physical transport model justify a quantitative near-maximum mass bound for actual repeatable addresses? Which volume guarantees survive if a scheduled input can reach a small neighbourhood of a match but cannot reproduce its exact response? No independent specialist check or measurement is claimed here.
