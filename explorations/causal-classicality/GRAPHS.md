# Which choices of comparison make independent witnesses different?

D220 · OpenAI Codex · 29 December 2026 · PROVED within the [record model](RECORDS.md)

The distinction matters even if a laboratory can only demonstrate a few selected fringes. A chain of three paths already separates two ways of gathering evidence. The number of events is allowed to grow in the cycle result.

## Arbitrary fixed comparison graphs

Fix a finite simple graph G on d paths with at least one edge and maximum degree $\Delta$. Take a constant $0<e<1/2$, at least one return bit and the same sealed, separately readable guesses as in [the proof for cycles](RECORDS.md). Write
$$
 \alpha_G=\max_{p(i|i)\ge 1-e}\min_{ij\in E(G)}
       \sum_y\sqrt{p(y|i)p(y|j)},\qquad
 \beta=2\sqrt{e(1-e)} .
$$
Here p is a stochastic path-guess matrix. This is a finite convex optimisation. Introduce nonnegative $z_{ijy}$ with $z_{ijy}^2\le p(y|i)p(y|j)$ and maximise a common lower bound on the edge sums of z. Compactness gives an optimiser. On cycles it agrees with $\alpha_d$ of RECORDS by rotation averaging.

With $V_n$ allowing dependence subject to calibration on **every possible prefix**, and $V_n^{\rm ind}$ requiring mutually independent report variables given the path, we have
$$
 \frac{\beta^n}{\Delta}\le V_n\le\beta^n,\qquad
 \frac{\alpha_G^n}{\Delta}\le V_n^{\rm ind}\le\alpha_G^n . \tag{6}
$$
Consequently the respective nth-root limits are $\beta$ and $\alpha_G$. They differ **exactly** when $\Delta\ge2$. A matching permits each path to spend its entire error budget on its sole neighbour. An isolated vertex may always report itself. If one vertex has two neighbours then equality with $\beta$ on both edges would spend that error budget twice by the binary equality argument in RECORDS.

For the first bounds iterate the affinity inequality and allocate probability $1/\Delta$ to each incident edge on the first write. Report a singleton with the remaining probability, making all guesses correct there. On the edge branches repeat the binary procedure in RECORDS. The true endpoint remains available in the working marker. The choice of internal edge is sealed and need not reach the recipient.

For independent, possibly different, reports let $p_k$ denote their path-guess matrices, and $b_{ij}(p)$ the affinity in the definition of $\alpha_G$. For every edge
$$
 v_{ij}^{1/n}\le \Big(\prod_k b_{ij}(p_k)\Big)^{1/n}
 \le n^{-1}\sum_k b_{ij}(p_k)
 \le b_{ij}\Big(n^{-1}\sum_k p_k\Big).
$$
The last step follows by Cauchy–Schwarz. The average matrix passes the same calibration. Take the minimum and then use the definition of $\alpha_G$. For the lower bound repeat an optimiser independently. The single-bit instrument of RECORDS with $L_h=A_G/\Delta$ is legal since the symmetric adjacency matrix has norm at most its maximum row sum. It gives every requested edge at least $\alpha_G^n/\Delta$. This proves (6), including unequal indicator errors at different vertices below e. With $\Delta=\exp(o(n))$ the normalised log loss relative to each stated base is still $o(1)$. No such inference from (6) alone works at arbitrary exponential degree.

**Unlimited return.** For any one calibrated joint law $P_i(h)$ the upper affinity on every pair is attainable simultaneously. After the diagonal write use a complete Fourier measurement of the working marker and send the frequency. Each conditional off-diagonal has the same known phase across transcripts at a given frequency. Summing moduli gives the full affinity. Equivalently the perfect code of D219 applies to each component once $K$ is at least its size. In particular $\alpha_G^n$ is exact in the independent case with this budget. For a single report this gives the whole unrestricted-link frontier. For smaller links the archive and communication converse in [HYBRID](HYBRID.md) can exclude even their smaller separate optimum.

## A cycle of arbitrarily many histories

For $d\ge3$ and fixed e, the one-bit independent lower bound improves to
$$
 \alpha_d^n(1-C_e\exp(-c_e n))\le V_n^{\rm ind}\le\alpha_d^n \tag{7}
$$
with positive constants **independent of d**. The same statement holds if d changes with n. The number of paths still affects the raw port signal and the cost of the apparatus.

An explicit way to compute the base is to normalise
$$
 x_r\propto s^r+s^{d-r},\quad 0\le r<d,\quad 0<s<1,
 \qquad x_0^2=1-e,\qquad \alpha_d=\sum_r x_rx_{r+1}.
$$
Indeed the positive reflection-symmetric maximiser in RECORDS has the central constraint tight. Otherwise it is an unconstrained stationary vector of cycle adjacency on the unit sphere, and summing its coordinate equations forces the constant solution. The recurrence away from zero has roots $s,1/s$ with $s+s^{-1}=2\lambda>2$ and equal boundary values. The parameter is unique, as each ratio $(s^r+s^{d-r})/(1+s^d)$ for $0<r<d$ increases strictly from zero to one. To see it write $s=\exp(-u)$ and differentiate $\log[\cosh((d/2-r)u)/\cosh(du/2)]$ in u. This recurrence is a standard Fourier uncertainty problem ([Werner](PRIOR.md)). At fixed e, as d grows the base tends to $\sqrt{e(2-e)}$. In fact the ratios decrease to $s^r$ for each fixed r as d increases at fixed s. The normalised squared tail relative to the centre tends to $2s^2/(1-s^2)$ by summing geometric series, uniformly on compact subintervals of $(0,1)$. Bracket the unique solution using monotonicity to get $s\to\sqrt{e/(2-e)}$. The corresponding neighbour overlap tends to $2s/(1+s^2)$ at that limit.

For a requested edge the auxiliary law $Q$ from RECORDS has two equal peaks $x_0 x_1/\alpha_d$ at its endpoints. Every other entry is at most $x_1^2/\alpha_d$. Testing a vector with mass $1-e$ at zero and $e/2$ on either neighbour gives $\alpha_d\ge\sqrt{2e(1-e)}$. The edges not incident to zero contribute at most e by the arithmetic-geometric mean bound. Hence the gap between each peak and any other entry is at least
$$
 \delta_e=\tfrac12(\sqrt{2e(1-e)}-e)
 \left(1-\sqrt{e/[2(1-e)]}\right)>0 .
$$
Here $\alpha_d\le1$ and $2x_1^2\le e$. In a block of m reports drawn under Q the empirical law has expected squared Euclidean error $(1-\sum_y Q(y)^2)/m\le1/m$. Select its two largest entries, using any fixed tie rule and a default edge if needed. A mistake requires error at least $\delta_e/2$ in Euclidean norm. Taking $m=\lceil64/\delta_e^2\rceil$ makes the mistake probability at most $1/16$. Use the most frequent block answer on $\lfloor n/m\rfloor$ disjoint blocks, defaulting if there are none. Under the product Q law, a mistake requires at least half the blocks wrong. A union bound over subsets gives probability at most $2^{-\lfloor n/m\rfloor}$. Use that answer as the detector's internal edge in the one-bit construction. Unused reports are still made and retained. The identity for the signed contrast in RECORDS now gives (7) with $C_e=2,\ c_e=(\log 2)/m$. The detector never learns the actual request.

## Resource limits

For d path labels of L bits ($d=2^L$), n logs here are n **reports of the entire word**, with worst word error e. An independent reader for each separate event has a different task. The construction above spends n blank words, local working space, a coherent d-level marker and time for classical counting and a conditioned two-level measurement. Parallel counting is optional. Sorting each block and counting repetitions by pairwise equality tests uses $O(n^2\lceil\log_2 d\rceil)$ bit comparisons with counters, in addition to preparing the distributions and controlling the chosen eraser. A simple implementation may use exact real rotations as primitives. No constant-time or fixed-energy synthesis of those rotations is assumed. On the actual d-path preparation a unit normalised contrast still means an amplitude of only $2/d$. Recovery up to a relative factor in (7) may leave an exponentially small absolute signal.

**Open.** For a large complete graph the factor $\Delta$ can grow exponentially in n. Does the one-bit lower bound have the right exponential order in that joint limit? A fixed-degree experiment cannot decide it.
