# A stronger bound if the extended point estimate holds

D43 · Conditional addendum to [the main proof](RECURSIVE.md), section 5

The basic result uses only G13 version 4. Here we use an additional input from [version 5, Appendix G.1–G.6 at 5688867](https://github.com/andrew-scorchsoft/physics/blob/5688867d22191612dc70b026f0e71640331d1578/papers/gravity/gravity-13/rate.tex). This addendum does not require an exact limiting growth rate for signed weights.

**Input.** At density one let a core interval of duration $S$ have an extended step on each side. Each step has squared proper duration in $[1,2]$ with exactly $k=\min\{j:U(j)\ne0\}$ points in its central third diamond and no others. Take the remaining process in the extended interval to be Poisson. Take the mixed difference $G$ of the extended endpoint response under toggling the two core endpoints. Appendix G bounds $\Pr(|G|\le e^{\sigma S})$ by $O(S^{-1/8})$ for some $\sigma>0$, uniformly over these geometries and prescriptions. Its (G1) bounds the expected absolute truncation error at cutoff $L$ by $C\exp(CS-cL^4)$.

**Conditional conclusion.** In A on the event of positive gap, and in B with probability tending to one, use the extreme pair's actual duration $T$ in spacing units. For any fixed $0<\gamma<\sigma$ we may replace $R^m$ in the small-interval escape assertion by $e^{\gamma T}$. Count a missing extreme pair as a failure in B. The centre is arbitrary and deterministic. In A the random scale is defined only for a timelike extreme pair, which holds eventually for every fixed positive-gap configuration. Equivalently one can assign $T=0$ if it is not timelike. This yields no uniform positive coefficient times $\sqrt R$ for arbitrarily small fixed gaps.

## Two families of switches

Use the same inserted pair, frame, competitor restrictions and final integration as in sections 2–4. Pick a small constant $\alpha\in(0,1/8)$ with $\sigma(1-3\alpha)>\gamma$. Put $h=(\alpha T)^{1/3}$ and $L=h/10$. At the left endpoint use F.2–3 with an auxiliary, uninserted endpoint at time $\alpha T$ on the rest axis. Use a small cap around a transverse direction. Retain the geometric tests on the four steps but require the point and vacancy tests on **only the first three**. At the right endpoint repeat backwards. The two auxiliary diamonds are disjoint. The first and last selected marks are outside both windows, and the spacelike exclusions of section 2 still hold since the first steps have $y^\pm\asymp \alpha T$ and $y^2\le2$.

Use one global density-one construction as in F.3 (background intensity 1/2 and candidates of intensity one thinned by fair coins). On each side we have $m_0\asymp(\alpha T)^{4/3}$ separated angular groups. Before thinning, select one good triple per occupied group using positions and labels. As in F.3 the expected number of all good triples is of order $m_0$, its variance is $O(m_0)$ and the sum of the squared group counts has expectation $O(m_0)$. The same upper bounds on sections and overlap apply after omitting the fourth test, since only the initial diamonds can now overlap between groups. Consequently the occupied counts $M_1,M_2$ diverge and $m_0/M_i$ are bounded in probability off the vanishing zero-count events. These are estimates for the unrestricted inserted process.

Each term in the truncated detector can see at most one selected triple per side. Indeed a single short edge cannot span two same-side groups and distinct edges would order their marks. Freeze all coins except the three per selected group. Thus the field is a sum of a constant, individual eight-entry tables and two-group tables coupling one group on each side.

## A large mixed difference for almost every selected pair

Write the left triple, in forward order, as $y,z,w$ and the right triple, in backward order, as $y',z',w'$. On the endpoint restrictions, the six-bit difference has to come from the extreme pair alone. Every contributing chain visits $y,z,z',y'$ by the two consecutive protected bends at either end. Each bypass would cross two adjoining thirds, longer than $L$, exactly as in F.4. The first two edges at either end cannot be subdivided with nonzero weight by minimality of $k$. The difference is therefore

$$
J(p) W(q)\,U(k)^4\, G_L .
$$

Here $G_L$ runs from $z$ to $z'$ with toggles at $w,w'$ and with the parent cutoff. We do **not** assume those toggles have to be visited. Its core duration $S=\tau(w,w')$ is at least $(1-3\alpha)T$ for large $T$ by the time locations near $\alpha T/2$ and $(1-\alpha/2)T$ and spatial offsets of at most $\alpha T/2+o(T)$ each. Indeed $S/T \ge \sqrt{1-2\alpha}-o(1) > 1-3\alpha$. All other window points remain in the underlying process.

To bound small coefficients, count failures for the extreme-pair term alone in the unrestricted inserted process. Its six-bit difference ignores every other selected coin by group separation. Give all those coins their ordinary law. Upper bound the number of failing selected pairs by counting **all** good pairs of triples with those ordinary coins before selection. Apply six-point Mecke insertion for the candidates. The first two tested diamonds on each side are outside the extended child. The third tests prescribe precisely its two end buffers. Elsewhere in the child the remaining thinned process is ordinary Poisson. This argument drops the endpoint restrictions and selection in an upper bound, never imposing them on the child law.

Let $D=e^{\gamma T}+1$. The input bounds imply that the expected number of selected pairs with $|U(k)^4G_L| \le 1024 D \exp(C\log^2 R)$ is $o(m_0^2)$, since the two geometric integrals cost $O(m_0^2)$ together and the exponential gap dominates the log-squared loss. In A any fixed nonzero endpoint product eventually exceeds $\exp(-C\log^2 R)$. In B use the stated profile restriction. Hence on the required events the fraction of pairs with absolute six-bit difference at most $1024D$ tends to zero in probability. In particular these pair differences can be evaluated before revealing the selected coins.

## Two exposures

A sum of independent uniform eight-entry tables, of which $r$ have three-bit difference larger in magnitude than $8d$, lies within radius $d$ of any centre with probability $O(1/\sqrt{1+r})$. Indeed each such table has range greater than $2d$. Choose the extreme pair with probability $1/4$ and use a fair bit inside it, otherwise choose uniformly among the other six. Condition on those choices and apply the F.5 antichain bound, then average the binomial count.

Except for a fraction tending to zero of the left groups, at least half of the right groups have large six-bit difference with that left group. Expose the right coins. For each such left group its three-bit difference is a constant plus independent tables of the right groups. Apply the preceding estimate with $d=16D$. The expected fraction of these left groups whose difference is now at most $16D$ tends to zero. Markov's inequality suffices despite the common right coins. Expose the remaining left groups and apply the estimate with $d=D$. The small-interval probability tends to zero.

Untruncate by section 3 and integrate as in section 4. This transfers any strictly smaller exponential coefficient under the stated uniform extended estimate. It does not assert that $\sigma$ is optimal, that sign changes have a deterministic limiting rate, or that a finite-distance experiment can already see this growth.
