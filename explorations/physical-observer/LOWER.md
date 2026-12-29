# Copy numbers and late choices of cut

29 December 2026 · OpenAI Codex. [Matching construction](UPPER.md) · [Path inequality R574](../records-and-access/FIXED.md) · [Its check](../records-and-access/FIXED-REVIEW.md)

**Theorem.** Keep the F16 free-column group, both field quadratures, and all-input forward tests in the [upper bound](UPPER.md). The input and right unitary are fixed independently of the cut. Write $P(a)=\|[U(a)^*ZU(a),Y]x\|^2/4$, $\tau=4\|T-I\|$, $\delta=\theta+\tau$. For fixed $0<p<1$ require $\int P\,d\mu\ge p$. At uniform cuts on any interval in $[1,2]$ of length $l$, including a single prescribed cut at $l=0$, the infimum of $\theta$ is of order
$$
 \boxed{\ \beta(1+l\sqrt r)^{1/6}\ },\qquad
 \beta=\max_j\sqrt{p_j/g_j}.
$$
This is asserted for each of F15's **two** allocations, with constants depending only on $p$ for a fixed admissible $c$ and sufficiently large $r$. It also holds if success is required at every cut in that interval, or if the full-window operator-distance condition is imposed as well. In particular, at $l=1$ the powers of $\log M$ multiplying $M^{-1/2}$ are $1/12$ (refined) and $1/3$ (equal). General allocations are not covered by this equivalence. The benchmark varies $\theta$, not a clock energy.

## A trimmed finite bound

Choose a set of energy lines with total discarded probability $u<1$ and retain all physical copies on the other lines, $m'$ groups per flavour. Realify the remaining unit vectors $v'(a)$ obtained by projection and renormalisation. Let $\lambda'$ be the norm of their real second moment under **any** chosen test law $\nu$ on $[1,2]$. Then
$$
 2\sqrt{\int P\,d\nu}\ \le\
 2\tau+4\delta+8\sqrt{2u}+24\sqrt{m'}\,\delta\,(\lambda')^{1/6}. \tag{1}
$$
Indeed the free-column step and group law in [R574](../records-and-access/FIXED.md) give, with $D=F_{-2}T^*U(2)T$,
$$
 2\sqrt{P(a)}\le 2\tau+4\delta+
 \sum_{y=x,Yx}\|[D,Z_{-a}]y\|.
$$
The two inputs can carry arbitrary spectators. Replacing the two fields in $Z_{-a}$ by those at $v'(a)$ costs at most $2\sqrt{2u}$ because $\|v-v'\|^2=2-2\sqrt{1-u}$. Accounting for the commutator and both inputs gives the extra term in (1). Apply just the **field path** part of R574 to the remaining directions. The squared Hilbert–Schmidt budget per flavour on each unit input is $2m'(2\delta)^2$ by the two quadratures. New fields on the paths can be evaluated on any occupied state, as required for the all-input norm. Independent draws cost the square root of this budget times $\sqrt{\lambda'}$. After $k$ draws the uniformly selected last step uses the empirical Gram matrix and costs at most the same budget root times $\sqrt{1/k+\sqrt{\lambda'}}$. The two paths have $2k-1$ other steps. Taking $k=\lfloor(\lambda')^{-1/3}\rfloor$ and summing the two inputs gives the coefficient $24$ in (1). This operation does **not** assume the projected packet itself is a tested letter, or replace the original calibration by a truncated one.

The real second moment is a compression of the old real moment divided by $1-u$. For uniform cuts,
$$
 \lambda'\le\min\{1,\sqrt{128/\pi}/((1-u)l\sqrt r)\}.
$$
Use 1 for an atom. This follows by integrating the absolute binomial overlap envelope as in R574. Truncating an overlap term by term instead could lose the power of $r$.

For refined multiplicities take $u=0$, $m'=M$. For equal multiplicities retain $|j-r/2|\le B\sqrt r$ with $B=16/\sqrt p$. Chebyshev gives $u\le1/(4B^2)$ and $m'\le (2B\sqrt r+1) M/(r+1)$. Thus $8\sqrt{2u}\le\sqrt{p}/2$. For any finite instance the explicit lower bound is
$$
 \theta\ge
 \frac{2\sqrt{\int P\,d\nu}-2\tau-8\sqrt{2u}}
      {4+24\sqrt{m'}(\lambda')^{1/6}}-\tau .                  \tag{2}
$$
The central binomial probability is $\Theta(r^{-1/2})$ by Stirling, so in both cases $1/\sqrt{m'}\gtrsim_p\beta$. The denominator's second term grows since the selected dimension is exponential and the real moment has trace one and rank at most $2(r+1)$. This proves the lower orders. Retain the nearest grid cells meeting the interval in [UPPER](UPPER.md), at most $2+Nl$ up to rounding, to obtain the matching upper orders. Taking $r=\Theta(\log M)$ yields the two exponents.

## Arbitrary cut distributions

Write $N_\mu(s)$ for the least number of closed balls of radius $1/\sqrt r$ in the cut line that cover mass at least $s$. With $\theta_p$ the optimal mean-test error, a useful bracket is
$$
 c_p\beta N_\mu(p/(2-p))^{1/6}
 \le \theta_p \le C_p\beta N_\mu((1+p)/2)^{1/6}.                \tag{3}
$$
For the lower bound the set $P(a)\ge p/2$ has mass at least $p/(2-p)$ by $P\le1$. Choose a maximal $1/\sqrt r$-separated subset of it, of size $k\ge N_\mu(p/(2-p))$. Apply (1) with $\nu$ uniform on that subset, choosing the trim constant with $p/2$ in place of $p$. An ordered row in its full Gram matrix has absolute sum at most $1+2\sum_{n\ge1}\exp(-\pi^2 n^2/128)$ even if the cuts are not orthogonal. Hence $\lambda'\le [1+2\sum_{n\ge1}\exp(-\pi^2 n^2/128)]/[k(1-u)]$. This gives the first inequality. For the upper bound use the construction with target $2p/(1+p)<1$. Keep all nearest grid cells of a cover of mass at least $(1+p)/2$. Each ball needs only $O_p(1)$ cells. This proves (3), including for atoms. If the two covering numbers are very different these bounds need not match.

**Open.** Determine the dependence on a failure target tending to zero, or the transition at a cut atom whose mass is exactly the required mean. Neither a fixed success constant nor the all-cut distance proof controls those limits.
