# Why sharing all five readings still loses the linear signal

D163 · 28 December 2026 · [Plan](PLAN163.md) · [Prior work](PRIOR163.md) · [Weak profiles and boxes](FINITE134.md)

**PROVED.** For the two alternatives of [R375](COST134.md), retaining the complete vector of the five original ordinary readings on every independent draw requires at least
$$
 N \ge \frac{2\log(1+0.9^2)}{(5\cdot1.149)^2 a^4}
$$
draws for 95% success on each alternative. This weaker constant counts groups of five. It gives no matching upper bound.

In laboratory coordinates the [three x and two y settings](SCAN105.md) have a common reversal
$$
 (s,x-2,y,z)\mapsto(-s,-(x-2),-y,z).
$$
Every centre pair swaps, including at nonzero displacement in z. The endpoint pulses are even in each local coordinate. Reversing a chain keeps every open interval count and hence its weight. Thus every **labelled** output is preserved. The map negates each profile change $g=4f_p(s)(z^2-y^2)$. Use the union of the five transformed pulse boxes in FINITE134, with the same laboratory intensity on overlaps. The union is invariant and $Q=\int g^2\le5\cdot1.149$ by summing the single-box bounds.

Mix the two signs once **per union**, independently between realisations. Each mixed likelihood against the homogeneous process has second moment $\cosh(a^2Q)\le\exp(a^4Q^2/2)$ by the Poisson product formula. Cauchy–Schwarz bounds the total variation from the reference for $N$ samples by $\frac12\sqrt{\exp(Na^4Q^2/2)-1}$. Sum the two distances. Testing requires distance at least 0.9 since the two success intervals are disjoint. This proves the bound and allows any post-processing of the five outputs.

The argument applies whenever a single volume-preserving map reverses the field and fixes every labelled output, with a uniform bound on the squared norm. A map that merely permutes the labels does not suffice. What remains open here is whether the fourth power is attainable on the original five settings.
