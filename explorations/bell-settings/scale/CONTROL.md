# Control bits, depth and the price of high efficiency

Separate calculation for D106. This model has different noise and measurements from the half-overlap experiment.

## Necessary control costs

Start with $n$ ideal Bell pairs. Let $K$ be the mean full-record relative entropy in bits to the closest local model. Write $I$ for the mutual information of the two settings and $b$ for the fixed-width question length on either side. If $K/n\to 1-\delta$, [F03](../../../papers/foundations/foundations-03/shared-settings.tex) (1), (S) and [D45](../BOUNDS.md) imply, for every even $t\ge2$,
$$
 \liminf I/n\ge\max\{1-2\delta,\ t(1-(t+3)\delta)/2\},\qquad
 \liminf b/n\ge t(1-(t+2)\delta).
$$
Rearrange the bounds on any subsequence of bounded cost per pair. The logarithmic terms divided by $n$ go to zero there. A shared seed from which the settings are produced independently conditional on the seed has entropy at least $I$ by data processing. The columns cannot be added. At 90% we use the stronger width bound from D45, since each marginal entropy is at least the mutual information plus the evidence.

| Target fraction of one bit per pair | Shared bits per pair, at least | Fixed-width bits per pair on each side, at least | Even $t$ for shared, width |
|---:|---:|---:|---:|
| 90% | 0.8 | 1.7 | D45, D45 |
| 95% | 1.8 | 4 | 8, 8 |
| 99% | 11.76 | 24 | 48, 50 |
| 99.9% | 124.251 | 249 | 498, 500 |

These are asymptotic exclusions. They do not give sufficient budgets. Exact half-overlap cannot reach any of these targets even ideally, since uniform answers give $K\le n/2$.

## A depth ceiling in a restricted device

Each arm starts with its $n$ qubits, applies setting-dependent unitary layers each followed by independent depolarisation on **every** qubit, then performs a final local POVM. No intermediate measurements, fresh ancillas, active resets or feedback. A layer multiplies a single-qubit Bloch vector by $\lambda\in[0,1]$, possibly different per layer and arm but fixed across settings. Let $r_A,r_B$ be the products along the arms and $f(r)=1-h_2((1-r)/2)$. Then
$$
 K\le n f(r_A r_B), \qquad
 2K\le n\min\{f(r_A),f(r_B)\}+I.
$$

**Derivation.** By [Beigi and Mehrabi, Theorem 2 (8)](https://arxiv.org/pdf/2610.28902#page=6), given entropy at least $nh_2(q)$ for $0\le q\le1/2$, one such noise layer gives entropy at least $nh_2((1-\lambda)/2+\lambda q)$. Rescale their natural logs to bits. Unitaries preserve entropy, so starting at $q=0$ gives output entropy at least $n(1-f(r))$ after a product $r$. The same bound holds for a reversed adjoint chain, since each depolarisation is self-adjoint.

Fix Alice's question. For a nonzero final effect $A_a$ and her channel $\mathcal A$, the state steered on Bob's initial system is $(\mathcal A^*(A_a))^T/\operatorname{tr} A_a$. Unitality ensures this normalisation. Its entropy is at least $n(1-f(r_A))$ by the reversed bound applied to $A_a/\operatorname{tr} A_a$. Transposition preserves entropy. Following with Bob's channel gives at least $n(1-f(r_A r_B))$. The average state stays maximally mixed. Holevo's inequality bounds the mutual information of answers at every question pair by $nf(r_A r_B)$. Independent marginal answers give the first bound on $K$. In D45 section 2 replace the upper bound on Alice's steering ensemble Holevo information by $nf(r_A)$ in the advance measurement argument, absorbing Bob's circuit into his measurement. Swapping arms gives the second bound.

For example, $\lambda=0.999$ throughout allows at most 26, 11, 1 and 0 **total noisy layers across both arms**, respectively, at the four targets above. Solve $\lambda^L\ge1-2h_2^{-1}(\delta)$ on the small inverse branch. This is a toy parameter, unrelated to any particular machine's quoted gate fidelity. Any diverging total depth at fixed $0<\lambda<1$ forces $K/n\to0$. Since $f(r)\sim r^2/(2\ln2)$ near zero, $L-\ln n/(2|\ln\lambda|)\to+\infty$ even forces total $K\to0$.

## Combining the constraints

Suppose each arm's entire measurement is programmed with at most $cn$ bits per layer, with fixed final readout. Take a fixed length program at common depth $D$ on both sides. Any extra labels implementing the same program may be ignored. A local simulation on program labels lifts to the full questions by applying the local encoding. Therefore F03 (1) applies with at most $2^{cnD}$ programs. For any even $t\ge2$,
$$
 1-K/n\ge\max\left\{\frac{1-1/n-cD/t}{t+2},\ h_2((1-\lambda^{2D})/2)\right\}.
$$
In the weak-noise limit $\epsilon=1-\lambda\downarrow0$ at fixed $c>0$, the guaranteed deficit is at least order $\sqrt{\epsilon\log(1/\epsilon)}$ uniformly in depth for $n\ge4$. Choose $t$ the least even integer at least $\max(2,2cD)$ for a first term at least $1/(4(2cD+4))$. If $D$ exceeds $D_0=1/\sqrt{\epsilon\log(1/\epsilon)}$, use monotonicity of the second term and $(1-\lambda^{2D_0})/2\sim\epsilon D_0$. Otherwise use the first. This is a necessary loss only. Arbitrary routing can take more than $cn$ bits to specify. The result does not apply to a general fault-tolerant computer.

## What remains open

How much can protected logical measurements improve the evidence per physical pair after accounting for the overhead?

