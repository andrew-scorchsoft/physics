# Upper bounds on the signed point response

For the sharper results at fixed smearing 0.03, see the [signed upper bounds](d48.md) and the [limit of this absolute-weight method](d48direct.md).

Use G13's point-source convention in four dimensions and any bounded nonzero count rule. For $0<\alpha\le1$ set
$$
 A_\alpha(V)=\rho\,\mathbb E|U(\mathrm{Pois}(\rho V))|^\alpha,\qquad
 K_\alpha(s)=\int_{t>|\mathbf r|}e^{-st} A_\alpha(\pi(t^2-|\mathbf r|^2)^2/24)\,dt\,d^3\mathbf r.
$$
There is exactly one positive $s_\alpha$ with $K_\alpha(s_\alpha)=1$. Indeed $K_\alpha$ decreases strictly and continuously, is at most $8\pi\rho\|U\|_\infty^\alpha/s^4$, and diverges as $s\downarrow0$ by integrating over a fixed positive proper-time band with unlimited boosts.

For $s>s_\alpha$ and every $T>0$,
$$
 \mathbb E|F_T|^\alpha\le\frac{\|U\|_\infty^\alpha e^{sT}}{1-K_\alpha(s)}.
$$
Use $|\sum c_i|^\alpha\le\sum|c_i|^\alpha$ over chains. Apply Mecke to the ordered internal vertices. Only disjoint open intervals of one chain need to be independent. Discount each edge by $e^{-s\Delta t}$ and bound the final discounted term by $\|U\|_\infty^\alpha$. Dropping the endpoint restriction on the previous $n$ increments gives $K_\alpha(s)^n$. Summing proves the estimate.

Thus every rate $b>\inf_{0<\alpha\le1}s_\alpha/\alpha$ has $\Pr(|F_T|\ge e^{bT})=O(e^{-c_bT})$ by Markov's inequality. This applies regardless of whether the normalised logarithm converges. At fixed $U$ rescaling coordinates gives $F_T^{(\rho)}\overset d= F_{\rho^{1/4}T}^{(1)}$, so any limiting rate scales as $\rho^{1/4}$. A change in smearing also changes $U$.

## A certificate for G13 (4)

Here are rigorous upper bounds for any typical limiting rate in units of $\ell_k^{-1}$. Each entry also gives a threshold above which the preceding probability is exponentially small. They need not be sharp. Use $\ell_k=1$, $\rho=1/\epsilon$ and $b_j=a_j/F_0$ with the prescribed decimal coefficients in [kernels.py](../../kaneko-test/kernels.py). With $H_j$ the harmonic numbers, $F_0=3\sum_j a_j H_j$ equals $79403/80000$ for K5 and $2148991/1792000$ for K7.

| $\epsilon$ | 6 layers (K5) | 8 layers (K7) |
|---|---:|---:|
| 0.01 | 2.00 | 1.88 |
| 0.03 | 2.04 | 1.91 |
| 0.10 | 2.13 | 1.99 |
| 0.30 | 2.39 | 2.22 |

The companion [bounds.py](bounds.py) tests $K_1(s)<1$ at each entry $s$. For example it gives upper bounds 0.985590 and 0.985640 on $K_1$ at 0.03. By continuity the rates in the table exceed the corresponding roots strictly.

To reproduce the certificate, let $x$ denote proper duration, $V=\pi x^4/24$, $N\sim\mathrm{Pois}(V/\epsilon)$, $b_j=0$ outside the layers and $Y=\mathbb E[b_{\mathrm{Bin}(N,\epsilon)}\mid N]$. Then $A_1(V)=\mathbb E|Y|\le\min(\|b\|_\infty,\sqrt{\mathbb E Y^2})$. Thin the same cloud twice independently. The common retained count and the two exclusive counts are independent Poisson variables of means $\epsilon V,(1-\epsilon)V,(1-\epsilon)V$. Thus
$$
 \mathbb E Y^2=e^{-(2-\epsilon)V}
 \sum_{k\ge0}\frac{(\epsilon V)^k}{k!}\left(\sum_{j\ge0} b_{k+j}\frac{((1-\epsilon)V)^j}{j!}\right)^2.
$$

Radial integration and the change from radius to $x$ give
$$
 K_1(s)=4\pi\int_0^\infty x A_1(V)\!\int_x^\infty e^{-st}\sqrt{t^2-x^2}\,dt\,dx.
$$
Put $u=s(t-x)$. The inner integral is $e^{-sx}s^{-2}\int_0^\infty e^{-u}\sqrt u\sqrt{u+2sx}\,du$. Jensen's inequality for $\mathrm{Gamma}(3/2,1)$ bounds it by $e^{-sx}s^{-2}\sqrt{\pi(sx+3/4)/2}$. On $x\ge8$ use $\sqrt{t^2-x^2}\le t$ instead, giving a tail at most
$$
 4\pi\|b\|_\infty e^{-8s}((8s)^2+24s+3)/s^4 .
$$

The script splits $[0,8]$ into bins of width $1/256$, integrates $x\,dx$ exactly and bounds every other factor by the appropriate endpoint, enclosing each polynomial and its negative before squaring. The integral powers use directed decimal rounding, with the correctly rounded exponential and square root raised by one decimal unit in the last place. The finite-decimal test inputs and dyadic endpoints give exact $sx,s^2$. Run with Python 3, without third-party packages.

An independent [integer calculation](check_upper.py) reads only the coefficient literals, bounds π using Machin’s formula and alternating series, bounds exponentials by a rational inequality and repeated squaring, and uses integer square roots. Both calculations certify all eight entries. Run from this directory with Python 3.8 or later.

```bash
python3 -I bounds.py
python3 -I check_upper.py
```

## Related work

I found no proof of D41 in the web and arXiv searches for causal-set propagator fluctuations, quenched Lyapunov exponents, signed path sums, directed polymers with complex weights and random-sign hopping. This is a search result with incomplete coverage.

- [Derrida, Evans and Speer, Commun. Math. Phys. 156 (1993), 221–244](https://www.research.ed.ac.uk/en/publications/mean-field-theory-of-directed-polymers-with-random-complex-weight/) already used noninteger moments and self-averaging to compute complex free energies on trees with iid bond weights and independent amplitudes and phases. [Medina-Espinosa and Moreno Flores, Theorems 1.1–1.2](https://arxiv.org/pdf/2310.02209#page=4) extend this approach and give almost sure limits under additional regularity. Merging chains and dependent interval counts preclude the same independent-subtree recursion here. The random count weights also have atoms.
- [Shuman, Path Sums for Propagators in Causal Sets](https://arxiv.org/pdf/2307.08864) studies continuum matching and finite numerical examples. [Johnston, §3.3](https://arxiv.org/pdf/0806.3083#page=10) investigates the effect of varying density on fluctuations. Neither provides a late-time limit at fixed density for the signed single-point response.
- [Ioffe and Spivak, §II.B](https://arxiv.org/pdf/1305.1895#page=6) discuss interference in variable-range hopping, including polymer scaling arguments. The setting and status of these arguments differ from a probability limit on a Poisson partial order.
- [Kim and Huse, Interfering directed paths and the sign phase transition](https://arxiv.org/pdf/1010.0053) study merged signed paths to one endpoint on a lattice. They simulate the fate of sign order in 1+1 dimensions. This concerns the sign of the sum, whereas D41 asks about its log magnitude.
