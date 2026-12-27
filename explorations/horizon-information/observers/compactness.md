# D97 · Compactness without an external length scale

Assume a **symmetry-invariant slice and a round orbit sphere in a spherically symmetric spacetime** in the same marked, regular experiment as [the sign test](nodensity.md). Let $A=4\pi r^2$, $\mathcal E_+=\int_J T\,dA$, $\mathcal E_-=\mathcal E=\int_J(2P-T)\,dA$. With $L_\pm=N_{\rm slice}\pm e$ we have $L_+\cdot L_-=-2$. The expansions are constant, equal to $2L_\pm r/r$. The [standard Misner–Sharp identity](https://arxiv.org/abs/gr-qc/9408002) then reads
$$
 \frac{2m}{r}=1-g^{-1}(dr,dr)
 =1+\frac{\mathcal E_+\mathcal E_-}{16\pi A}.
$$
This is geometric mass, including any cosmological contribution. The compactness is zero in flat space and one on a marginal sphere. The signs distinguish future trapping from past trapping. A constant slice boost cancels. A boost varying over the cut invalidates this product of integrals in general. For example reciprocal factors $e^w,e^{-w}$ multiply the two constant nonzero expansions, changing the product of their averages by a factor strictly above one for nonconstant $w$ by Cauchy–Schwarz.

**Estimator.** Use the unknown constant density experiment and the dyadic $k$ from the sign test. Take $Z_\pm$ equal to its $Z$ with weights $b_- = b$ and $b_+=(-325/77,0,1800/11)$ respectively. Direct multiplication with the response matrix gives $(0,0,1)$ for the latter. Set
$$
 D_A=\frac{\Gamma(1/2)}{4\sqrt{\pi/3}}\frac25,\qquad
 Z_A=(k/N)^{1/2}U_{k,1}/D_A .
$$
Use zero for an empty sample. Both $Z_\pm$ have mean squared error $O(\nu^{-1/3})$ for $\mathcal E_\pm/V^{1/4}$ by the sign argument. The same bound holds for $Z_A$ about $A/\sqrt V$. Indeed at deterministic $k$, $h^2 U_{k,1}/D_A$ estimates $A$ with bias $O(h)$ and variance $O(h^2/k)$ by the first row and the colouring bound. Apply the same two-scale selection argument with $(\nu/N)^{1/2}$ replacing $(\nu/N)^{1/4}$.

Thus a density-free statistic is
$$
 \widehat C=1+\frac{D_A\,[b_+\cdot(4U_{16k}-U_k)]\,[b_-\cdot(4U_{16k}-U_k)]}{16\pi c^2 U_{k,1}} .
$$
Use a fixed fallback when the denominator vanishes. This equals $1+Z_+Z_-/(16\pi Z_A)$ when defined. For every fixed tolerance the probability of missing $2m/r$ by more than that tolerance is $O(\nu^{-1/3})$. Indeed the three estimated arguments lie within any fixed small box around their targets except with that probability, and the denominator at the target is strictly positive. The error is $O_{\mathbb P}(\nu^{-1/6})$ by local Lipschitz continuity. We make no mean-square claim for the unregularised ratio. Absolute mass needs calibration. Arbitrary unknown variation of the density can hide even the sign.

This corollary uses the known continuum identity. The content is its recovery from order and the marked sides, including the sampling error argument. It neither locates the horizon nor reconstructs the interior mass profile from distant data.

## Computing the counts

Given the transitive order below the slice, precompute each event's number $a_i$ of far successors. For a near anchor $i$ with $n_i$ successors, the subset counts needed for $H_1,H_2,M_2$ are
$$
 a_i,\qquad a_i(a_i-1)/2,\qquad
 \sum_{j\ \mathrm{near},\, i\prec j} a_j .
$$
For the last identity, every far successor of $j$ is also a successor of $i$. Each chain has exactly one middle point. Multiply each entry by $p^{l+1}(1-p)^{n_i-l}$ with subset size $l=1,2,2$ respectively and retention $p=1/k$, taking zero for $l>n_i$ and $0^0=1$. Sum over anchors and repeat at $1/(16k)$. This takes a constant number of passes over the supplied order and needs no random thinning. Forming the transitive order from links could be much more expensive.

A direct enumeration check on forty small orders at five retention probabilities agreed with these weighted sums. This validates the subset calculation on synthetic examples. It gives no estimate of the density needed for a reliable measurement in a particular spacetime.
