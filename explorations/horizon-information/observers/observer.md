# D97 · Which side of a horizon is shrinking?

Use the regular four-dimensional slab, labels and [normalisation](orderprior.md) of the [pair calculation](orderproof.md). Require bounded $C^3$ geometry in enlarged charts, a positive normal tube radius, complete future caps below the slice for all near anchors able to reach the far side, and a finite observation volume. Include every such anchor at small normal depth, with cap volume bounded below away from this collar. Only causal order, side labels for both surfaces and Poisson density $\rho$ are supplied.

The proposed extra bit inside $H_2$ **fails** at first order. Comparable pair counts work within every $H_n$ for $n\ge3$. Alternatively count mixed chains $M_2$ with exactly two successors below the slice, the earlier near and the later far. Mixed sides without ordering fail.

Use $Y=(H_1,H_2,M_2)$ at two scales. At effective density $h^{-4}$ put $c=\Gamma(3/4)/(4(\pi/3)^{3/4})$. The coefficient of $h$ in $h^2 E Y$ is
$$
c\begin{pmatrix}
-21/50&-21/50&-7/20\\
-101/400&-81/400&-133/480\\
-13/1200&-13/1200&-7/2400
\end{pmatrix}
\int_J (K_{11},K_\parallel,\Theta)^\top dA .
$$
The zeroth order is scale independent and the remainder $O(h^2)$. The ordinary rows and thinning idea are prior work. The mixed row follows from the ordered-pair calculation. The matrix is invertible and left multiplication by $b=(-7180/231,40,3000/11)$ gives $(0,2,-1)$.

## Noise on one sample

Let $U(h)$ be the conditional expectation of $Y$ after independent retention with probability $1/k=p$, $h=(k/\rho)^{1/4}$. Given the sample each acceptable subset of $j$ among $N$ successors contributes $p^{j+1}(1-p)^{N-j}$, including retention of the anchor. Use $16k$ instead of $k$ at $2h$. Form
$$
\widehat{\mathcal E}=b\cdot[(2h)^2 U(2h)-h^2 U(h)]/(hc).
$$
Its bias for $\mathcal E=\int_J(2K_\parallel-\Theta)dA$ is $O(h)$, variance $O(1/k)$.

Indeed the variance of each raw score at effective density is $O(h^{-2})$. In the Poisson factorial moment formula the single-anchor term is bounded by $C h^{-4}\int s\exp[-c_0(s/h)^4]\,ds$ since cap volume is comparable to $s^4$, the score per anchor is bounded and polynomial factors are absorbed into the exponential. With two inserted anchors the joint probability and product are bounded by $C\exp[-c_0\max(s,t)^4/h^4]$ since at most two other points may be present in either cap. Their difference vanishes for disjoint caps with neither inserted anchor in the other's cap. Thus projected separation is at most $C(s+t)$ for a nonzero contribution by bounded cone speeds in the regular charts. Hence the pair term is bounded by
$$
 C h^{-8}\iint st(s+t)^2\exp[-c_0\max(s,t)^4/h^4]\,ds\,dt=O(h^{-2}).
$$
Deep anchors contribute exponentially little. This includes comparable anchors and needs no independence for overlapping caps.

Colour the original sample independently with $k$ equiprobable colours. The colour classes are independent Poisson samples at density $h^{-4}$. Conditional on the original sample the expected average of their scores equals $U(h)$. Conditioning can only reduce variance. Thus $\operatorname{Var} U_i(h)\le C h^{-2}/k$. The same argument at $2h$ and Cauchy–Schwarz give the claim even with both scales computed on the same data. Mean square error is $O(h^2+1/k)$ or $O(\rho^{-1/3})$ for $k\asymp\rho^{1/3}$ in fixed units. Sign error for $|\mathcal E|\ge m>0$ is bounded by mean square error divided by $m^2$.

For a round cut and spherical slice, the sign of the other future expansion distinguishes the matched black-hole and dust histories of [Gravity 26](../manuscripts/records/body.tex) at each fixed boost. The complementary derivatives have opposite signs, preserved by positive rescaling. We use information off the horizon. Separate calibration of the generator expansion in the slice frame already removes the ordinary ambiguity. No pointwise claim for arbitrary cuts or horizon detection without labels follows. The large weights make practical precision an open question.

[Exact moments](rank.py) · [Mixed-chain check](mixed.py). Which weighting has the best noise behaviour at accessible densities?
