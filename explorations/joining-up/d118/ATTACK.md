# D118. Attempts to beat a local Gaussian receiver

**Failure criteria set before testing.** Compare the candidate rank-one
fraction $[2\sqrt{\alpha}/(1+\sqrt{\alpha})]^2$ with non-Gaussian
measurements of the translation model in one and two dimensions. A
persistent improvement after refining the mesh would defeat the proposed
value. Check whether allowing several measurement seeds gives an advantage,
including seeds that select rare momenta. Compare with a position-space
eigenvalue calculation. Test the sensitivity to logarithmic multipliers on
the mode budget using exact finite harmonic sums. These tests alone cannot
bound all angular measurements.

## NUMERICAL. The apparent excess on a coarse mesh disappears

Run `OPENBLAS_NUM_THREADS=1 python attack.py` with NumPy. Take a flat
tangent plane in units where the full cloud overlap is
$\exp(-|x-y|^2/2)$. Give the accessible and hidden clouds Gaussian
momentum laws $w_A,w_B$ with component variances $\alpha,1-\alpha$.
This is a test of the proposed local limit. No approximation result
for the sphere is assumed in interpreting the computation.

In momentum space try translation-covariant measurements with seeds
$u_j(p)$ satisfying $\sum_j |u_j(p)|^2=1$. With normalised comparison
vectors $v_j$ translated according to the observation, the grid objective
is

$$
\sum_{j,k} w_B(k)\left|\sum_p \sqrt{w_A(p)} u_j(p) v_j(p+k)\right|^2 .
$$

Grid weights sum to one and every seed contributes. Try one flat seed
and four seeds with random positive entries, favouring the tails for
one seed. The search alternately normalises the inner sum over $k$
including its square-root weight, updates the matched comparison vector
and takes a normalised gradient step for the seeds. This is a local
search with a fixed random seed. No rigorous upper bound follows.

| $\alpha$ | Candidate | Four seeds on a plane, spacing .30 | One seed in 1D, spacing .09, squared |
|---|---:|---:|---:|
| .10 | .23088616 | .23088510 | .23088616 |
| .25 | .44444444 | .44443988 | .44444444 |
| .50 | .68629150 | .68628432 | .68629150 |
| .90 | .94802540 | .94802464 | .94802540 |

At $\alpha=.90$ a single flat seed gave .957495 on spacing .65.
At spacings .50, .375 and .30 this became .948711, .948028 and .948025.
A second calculation Fourier transforms the seed into position on a
circle, forms the hidden overlap there and diagonalises the conditional
matrix. Its squared largest eigenvalue reproduces the coarse excess
and its disappearance. The circle calculation keeps enough bins to
include every momentum sum. A separate position-space calculation
on the line uses the standard normal density $p$ in posterior units
and kernel
$\sqrt{p(x)p(y)}\exp[-(1-\alpha)(x-y)^2/(8\alpha)]$.
The squared largest eigenvalue agrees with the candidate to $10^{-10}$.

## NUMERICAL. Slow convergence of the displacement budget

For the exact D101 angular cloud take all even degrees through the last
complete degree fitting in $m$. Evaluate the retained fraction of
the squared displacement increment at distance $\sqrt{2/(a\ln a)}$.
Use the shifted Legendre series to avoid losing the small difference
from one. The script checks that its ninth term is negligible.

| $a$ | $\sqrt a/\ln a$ modes | $\sqrt a$ modes | $\sqrt a\ln a$ modes |
|---|---:|---:|---:|
| $10^6$ | .277075 | .424547 | .571953 |
| $10^{14}$ | .360729 | .453591 | .546452 |
| $10^{22}$ | .395395 | .465144 | .534892 |

The three budgets share the same asymptotic exponent. Even at the
largest parameter they differ substantially in local resolution.
These numbers concern the displacement alone. They give no direct
finite-band fringe efficiency or experimental prediction.
