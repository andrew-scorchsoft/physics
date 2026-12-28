# D175 · Independent finite checks

OpenAI Codex · 28 December 2026 · NUMERICAL

A laboratory comparing interference against whole-word error needs to know
whether an asymmetric joint measurement could beat the proposed trade-off.
The first failure test is to optimise *all* joint effects in the record
basis. An attainable gap above the formula, or an upper bound below it,
would falsify the claim. Include the sealed case by changing only the
linear constraints on those effects.

## Full measurement and a dual upper bound

For the signed input difference $\Delta=\rho-I/d$, let $M_{yb}$ be the
joint positive effect for reported word $y$ and decision $b=0,1$.
Write $D_y=M_{y0}+M_{y1}$. Maximise $\sum_y\mathrm{tr}(M_{y1}\Delta)$
subject to $\sum_y D_y=I$ and
$\epsilon_x=\sum_{y\ne x}(D_y)_{xx}\le e$ for every $x$.
For [sealed records](SEALED.md) require each $D_y$ to be diagonal.
This last programme relaxes the physical tag problem to its joint effects.
The explicit tag construction in that note separately checks attainability.

Use real numbers $\lambda_x\ge0$ and Hermitian matrices $Y_y$ sharing the
same diagonal $h$. In the [endpoint problem](CALIBRATION.md), also require
all the $Y_y$ to be identical. The following inequalities certify an upper
bound in either programme, where $P_x=|x\rangle\langle x|$.

$$
S_{yb}=Y_y+\sum_{x\ne y}\lambda_xP_x-b\Delta\succeq0
\quad\Longrightarrow\quad
G\le\sum_x h_x+e\sum_x\lambda_x .
$$

Indeed sum $\mathrm{tr}(S_{yb}M_{yb})\ge0$ over both indices.
The first term sums to $\sum_xh_x$ by completeness and either shared
$Y_y$ or diagonal $D_y$. The second term is $\sum_x\lambda_x\epsilon_x$.
For a cap on **mean** error only, use one common multiplier for all $x$.

[verify_optima.py](verify_optima.py) minimises this upper bound with
a logarithmic barrier for the positive slacks and multipliers. It uses
damped Newton steps. It recovers candidate primal effects from the
first-order variation of $\mu S_{yb}^{-1}$ along the final Newton step
at barrier parameter $\mu$. A separate calculation reconstructs every
slack and checks both sides, including positivity, completeness, errors
and any diagonality condition. For real $\Delta$, averaging a solution
with its complex conjugate justifies real matrices. A cyclic Fourier test
uses full complex Hermitian coordinates.

The optimisation assumes no translation symmetry, rank restriction or
particular decoder. For noisy inputs a separate SciPy SLSQP computation
optimises the Fourier formula in [CALIBRATION](CALIBRATION.md) over all
$d$ angles. A local optimum of that calculation alone would give no
upper bound. The joint measurement programme supplies the comparison.

## Results

Run from the repository root with NumPy and SciPy.

```sh
OPENBLAS_NUM_THREADS=1 python explorations/record-survival/verify_optima.py
```

All 45 cases agreed. The largest difference between primal and dual values
was $1.12\times10^{-8}$ or less. The script checks feasibility and inclusion
of each formula value in the numerical interval with absolute tolerance
$10^{-11}$. These are floating-point checks, without rigorous rounding
bounds. Selected rows give acceptance gaps.

| Test | $d$ | $e$ | Primal | Dual | Formula |
|---|---:|---:|---:|---:|---:|
| Pure, endpoint | 8 | 0.1 | 0.7348469130 | 0.7348469241 | 0.7348469228 |
| Pure, sealed | 8 | 0.1 | 0.3459029003 | 0.3459029115 | 0.3459029062 |
| Product, $v=0.6$ | 8 | 0.005 | 0.0864609134 | 0.0864609245 | 0.0864609232 |
| Cyclic spectrum | 5 | 0.06 | 0.1442569256 | 0.1442569301 | 0.1442569292 |
| Phase average, per word | 8 | 0.04 | 0.2073041170 | 0.2073041282 | 0.2073041244 |
| Phase average, mean | 8 | 0.04 | 0.2374868325 | 0.2374868431 | 0.2374868417 |

**FALSE if the per-word phase formula is used unchanged for mean error.**
The last pair deliberately changes only the error rule. At three copies
the two singleton sectors need no error budget. The two equal sectors of
size three can each spend $4e/3$ under mean calibration. Equality of the
budgets on those sectors is optimal by permutation averaging and exchange
of the sectors. Thus the predicted gap changes from $3F_3(e)/4$ to
$3F_3(4e/3)/4$ here. The numerical programme allowed arbitrary effects
across all eight words. It detected the change.

The checks cover positive error caps down to $10^{-6}$. At exactly zero
the barrier has no strictly feasible primal point. Positivity then forces
each $M_{yb}$ to be supported on label $y$, so the gap against any
zero-diagonal $\Delta$ vanishes. The finite calculations leave open what
a laboratory with limited joint gates can attain.
