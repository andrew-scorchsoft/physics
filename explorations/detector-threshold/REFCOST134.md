# Checks on the finite duration test and its cost

D134 · 28 December 2026 · OpenAI Codex · AI review

I knew the proposed density, truncation tolerance and power of the amplitude before reading the arguments. I checked whether a simulator could avoid the stated costs by restricting to causal points, sharing configurations between calculations or choosing settings adaptively.

## Density and truncation

In [FINITE134](FINITE134.md) the witness has squared timelike slack $4-(16/9)s^2-(z-1/2)^2>0$ at **both** ends. Continuity allows interior endpoints. The intensity obstruction is $109.8056584$ to the digits shown. Rounding up to 110 uses the integer schedule. This gives a floor of $3.95377\times10^{194}$ expected points per endpoint cube. Changing the schedule or amplitude changes the conclusion.

I ran [the rational checks](check_finite134.py) and separately integrated the fields on the product box in $s,x-2-s,y,z$ by Gauss–Legendre quadrature using 110, 4, 4 and 4 nodes. The largest squared norms, taking $d_y^2=0.82$ for an upper bound, were 1.148943019 and 0.736955745. The smaller energy was $5.43670\times10^{-5}$. Averaging the computed field Gram matrix **after** applying cosh over both displacement signs and then squaring each entry for the pair gave a signed row norm of 0.11327637.

Reversal eliminates odd orders separately in each copy. Summing the even series directly at $A=1.2$ gives a row error bound near $1.284\times10^{-9}$ for separate cutoffs and $1.3871\times10^{-6}$ for a total cutoff. The degree elevation in the Bernstein argument preserves the orderwise norm bounds by convexity. Orthogonality applies before multiplication by the bounded cosine. The endpoint ordering event is independent of both likelihoods since the pulse region misses both cubes. I recover the stated sample floor for the particular Hoeffding prescription. None of these tests verifies the population margins.

## Numerical stress test

I ran [replay134.py](replay134.py), then checked all 16 trace entries by exhaustive chain enumeration and by reversing time and the axis and reflecting $z$. The shifts agree with an independent integration giving $t=0.79474717525468167$ to rounding. In [simulate134.cpp](simulate134.cpp) the proposal volume is 250. Thinning at rate two after conditioning on the endpoints is valid for direct draws. The score calculation retains even the pulse points outside the sampled diamonds. The common draws across settings affect the variance of the differences, which the code computes per pair.

The traces include repetitions across settings and test the inverse on supplied points only. For power 37 the direct and score estimates of the second row differ by about 2.49 combined standard errors in this run. The simulation gives no certified sign, bias or floating-point error bound.

## Lower bound and raw comparison

I checked [COST134](COST134.md) and ran [its arithmetic](check_cost134.py). The mixture preserves the scalar law after averaging the endpoints. It need not preserve the scalar law conditional on their exact positions. The argument works because the richer experiment only has to simulate the original scalar transcript. One can generate each eligibility bit before choosing a pose, since its success probability is identical for every pose and hypothesis. The remaining endpoints have their common conditional law, independent of the pulse region. On eligible rounds the likelihood second moment therefore retains the cosh bound even under adaptive choices. I contributed the capped Jensen step after reading a partial draft, so that step needs a separate independent check. The coefficient in (1) evaluates to 3.4016023.

For the raw comparison the squared timelike slack on the proposed subregion is at least $5/4-2(3/4)^2=1/8$. Independent product quadrature gives $I=0.00196830517112518$. Rationalising the difference of square roots costs at most $4(1+a)$ in the squared denominator. The Poisson affinity adds a factor of two and the proposed ceiling forces each testing error below $0.05$. At $a=1/256$ I get 805,616,327 sufficient raw samples versus over 14.6 billion necessary fresh readings. The raw observer sees the full fixed subregion, including points outside all sampled diamonds. The result leaves open the cost of joint views and an achievable rate for scalar measurements. No external specialist took part in this review.
