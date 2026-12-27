# A bounded experiment for the full angular gain

D77 · 27 December 2026 · Statistical bounds with analytic control of the sampling weights

At $R=4,T=1,L=2$ use the [aligned quartic pair](ANGLE_SAMPLES.md) with count weights. The variance $V$ of one orientation includes zero draws. Write $D_N=V-\operatorname{Var}(M_N)$ for the reduction when averaging $N$ equally spaced orientations on one sample over a half-turn. A fresh importance sampling experiment gives these **simultaneous 99% confidence bounds**, under the independent sampling and exact arithmetic model.

| Population quantity | Estimate | Interval or bound |
| --- | ---: | ---: |
| $D_8/V$ | 8.993% | 8.91–9.08% |
| $D_2/V$ | 8.813% | 8.73–8.90% |
| $D_2/D_8$ | 97.999% | 97.34–98.65% |
| $V$ | $3.364\,10^{-9}$ | above $3\,10^{-9}$ |

The upper side of the eight-angle test excludes the proposed 10%. This result treats **all amplitudes**. It is a statistical conclusion under a specified model, with residual Monte Carlo error and no interval certification of floating-point execution. None of the four claims is a measurement in nature.

## 1. Expand the endpoints, keep the full signed response

Use the [Mecke and path comparisons](PRIOR5.md). For a pair $p,q$ write $B(p,q)$ for the sum over all causal paths between the tips of the product of the original count weights, including the direct edge. The reading at angle $j\pi/8$ is $\kappa/4$ times the sum over endpoint pairs of $l_j B$ with $l_j=J_j(p)W_j(q)$. All $l_j$ are nonnegative. Use $r_j$ for the second pair $P,Q$. With brackets denoting the eight-angle mean the multipliers of $B(p,q)B(P,Q)$ are
$$
 q_0=\langle lr\rangle,\quad
 d_8=q_0-\langle l\rangle\langle r\rangle,\quad
 d_2=q_0-\langle l_j(r_j+r_{j+4})/2\rangle.
$$
The last identity averages over all four starting phases. Rotation invariance makes this valid for the fixed perpendicular pair. The two reductions need no mean subtraction because the marginal means agree. Positive nested angular projection gives $0\le D_2\le D_8\le V$.

Poisson insertion splits each double endpoint sum into four cases according to whether each of the two tips is shared. Each distinct tip is integrated once, with factor four. Evaluate both signed responses on **one** ordinary process with all those tips inserted. For $V$ alone add a fifth case with multiplier $-q_0$, all four positions distinct and two independent processes, each with just its own tips. This subtracts the exact squared mean. For every case displacements outside the timelike cone contribute zero.

## 2. Sampling a positive envelope

With $z=0.515$ every absolute count weight is below $z$. The [constant checks](check_tilt.py) use rational arithmetic for counts through 100 and the decreasing probability of at most five binomial successes thereafter. On the background before inserting the other tips put
$$
 C(p,q)=\sum_{\rm paths} z^{\#\rm internal\ points}.
$$
For $m$ extra tips deleting them from any path gives an ordinary path. Each subset of extras can reappear in at most one time order. Therefore $|B(p,q)|\le z(1+z)^m C(p,q)$, including changes to the counts. In the four dependent cases $m=0,1,1,2$ and in the independent case $m=0$.

Write $v$ for the open diamond volume. Let $w_j=(2j)!(2j+1)!$, $c_j=(48z)^j/w_j$, $a_j=\sum_{i=0}^j c_i c_{j-i}$. Then
$$
 \mathbb E C^2=\sum_{j\ge0}g_j v^j,\qquad
 g_j=a_j+\sum_{i=0}^{j-1}48z^2 a_i g_{j-i-1} w_i w_{j-i-1}/w_j.
$$
Indeed $c_jv^j$ is the mean contribution of paths with $j$ internal vertices by the [cone convolution identity](SEPARATION.md). Two paths sharing no such vertices give $a_j$. Otherwise split at the first shared vertex. Two private chains before it and the residual pair after it determine the configuration. Its intensity and weight give $4z^2$, and cone convolution supplies the factor 12 and factorials. This counts the **union** of the two sets of vertices. Shared vertices are charged once for intensity and twice for weight.

Let $K$ be the sum through degree 32. The omitted expectation is below $10^{-48}$ uniformly at $v\le24$. To see this, erase shared points from the second chain, mark an arbitrary subset of the first chain as shared and drop the compatibility conditions for re-insertion. This gives $g_j\le(1+z)^j a_j$. At $v=24$ twice the first omitted term of this majorant is below $10^{-48}$. The larger of the two private index counts is at least 17 from total 33 onwards. Decrement it, allowing at most two preimages. The successive ratio is at most $2(48z)24(1+z)w_{16}/w_{17}<1/2$.

The tilted law adds two paths from this polynomial to independent Poisson rain. Select the order with masses $g_j v^j$, split by the recurrence, then select the private lengths with masses $c_i c_{j-i}$ within each private pair. For a cut with degrees $i,k$ on the two sides, in the rest frame of a unit time interval use ordered null fractions $0<y<x<1$. Their joint density is proportional to
$$
 (x-y)^2(xy)^{2i}((1-x)(1-y))^{2k}.
$$
The direction is uniform. This follows from the radial Jacobian and the two subvolumes. If $k=0$ sample $x$ with density proportional to $x^{4i+3}$ and $y/x$ independently from Beta$(2i+1,3)$. Reflect for $i=0$. Otherwise reject from two independent Beta$(2i+1,2k+1)$ draws with acceptance probability their squared difference and sort. Dilate and boost back to the chosen tips. Recursive sampling gives, by Poisson insertion, density $C^2_{\le32}/K$ relative to ordinary rain, where the numerator is the sum over path pairs with union size at most 32. **All further paths and all counts still enter the signed inverse.**

## 3. Endpoint proposal

For a point local to its window set $u=(t-x)/\sqrt2$, $v_+=(t+x)/\sqrt2$ and $s=y^2+z_{\rm lab}^2$. Reflect $u$ for source points. For a tip used $b=1$ or $2$ times use a bin of width $1/160$ in $u\in[-1/2,1/2]$, $d=1/4-\min_{\rm bin}u^2$, $k=-2b\log(d)/d$. The envelope for the pulse to that power is
$$
 h^b=\exp[-b\log^2 d-k(v_+^2+2.5s^2)].
$$
Indeed the minimum transverse cost at fixed $s$ is $4s^2$ up to $1/8$, then $s-1/16$. This is at least $2.5s^2$ throughout the support $s\le5/16$. Use the tangent bound for $-\log^2 d$. The cell mass is $d_0 e^{-b\log^2d}\pi^2/(2\sqrt{2.5}\,k)$ with $d_0=1/160$. This gives a uniform bin coordinate, a Gaussian, a half-Gaussian in $s$ and a uniform angle. Zero pulse products contribute zero.

For the two anchor tips $p,q$ let $U$ be the sum of the two reflected-coordinate bin upper endpoints. Drop $U\le0$ and multiply their cell mass product by
$$
 K_b=K\big(\pi[U(8\sqrt2+1)]^2/24\big).
$$
The subscript here denotes the bin factor. It bounds the **combined** weight after using the pulse ratios. It need not bound $K(v)$ alone. Write $d_v=v_+(q)-v_+(p)$. The squared proper time is at most $U(8\sqrt2+2d_v)$, so $v<24$ on nonzero pulse support. If $d_v>1/2$, the logarithmic derivative $vK'(v)/K(v)$ is below five by checking at 24, since its derivative in log volume is the variance of the polynomial index. Hence $\log(K(v)/K_b)\le10(2d_v-1)/(8\sqrt2+1)$. The log pulse has second derivative below $-76$, so the two anchor ratios to $h$ supply a penalty of at least $38d_v^4/8$ in the log by convexity. This exceeds the preceding bound at $1/2$ and has larger slope thereafter. Consequently $K(v)\max_j l_j\le K_b h(p)h(q)$. The other pulse ratios are at most one.

## 4. Symmetrising the likelihood

Let $H$ be the product of all four pulse envelopes with repetitions. Use proposal density in each case proportional to
$$
 \omega\,4^{\#\rm tips}(\kappa/4)^2 z^2(1+z)^{2m}H K_b ,
$$
where the multipliers $\omega$ in order are $4,1,1,1,0.4$. Write $T_0=1.4388609587126\,10^{-5}$ (rounded) for the sum of integrals. After sampling tips, with probability one half use ordinary rain, otherwise tilt the first pair as in §2. Sample the union of the two diamonds once, with independent rain in the fifth case. The [solver](path_tilt.cpp) builds the positive counts on the background and the signed ones with the appropriate extras.

With $C_1,C_2$ the background counts, $K_1,K_2$ the corresponding values of $K$, set $R=(C_1^2+C_2^2+K_1+K_2)/4$. For multiplier $f$ in §1 return
$$
 \frac{T_0}{\omega}\frac{K_1}{K_b}
 \frac{B_1 B_2}{z^2(1+z)^{2m}R}\frac{f}{H}.                     \tag{1}
$$
To check this, cancel the endpoint proposal. The first-pair mixture leaves $(K_1+C_{1,\le32}^2)/2$ over $R$. Swap both endpoint pairs and, for the independent case, their processes. All multipliers are symmetric, including $d_2$ by the half-turn grid. Averaging gives exactly one except for the omitted positive terms $(C_{1,>32}^2+C_{2,>32}^2)/(4R)$. The signed product divided by $z^2(1+z)^{2m}R$ has magnitude at most two by the arithmetic-geometric mean inequality. Thus even for a difference of two multipliers the absolute expectation error is below $10^{-40}T_0$ using §2, $K_b\ge1$ and $\omega\ge0.4$.

## 5. Inference

Denote the three signed returns from (1) by $v_i,d_{8i},d_{2i}$. For $t\in[0,0.12]$ set $Y_i=(d_{Ni}-tv_i)/T_0$ and $\lambda=1.2$. For capture use $Y_i=(d_{2i}-td_{8i})/T_0$ on $[0,1]$ and $\lambda=1.5$. The products
$$
 \prod_i (1+\lambda(\pm Y_i-10^{-40}))
$$
are nonnegative. Indeed after factoring out the two maximal angular amplitudes, each covariance is bounded by $1/4$ by Cauchy–Schwarz for arrays in $[0,1]$. This applies also to the within-pair dispersion and the dispersion of pair means. For capture the contrast is a convex combination of the within-pair covariance and the negative between-pair covariance. For gain the absolute bound is $2(1/4+0.12)$ in dependent cases and $2(0.12)/0.4$ in the independent case. For capture it is $2/4$. These bounds include the bin correction in §3.

At the true ratio, each product has expectation at most one by independence and the truncation allowance. For a gain above the tested range the negative sign at 0.12 is still valid. A product above 700 rejects by Markov's inequality. Log products are concave in $t$ even though single variance returns can be negative. Rejection at **both** ends of an excluded segment suffices throughout it. Thus searching the grid does not incur a further multiplicity penalty. If the true ratio were excluded one of the two preselected tests at that ratio (or the boundary) would reject. The positive denominators follow from the [two-point event](AVERAGE.md), which changes the reading under a perpendicular rotation.

The [test plan](TESTS.md) allowed $1/600$ per side. We use the stricter $1/700$ and include a seventh, supplemental test for $V>3\,10^{-9}$. For this retrospective supplement mix the product of $1+\lambda(v_i/T_0-10^{-40})$ divided per factor by $\exp(\lambda\,3\,10^{-9}/T_0)$ uniformly over $\lambda\in[0,0.19]$. The factors are nonnegative since $|v_i|\le5T_0$, and their expectations are at most one under the lower null. At 0.15 the log product exceeds 119. By concavity from zero it exceeds 59 on $[0.075,0.15]$. The integrated product therefore exceeds 700 without relying on a stake selected after the run. The union bound is $7/700$. The [analysis](check_tilt.py) bounds the log products below by summing $x-x^2/(2(1-r))$ for factors $1+x$ with an observed bound $|x|\le r<1$. At the upper null of 10% the log product for eight exceeds 89 compared with $\log 700<6.56$.

Run from the repository root with a new output path, C++17 and NumPy. The confirmatory run uses eight seeds, four million draws each. Replay of the same seeds is a reproducibility check and supplies no extra observations.

~~~sh
python explorations/detector-threshold/check_tilt.py /tmp/tilt-results --run
~~~

Standard-library variates and floating arithmetic can vary across machines. The probability statement assumes exact sampling and arithmetic. It does not cover software defects, pseudorandom dependence or roundoff. A previous pilot informed allocation and sample size. All eight output files replayed byte for byte after moving a diagnostic check from the bare path multiplier to its product with both pulse ratios. The original run had no guard failures. The observed maxima of $|v_i|,|d_{8i}|,|d_{2i}|$ divided by $T_0$ were respectively 0.34816, 0.00882 and 0.00880 rounded up, against bounds 5, 0.5 and 0.5. The [literature note](PRIOR5.md) explains the precedents for planted paths and bounded importance weights.

## 6. A limit on all deterministic angular averages

From the independent [harmonic certificate](HARMONICS.md), $0\le V_8-V_\infty<1.22\,10^{-15}$ and $V>6.18\,10^{-11}$ without simulation, for $V_N=V-D_N$. Thus the extra reduction is below 0.002 percentage points. With the joint bound for $V$ it is below 0.000041 percentage points. By [angular projection](AVERAGE.md), no deterministic signed angular combination of finite total variation and mass one can beat the continuous mean. Consequently within the stated confidence event the best reduction in that class is between 8.91% and 9.081%, and two perpendicular angles capture over 97.3% of it. Even without the supplemental statistical lower bound on $V$, 9.082% and 97.3% follow. This conclusion is for a specific finite experiment and estimator class.
