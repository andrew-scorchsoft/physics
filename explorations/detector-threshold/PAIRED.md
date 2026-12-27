# What interval counts cost on the same sample

D58 · 27 December 2026 · Joint limit in the logarithmic band

## 1. A comparison that holds the mean fixed

Use the [same reading](../smearing-limit/PROOF.md), with either [cubes](LOCATION.md) or [rounded tips](ROUNDED.md), on **one** Poisson process. For real $\theta$ change each individual edge weight to

$$
 U_\theta(n,V)=(1-\theta)\epsilon k(V)+\theta U_\epsilon(n).
$$

Here $V$ is the Alexandrov volume in smearing units, so the count has mean $V/\epsilon$ on a fixed edge. Denote the reading by $S^{[\theta]}$, reserving $S_0$ for the continuum. The rule at zero requires the embedding or an oracle for true volume. The rule at one is intrinsic. Interpolation is on **edges** before inversion. Even at finite density every rule has exactly the same mean. Conditional on inserting a fixed chain in the Mecke formula, its consecutive open intervals are disjoint and contain none of the inserted chain points. Poisson thinning in expectation gives $\mathbb E U_\epsilon=\epsilon k(V)$ on each. Absolute integrability follows by bounding the weights by a fixed multiple of $\epsilon$ and using the exponential moments of the finite point count.

Let $v=e^{-\lambda_* u}r(\sqrt{s})$, $f=\chi_\infty$ in [PROFILE (2)](PROFILE.md) with inner product in $2\pi u\,du\,ds$. Then $\|v\|^2=1$ by the definition of $\lambda_*$. Put

$$
 f_a=v+a(f-v),\qquad m=\|f\|^2,\quad c_1=\langle v,f\rangle,\quad
 g=m-2c_1+1,\quad
 M_{ab}=\langle f_a,f_b\rangle=1+(a+b)(c_1-1)+abg .
$$

By the [computer-assisted enclosure](SPECTRAL.md), $5.23<m<5.46$ and $1.12<c_1<1.23$, in particular $m>c_1^2$. The two directions are linearly independent. Let $\sigma_V$ be the **exact** standard deviation of the volume reading. In any fixed compact positive band of $X/\log T$, for any finite list of fixed parameters, the joint limit and limiting covariance are

$$
 \left(\frac{S^{[a]}-\mathbb E S^{[a]}}{\sigma_V}\right)_a
 \Longrightarrow \mathcal N(0,\mathcal C),\qquad
 \frac{\operatorname{Cov}(S^{[a]},S^{[b]})}{\sigma_V^2}
 \longrightarrow \mathcal C_{ab}=M_{ab}^2 . \tag{1}
$$

The leading standard deviation for rule $a$ is the formula in [LOCATION (1)](LOCATION.md) or [ROUNDED (1)](ROUNDED.md) with $m$ replaced by $M_{aa}$. Each end contributes one inner product in the covariance. In particular

$$
 \frac{\sigma_{\rm count}}{\sigma_V}\to m,\qquad
 \operatorname{Corr}(S^{[1]},S^{[0]})\to c_1^2/m\in(0.229,0.290),\qquad
 X_{*,V}-X_{*,{\rm count}}=\frac{\log m}{D\lambda_*}+o(1). \tag{2}
$$

At $R=4$ for cubes the shift limit lies between $0.328$ and $0.338$. [Independent real-space estimates](DIRECT.md) give approximately $5.325$, $0.258$ and $0.332$ respectively. The shift is positive because increasing $X$ increases the noise. A common exponential rate need not give a common transition law.

## 2. Proof of the joint limit

In the [ordered expansion](REDUCTION.md) a block of $j\ge1$ added points in the same changed edge gives $a k^{(j)}$, since the deterministic term has zero difference. The multiplier is $a$ **once per changed edge**, even for many points. Unchanged edges are identical in expectation. Thus the squared norm series in $\epsilon$ still has nonnegative coefficients independent of $\epsilon$ at fixed $T$, by the same isometry as in [TRANSITION](../smearing-limit/TRANSITION.md). Convergence at $\epsilon=1$ follows from the exponential bound. This proves the monotonicity used in the crossing formula as soon as there is one nonzero coefficient, which follows for large $T$ from the positive leading variance below.

In the proof of [REDUCTION (1)](REDUCTION.md), the visit transition is untouched. Multiply each changed-edge operator bound by $\max(1,|a|)$, including each end correction. The interior geometric sum still has ratio at most $\beta+O((\log L)^2/L)$, with $1-\beta\asymp(\log L)^{-2}$. The exceptional part of the ratio is negligible relative to this gap. Blocks of increasing size incur the same geometric decay. Only the constants for a fixed list change. Consequently the retained $F_a$ uses $A_a,B_a$ affine in $a$, with unchanged $\mathcal R$ in the middle. Its error in the original reading is bounded in root mean square by

$$
 X^{O(1)}(L^{-1}+L^{-2}e^{\lambda_L DX}). \tag{3}
$$

This bound also follows for [rounded tips, (8)](ROUNDED.md). The profile approximation holds termwise for the visit and the signed sum. In the limiting measure the replacement at either end has profile $f_a$.

For the covariance of $F_a,F_b$ the ordered isometry gives the same central kernel as for a square, with $A_a A_b$ and $B_a B_b$ at its ends. Apply $4UV=(U+V)^2-(U-V)^2$ separately at each end. Both the replacement estimates and the central integral argument in [LOCATION](LOCATION.md) or [ROUNDED §6](ROUNDED.md) hold for each such square, allowing different profiles at opposite ends. A zero profile gives a negligible term by the norm bound, without normalisation. The leading product is $M_{ab}^2$ times the two-visit expression. Error (3) is $o(\sigma_V)$ since the retained visit integral has variance $L^{2+o(1)}$ and $X\asymp\log L$. This yields the covariance assertion and, by the same fixed-shift inversion as for the original rule, the displacement in (2).

For clarity the martingale argument must control **cross** brackets too. For fixed coefficients $t_a$, let $Z=\sum t_a Z_a$ in [GAUSSIAN (2)](GAUSSIAN.md). Each $H_a$ has fourth moments bounded by $L^{o(1)}$, as do its sums and differences and $Z$. Estimate (6) there for $M_Z=Z^2-Q_Z$ holds because the integrand now has a fixed finite number of separable terms $t_a B_a(q,p)H_a(p)$. Each pair in the product formula has the same envelope and fourth moment bounds, with the isometry and Cauchy–Schwarz requiring no independence. Thus (7) gives $\mathbb E|\int M_Z|^2\le L^{4+o(1)}$. Further,

$$
 \int Q_Z(q)\,dq=\sum_{a,b}t_at_b\int w_{ab}(p)H_a(p)H_b(p)\,dp,
 \qquad w_{ab}(p)=\epsilon\int B_a(q,p)B_b(q,p)\,dq .
$$

These weights have supremum $L^{o(1)}$ or less. Polarise $H_aH_b$. The fields $H_a\pm H_b$ satisfy the same recursion with $A_a\pm A_b$. The centred weighted-square identity in [GAUSSIAN §6](GAUSSIAN.md) therefore gives variance at most $L^{6+o(1)}$ for each integral. Multiplication by $\epsilon^2$ bounds the last bracket variance by $L^{2+o(1)}$. If $t^\top\mathcal C t>0$ the unscaled combined integral has variance $L^{2+o(1)}$, so the normalised bracket concentrates and the fourth-power jump bound tends to zero. If it vanishes, the combination divided by the common visit scale tends to zero in mean square. Cramér–Wold proves (1), including singular limits.

## 3. A whole curve from three numbers

On each fixed compact $a$-interval, the convergence in (1) holds in $C^k$ for each fixed $k$, with limit
$$
 \eta Z_0+\sqrt{2\eta g}(a-a_*)Z_1+g(a-a_*)^2 Z_2,\qquad
 a_*=-\frac{c_1-1}{g},\quad\eta=1-\frac{(c_1-1)^2}{g},
$$
where $Z_0,Z_1,Z_2$ are independent standard normals. Its covariance is (1) since $M_{ab}=\eta+g(a-a_*)(b-a_*)$.

Indeed the retained integral is a random polynomial of degree at most two by linearity in each end. Its values at three distinct points converge after scaling, so interpolation gives convergence with all derivatives. For the residual, repeat (3) for complex parameters on $|a|=A+1$, using absolute values in every pattern norm. The estimate is uniform there. The exact reading is a polynomial on every finite configuration, its mean is constant, and one can choose the retained quadratic by interpolation. Cauchy's formula on that circle and Minkowski's inequality bound the root mean square of the supremum of each derivative on $[-A,A]$ by a fixed multiple of (3). Thus the scaled residual tends to zero in these norms as well.

## 4. What can be cancelled?

The covariance in (1) is the Gram matrix of $f_a\otimes f_a$. For at least three distinct parameters its rank is exactly three, by independence of $v,f-v$ and the Vandermonde determinant. This gives two different tests of the result.

* For four equally spaced parameters, the third difference, for example $S^{[1]}-3S^{[2/3]}+3S^{[1/3]}-S^{[0]}$, is $o(\sigma_V)$ in root mean square. Indeed the retained $F_a$ is **exactly quadratic or lower** on this common sample, so (3) bounds the residual up to a fixed factor. All means cancel as well. Independent samples would destroy this test.
* For any fixed linear combination $\sum w_a S^{[a]}$ with $\sum w_a=1$, even allowing signed weights, the limiting standard deviation in units of $\sigma_V$ is at least
$$
 M_{a_*a_*}=1-\frac{(c_1-1)^2}{g}>0.985,\qquad a_*=-\frac{c_1-1}{g}.
$$
Indeed $f_{a_*}$ is orthogonal to $f-v$. The projection of every tensor onto the line of $f_{a_*}\otimes f_{a_*}$ is exactly this tensor. Taking just $a_*$ attains the bound. For nonnegative weights on $[0,1]$ the smallest factor is one, attained at zero, since $M_{ab}\ge1$ throughout that square. The real-space estimate gives $a_*\simeq-0.043$ and a minimum near $0.993$.

The first test cancels the signal too. The second limits what can be gained **while preserving the common mean** in this class. The uniform estimate even gives the same lower bound on the limit inferior for a growing list of deterministic coefficients of uniformly bounded total absolute weight on a fixed compact parameter interval. Indeed their first two weighted moments are bounded, so on every subsequence one can pass to convergent moments, apply the projection argument to the quadratic and discard the uniform residual. There is no optimality statement about other estimators or data-dependent weights. The results do not specify the density at which a simulation will exhibit the limits.

## 5. What a matched tolerance test would see

Fix $b>0$ and take $X$ where $\sigma_V=b$. Both mean biases vanish, and the boundary of the tolerance rectangle has zero Gaussian mass. For $p(t)=2\Phi(t)-1$, the limiting probabilities of being within $b$ of the continuum value are $p(1)$ and $p(1/m)$ for volume and count. The joint limit adds a comparison of **which samples** succeed.

Conditional on standardised count $y$, the limiting standardised volume is normal of mean $r y$ and variance $1-r^2$, with $r=c_1^2/m$. Its probability of falling in $[-1,1]$ decreases with $|y|$ by symmetry and unimodality. Conditioning on $|y|\le1/m$ raises this probability from $p(1)$ to at most its value at zero, $p(1/\sqrt{1-r^2})$. Multiply these two bounds by $p(1/m)$ to enclose the chance both pass. The remaining cells follow by subtraction or by using the bounds on the complementary conditional probability.

| Limiting outcome on one sample | Lower | Upper |
| --- | ---: | ---: |
| Both within tolerance | 9.9% | 10.7% |
| Only volume within tolerance | 57.5% | 58.4% |
| Only count within tolerance | 4.3% | 4.9% |
| Neither within tolerance | 26.9% | 27.5% |

[Interval calculations](certify_paired.py) round the bounds outwards separately. The columns need not sum to 100%. These are mathematical limits, with no finite-density observations or real-world implications asserted.

The [small reference solver](paired_reading.py) takes supplied laboratory four-coordinates, uses exact comparisons of their binary64 values for the causal order and sums chains by forward substitution. Run it without arguments to compare the four weights and an extrapolation against exhaustive enumeration on deterministic fixtures. Underflow and cancellation in the floating-point weights can limit accuracy. No tested finite configuration establishes the density needed to see the paired law.
