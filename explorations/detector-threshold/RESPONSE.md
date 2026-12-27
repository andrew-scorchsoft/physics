# A transverse change of density moves the wave threshold

D80 · 27 December 2026 · Working proof · [Search](PRIOR_RESPONSE.md)

## 1. Result and experiment

In the [cube experiment](LOCATION.md), keep the nominal weights, the nominal prefactor, the source and the causal order. In window units write $\zeta=(y,z)$ for transverse position. Take a fixed real polynomial $Q$ of degree at most two in these coordinates. On the causal hull use the Poisson intensity
$$
 \rho\,m,\qquad m=1+bQ(\zeta)/X,\qquad X=T/L\asymp\log T .
$$
Fix $R\ge4$ and let $T\to\infty$. The statements hold for fixed $b$, and for $b_T$ tending to the displayed $b$. Positivity holds eventually. A receiver gain $f$ multiplies the original receiver by any fixed smooth real function of $\zeta$. Use the same sample for all readings $S_b(f)$. Write $\sigma_0$ for the homogeneous standard deviation with gain one, and
$$
 d\nu(\zeta)=p(\zeta)^4\,d^2\zeta\bigg/\int p^4,\quad
 p(\zeta)=\phi(y+1/2)\phi(z+1/2),\quad
 \gamma=2\sqrt R\,\lambda_* .
$$
Here $\phi$ is the smooth face pulse in G21. The subscripts $b$ label the local family above, so the actual relative amplitude is $s=b/X$.

**Claim.** The mean changes by $O(|b|/X)$. For every fixed finite family of gains the vector
$$
 \left(\frac{S_b(f)-\mathbb E S_b(f)}{\sigma_0}\right)_f
 \quad\Longrightarrow\quad
 \mathcal N(0,\Sigma_b),\qquad
 \Sigma_b(f,g)=\int f g\,e^{\gamma bQ/2}\,d\nu .                 \tag{1}
$$
The covariances converge as well. This answers the [cube conjecture](QUADRUPOLE.md#where-this-stops). In particular all $s=o(1/X)$ preserve the leading variance. For $Q=4(z^2-y^2)$ and any fixed $b\ne0$, the limiting variance ratio for gain one is **strictly greater than one**. Interchanging $y,z$ turns the exponential into its reflection, so the integral equals the expectation of a hyperbolic cosine, strictly above one. A constant $Q=1$ recovers the [uniform change](DENSITY.md#4-a-control-that-really-moves-the-transition).

At $X=X_*(T)+u+o(1)$ the homogeneous variance tends to $e^{2\gamma u}$ by [LOCATION](LOCATION.md). For gain one the changed mean still tends to the same continuum reading. The offset giving unit limiting variance is therefore
$$
 u_b=-\frac{\log\Sigma_b(1,1)}{2\gamma}.                       \tag{2}
$$
This is a shift on the scale of the transition. It does not require uniqueness of a finite-density crossing in the changed experiment. The proof controls fixed multiples of $1/X$. We do not extrapolate it to $|b|\to\infty$ or to the quartic apparatus.

## 2. Retain the full signed endpoints

Use [COLUMNS](COLUMNS.md) for the damped visit $R_{s,x}(w)$ from $x$ through displacement $w$, and for the signed endpoints $A_s(z,x),B_s(q,p')$. The latter uses the chosen gain. All positions in the proof are in boosted smearing units, so $m(x)=1+sQ(x_\perp/T)$ on the hull. We use the smooth extensions of COLUMNS off it. Write $\epsilon=L^{-2}$ and $M_m=\epsilon(N_m-\epsilon^{-1}m\,dx)$ there. The box contains the entire hull. Superscripts indicating a gain are suppressed.

At the [REDUCTION](REDUCTION.md) damping $\lambda_L/L$, $\beta^2=1-(\log L)^{-2}$, let $F_s$ be the sum over orders $n\ge4$ of the ordered integrals against $M_m$ of
$$
 A_s(z_1,z_2)
 \prod_{i=2}^{n-2} R_{s,z_i}(z_{i+1}-z_i)
 B_s(z_n,z_{n-1}).
 \tag{3}
$$
Let $G_s$ replace both endpoint kernels by their nominal versions and all internal propagations by $\mathcal R$, multiplying by $\prod_{i=2}^{n-1}m(z_i)^{-1/4}$. It still uses the changed sample and compensator. We will prove
$$
 S_b(f)-\mathbb E S_b(f)=\kappa T^{-6}L^4 e^{\lambda_L DX} F_s
        +o_{L^2}(\sigma_0),\qquad
 \|F_s-G_s\|_2=o(\sqrt{V_0}),                                  \tag{4}
$$
where $D=2\sqrt R$, $V_0=\sigma_0^2/(\kappa T^{-6}L^4e^{\lambda_L DX})^2$.

For the first assertion, use the exact ordered expansion in [DENSITY §2](DENSITY.md#2-compare-every-fluctuation-order). The mean estimate follows from [QUADRUPOLE §1](QUADRUPOLE.md#1-cancel-the-zero-frequency-term-before-bounding-the-inverse), whose diagonal cancellation only requires a smooth separated diamond average with the correct diagonal. COLUMNS supplies it for these polynomials. In bounding errors raise $\lambda_L$ to $\lambda_L+a/X$ with $a$ fixed sufficiently large. Every complete term acquires the same factor $e^{-aD}$. By COLUMNS the norm cost of a visit with its mark is at most $\beta(\lambda_L+a/X)+C|s|\le1-c/X$, since $\beta(\lambda)=\lambda_*/\lambda+O(1/L)$ locally. The constant $C$ is uniform for $\lambda$ in a fixed neighbourhood of $\lambda_*$. Factors from $m$ are included in these norms.

Here and below a polynomial loss means a fixed power of $X$ times a constant. In [REDUCTION's prefix decomposition](REDUCTION.md#the-cost-of-an-interior-count-change), COLUMNS bounds the two exceptional length-two products by $O((\log L)^2/L)$. The other repeatable blocks except a visit sum to at most this order by the multi-mark and atom estimates of [QUADRUPOLE §2](QUADRUPOLE.md#2-price-the-count-changes-without-a-loss-of-l), with the unperturbed bounds added. Thus prefixes cost $O(X)$ in sum. Those with an exceptional block cost $O(X^2(\log L)^2/L)$ by marking one such block. An optional initial ordinary one-count operation costs $O(1)$.

The initial field costs $O(L^4)$ up to polynomial losses. In units $L^2$ the terminal bounds are $L^{-1}$ for a visit or a single ordinary count, $C^j L^{1-j}$ for $j\ge2$ ordinary changes in one interval and $C^j L^{-j}$ for a visit with $j\ge1$ changes in the next interval, up to polynomial losses, by [QUADRUPOLE §3](QUADRUPOLE.md#3-keep-track-of-the-powers-of-x). An exceptional prefix or a terminal cost $O(L^{-2})$ therefore costs at most $L^4$ times a polynomial before the physical prefactor. The remaining unwanted terminal case is two ordinary changes after a good prefix. For $n\ge4$ that prefix ends in a visit. Reverse the chain, so the pair of changes is followed by propagation to the visit **without** the contact. The propagated two-change bound still costs at most $C\log(2L)/L$ with marks. Indeed subtract the direct term, bounded by the absolute direct estimate in [COUNTS §4](../typical-smearing/COUNTS.md), from the full operator. The reversed estimate uses $m$ at ordinary vertices in the reverse order, allowed because the diamond kernel is symmetric upon reversal. The rest has a final cost $O(L^{-1})$ with polynomial losses, including both possible contacts at the other end. This gives the same error.

All remaining terms of order at least four have visits at marks 2 through $n-1$. Splitting at the first and last such visits gives exactly (3) after removing $L^4$. For $n\le3$ use damping $1/T$ instead. Now each interior operation costs at most a polynomial in $X$, and the last still costs $L^{-1}$ up to polynomial factors in units $L^2$. This follows by using scale $T$ instead of $L$ in the kernel bounds, keeping $1/L$ per mark, so the ratios cost only powers of $X$. The physical error is at most a polynomial times $L^{-1}+e^{\lambda_L DX}L^{-2}$. It is $o(\sigma_0)$ by LOCATION since the face mass factors are $L^{-o(1)}$ and $X\asymp\log L$. This proves the first assertion of (4).

## 3. Control the error relative to the small overlap

We evaluate the three moments $\mathbb E F_s^2,\mathbb E F_s G_s,\mathbb E G_s^2$ together. The mixed one is essential. An agreement of variances alone would not transfer the law.

Use $k=0,1,2$ for the number of copies of $G_s$ and $j=n-3\ge1$ for the number of internal displacements. Write $z,x$ for the first two marks and $p',q$ for the last two. Define the endpoint products
$$
 U_k(z,x)=m(z)A_s(z,x)^{2-k} A(z,x)^k,\quad
 W_k(q,p')=m(q)m(p')^{1-k/4}B_s(q,p')^{2-k} B(q,p')^k .
$$
Put $x_0=x$, $x_i=x_{i-1}+w_i$, $p'=x_j$. The ordered isometry gives the exact sum
$$
 \epsilon^3\sum_{j\ge1}\int
 U_k(z,x) W_k(q,x_j)
 \prod_{i=1}^j a_{k,x_{i-1}}(w_i)\,d^4w_1\cdots d^4w_j\,d^4z\,d^4x\,d^4q ,
 \tag{5}
$$
where $a_{k,x}$ is [COLUMNS (4)](COLUMNS.md#2-squared-and-mixed-step-measures). The $j$ step densities each include $\epsilon$ and the isometry factor at their starting visit. This leaves exactly three factors $\epsilon$ and the density at the last visit in $W_k$. The interleaved visits already have causal support. We may work on full space since a contributing chain is in the hull.

Write $a=\epsilon\mathcal R^2$, $\Delta_x=a_{k,x}-a$, and use $\|\cdot\|_{\rm tv}$ for the integral of the absolute density. By COLUMNS there are nonnegative displacement majorants for $\Delta$ and for its remainder in
$$
 \Delta_x=s\,q_0(x) g_k+E_{k,x},\qquad q_0(x)=Q(x_\perp/T)
 \quad\text{on the hull},
$$
of masses $O(X^{-1})$ and $O(X^{-2})$ respectively, **also** with a weight $\exp(c w^0/L)$ for small fixed $c>0$. These majorants take a supremum in the starting position before integrating. The same weighted bound for $g_k$ is $O(1)$ and $\int g_k\to1/2$. Let $h$ majorise $|\Delta_x|$ with these properties. The density $a$ has mass $\beta^2\to1$ and, after normalisation, bounded exponential moments for time divided by $L$. Denote $M_L$ as in LOCATION. We use
$$
 V_0\asymp \epsilon^3 (L^2 T^2 M_L)\, M_L\, X^{-1/2}
             = L^{-2}X^{3/2}M_L^2 ,
 \tag{6}
$$
where the equality on the right concerns the displayed scale. This follows from LOCATION by cancelling the physical prefactor.

### Discard extreme orders and many changes

By the endpoint estimates of COLUMNS and Cauchy–Schwarz,
$\int |U_k|\,dz\,dx\le C L^2 T^2 M_L$ and $\sup_{p'}\int |W_k(q,p')|\,dq\le C M_L$. These bounds apply also to the profile replacements below. For the latter use $\|\chi_L\|_2=O(L)$ and $\sup j_L^2=O(M_L/L^2)$ from [CENTRE §1](CENTRE.md). If at least $DT/2$ is spent at the ends, use half damping there to extract $e^{-c'X}$ by telescoping, with at worst $T^2$ replacing $M_L$. Since $T^2/M_L=\exp(O((\log X)^2))$, this loss is subexponential in $X$. The profile replacements also admit this tail bound: the tilted pulse can be halved, and $\chi_L$ has exponentially small squared tails in step time divided by $L$ by [PROFILE](PROFILE.md). In this tail argument one can split according to which pulse or end displacement uses at least $DT/8$.

The unconstrained endpoint bounds just given lose only $\sqrt X$ relative to (6) for a unit mass of internal steps. They suffice in the following cases.

* For $j>C_2 X$ the step times sum to at most $DT$. Integrating $(a+h)e^{-c w^0/L}$ gives a mass bounded away from one on the low side by the nondegenerate homogeneous time limit in CENTRE. Thus the sum costs $O(e^{-c'X})$ after allowing $e^{cDX}$, for large enough $C_2$.
* Over $j\le C_2 X$, the total unrestricted mass of the majorants is $O(X)$ since $\int(a+h)\le1+C/X$. Thus short central durations below $DT/2$ are negligible by the endpoint tail bound. For $j<c_2 X$ with duration at least $DT/2$, the positive exponential moment of $a+h$ and Markov's inequality give exponential suppression for small enough $c_2>0$.
* Expand the product into unchanged steps $a$ and changed steps $\Delta$. For $c_2X\le j\le C_2X$, terms with more than $j/2$ changes are negligible even after taking absolute values, by $2^j(C/X)^{j/2}$ for each order.

### Keep the projected density in the other terms

For $r\le j/2$ changes there are $d=j-r\ge c_2X/2$ homogeneous steps. Bound each changed step by its displacement majorant and forget the ordering of the types for the convolution bound. In units of $L$ the projected density of the homogeneous sum in time and longitudinal position is bounded by
$$
 \frac C d\exp\{-c\min((t-d\mu_L)^2/d,|t-d\mu_L|)\}             \tag{7}
$$
by [CENTRE (6)](CENTRE.md#2-the-projected-propagation-density), with $t$ the projected time in those units. Its sum over $c_2X/2\le d\le C_2X$ is $O(X^{-1/2})$ uniformly in the argument, including any shift from the changed steps. Passing back to smearing units contributes $L^{-2}$. For fixed $r$, $\binom{d+r}{r}\le (C_2X)^r/r!$, and the $r$ majorants cost $(C/X)^r$. Thus the resulting sum of projected densities is bounded by
$$
 C L^{-2} X^{-1/2}\,\frac{C_3^r}{r!}.                           \tag{8}
$$
The entire estimate uses translation-invariant upper bounds. In particular it is valid when integrating over a transverse starting position on which the true transition densities depend.

To apply (8), fix end displacements $y=x-z$, $y'=q-p'$ and integrate the central kernel over $z_\perp$ with $q,z_\parallel$ fixed. A pair of squared factors $H(z,x),J(q,p')$ then costs at most
$$
 C\epsilon^3 L^{-2} X^{-1/2} (C_3^r/r!) N_\perp(H)^2 N(J)^2
$$
with $N_\perp,N$ as in [LOCATION](LOCATION.md). Use Cauchy–Schwarz for mixed products. The bounds $N+T N_\perp=O(L T\sqrt{M_L})$ give $O(V_0 C_3^r/r!)$. This justifies summing over changes **after** taking fixed-$r$ limits. For fixed $r$, a remainder $E_{k,x}$ in place of one change improves this by $O(1/X)$. All endpoint density factors may likewise be set to one up to $o(V_0)$. By COLUMNS the change of the endpoint fields themselves costs the same relative $O(1/X)$. Finally use [PROFILE (1)](PROFILE.md) to replace the two endpoint fields by
$$
 C_0 J_*(z)\chi_L(y),\qquad C_0 W_*(q) f(q_\perp/T)\chi_L(y'),
 \qquad C_0=1/(\kappa\lambda_*^2).
$$
Here $W_*$ denotes the original tilted receiver without its gain. PROFILE applies verbatim since the fixed transverse factor $pf$ and its first two derivatives have fixed finite norms and its scaled frequencies concentrate at zero. A factor vanishing identically is trivial. By the scaled transverse Sobolev estimate in LOCATION the errors are little-oh in $N+T N_\perp$ at the indicated scale, as required. For these replacements we can drop the short-duration restriction again by the same end tails.

## 4. Sum the paths at a fixed transverse position

Fix $r$. In its term the changed steps now have translation-invariant signed densities $g_k$, multiplied by $b/X$ and the value of $Q$ at their start. The other $d$ increments have density $a$. We show that to leading order all the $Q$ factors can be taken at the same transverse point $\zeta=z_\perp/T$. This assertion concerns the weighted integrals. We do not condition on a zero-probability endpoint event.

Fix $y,y'$ and $z_\parallel,q_\parallel$ as in LOCATION. The projected target for the central path, in units $L$, is
$$
 (u,v)=(q-z-y-y')_\parallel/L.
$$
Integrate over the transverse starting position and the free transverse increments, so the receiver's transverse coordinate is $\zeta+(y+y'+\sum_i w_i)_\perp/T$. The Jacobian for the starting position is $T^2$. The initial factor is $p(\zeta)^2$, the final factor is $(pf)^2$ at that displaced argument. Divide the longitudinal pulse measures by $M_L$ and the squared endpoint displacement densities by $\|\chi_L\|_2^2$. By PROFILE, $u/X\to D$, $v/\sqrt X\to0$, and $(|y|+|y'|)/T\to0$ in probability under these product measures. We can work along every deterministic sequence satisfying those limits and then integrate, by (8). The receiver's longitudinal envelope is the reflected one, without the gain in its normalisation.

The following justification of the replacements keeps the projected density throughout.

1. Restrict the $r$ changed displacements to $|w_i|\le K L$. The discarded contribution on the scale of (8) tends to zero as $K\to\infty$, by the exponential majorant for $g_k$. Use the same bound for the absolute signed products. For bounded changed displacements, their total projected shift is bounded in $L$ units.
2. For the $d$ unchanged steps use (7) at the shifted target. Up to an error tending to zero on the relative scale as $H\to\infty$, we may restrict to $|d-u/\mu_L|\le H\sqrt X$. This follows by summing the Gaussian tail in (7), uniformly in the finitely bounded shifts. In this range $d/X\to D\lambda_*=\gamma$. Choose the extreme order constants in §3 to contain this range strictly.
3. Split the $d$ unchanged increments, in their original order, into two nearly equal lists. Under their normalised law the transverse partial sums are centred martingales with uniformly bounded step second moments in $L$ units. The probability that the maximum length in either list exceeds $\eta X$ in these units is at most $C d/(\eta X)^2$ by the maximal inequality. For each bad list, bound the projected density of the **other** list by $C/d$ using CENTRE. The joint contribution per order is $O(1/(\eta X)^2)$, uniformly in the positions of the changes, also when one list starts with a transverse displacement from the other. Here the maxima within lists are measured from their own starts. Summing $O_H(\sqrt X)$ orders gives $o(X^{-1/2})$ for fixed $\eta>0$. The combinatorial weight $\binom{d+r}{r}X^{-r}$ is bounded. Consequently all partial transverse positions can be replaced in continuous bounded factors by $\zeta$, letting $\eta\downarrow0$ afterwards.

For this last step take a bounded smooth transverse extension of $Q$ agreeing on a compact neighbourhood of the hull projection. It may be used in the linear terms since all steps have causal support and both ends must contribute. After replacement of the receiver argument, extended paths outside this region cause no problem because the difference of the receiver factors is bounded by the same continuity estimate. The endpoint displacements and the fixed number of changed steps themselves contribute $o(T)$ on the restricted sets.

It remains to integrate the signed densities. All placements now give the same convolution. Uniformly on the central range,
$$
 \binom{d+r}{r}(b/X)^r\ \longrightarrow\ \frac{(\gamma b)^r}{r!}.
$$
By [CENTRE (5)](CENTRE.md#2-the-projected-propagation-density), the sum of the projected unchanged densities at the shifted target is asymptotic to $C_D X^{-1/2}$ in $L$ units. This is uniform on bounded shifts by the sequential form there, with the same negligible tails. Its leading value is independent of the changed displacements. Integration against the $r$ signed measures therefore contributes $(\int g_k)^r\to 2^{-r}$. Bounded total variations justify the use of uniform errors even if $g_k$ depends on $L$. The truncations can be removed by the preceding estimates.

Restoring the common factor
$$
 \epsilon^3 C_0^4\|\chi_L\|_2^4 M_L^2 T^2 L^{-2} X^{-1/2} C_D
$$
gives the same leading scale as LOCATION, equal to $V_0/\int p^4$ up to relative $o(1)$. The fixed-$r$ term of (5), divided by $V_0$, thus tends to
$$
 \frac{(\gamma b/2)^r}{r!}\int f^2 Q^r\,d\nu .
$$
By (8) the sum tends to $\int f^2 e^{\gamma bQ/2}\,d\nu$ for **all three moments**. This proves the second assertion of (4) by expanding the squared difference.

## 5. Probability law and directional information

For a nonzero gain on the interior the limit just obtained is positive. Since $V_0=L^{2+o(1)}$, [the weighted normal limit](NORMAL_RESPONSE.md) applies to $G_s$. Equation (4) transfers it to the whole signed detector, with the claimed variance. Linear combinations of receivers on the same sample are exactly the receivers with the corresponding combined gains. A combination that vanishes on the support gives the zero reading. Polarisation and the Cramér–Wold criterion prove (1), including singular cases. At fixed crossing offsets the $O(1/X)$ mean change vanishes relative to $\sigma_0$ and one may subtract the known homogeneous means instead.

**The sign of the change.** Put $Q_1=4(z^2-y^2)$ and use gains $1,Q_1$ under the perturbation $bQ_1/X$. A transverse exchange preserves the ordinary reading and reverses the signed gain. In particular no observation of the ordinary scalar alone distinguishes $b$ from $-b$, even at finite density. With both readings the limiting covariance in units of $\sigma_0^2$ is
$$
 \int Q_1 e^{\gamma b Q_1/2}\,d\nu
 =(\gamma b/2)\int Q_1^2\,d\nu+O(b^3).
$$
It has the sign of $b$ for $b\ne0$. The ordinary variance ratio changes only by $(\gamma b)^2\int Q_1^2\,d\nu/8+O(b^4)$ above one. These expansions in $b$ are for the limiting response.

There is even a one-sample test at a fixed crossing offset. Subtract the two homogeneous means and take the sign of the product of the two residuals as the guess for the sign of $b$. The limiting probability of a correct guess for $b\ne0$ is
$$
 \tfrac12+\pi^{-1}\arcsin|r_b|,\qquad
 r_b=\frac{\Sigma_b(1,Q_1)}{\sqrt{\Sigma_b(1,1)\Sigma_b(Q_1,Q_1)}} .
$$
Indeed the two limiting components after scaling are projections of an isotropic standard normal pair onto unit vectors at angle $\arccos r_b$. The angle of the pair is uniform, and the separating axes have zero Gaussian probability. The correlation magnitude is strictly below one by strict Cauchy–Schwarz. The test assumes the nominal means are known. It is a limiting advantage over guessing, without a finite-density guarantee.

**An unknown transverse axis.** Add the gain $Q_2=8yz$ and allow $m=1+(\theta_1 Q_1+\theta_2 Q_2)/X$. With $q=(Q_1,Q_2)$ and $t=\gamma\theta/2$, the two ratios of cross covariances with gain one to the variance of gain one give
$$
 \nabla_t\log\int e^{t\cdot q}\,d\nu .
$$
The Hessian is the covariance matrix of $q$ under the exponentially tilted probability. It is positive definite because a nonzero linear combination of $Q_1,Q_2$ cannot be constant on the open square. Integrating the Hessian on a segment proves injectivity. Thus the limiting **population** covariances identify both coefficients, without needing the overall noise normalisation. For $\theta\ne0$ the positive axis makes angle $\tfrac12\operatorname{atan2}(\theta_2,\theta_1)$ from $z$ towards $y$ modulo $\pi$. The square pulse is not rotationally invariant. Invert the two ratios using its actual weight before taking the angle. Estimating these covariances would require replication or additional information.

For an exactly centred sign test throughout the logarithmic band, see [the mirrored design](READOUT.md). It needs neither a separate sample nor the nominal mean.

## Checks

Separate AI readers checked the frozen column and the reversed terminal operation, the projected convolution with signed changes, the normal comparison and the decision bounds. A blind derivation starting with the column estimates recovered the exponential and its factor of one half. The [numerical checks](check_response.py) compare two integrations of the limit, not finite-sample simulations. No outside specialist has verified these arguments.

## What remains open

No rate in the projected local limit here gives a usable error bar for a finite sprinkling. The proof does not treat the different transverse localisation of a quartic pulse, stability of inversion from a finite number of noisy repetitions, or a general time-dependent density. The [smooth space-time extension](BULK.md) now treats the last question in the same cube band. It describes a prescribed Poisson model and is not an observational prediction for gravitational waves.
