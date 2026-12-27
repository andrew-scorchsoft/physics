# What can a wave detect between two unchanged windows?

G21 · D87 · 27 December 2026 · Working extension of [RESPONSE](RESPONSE.md) · [Prior work](PRIOR87.md)

The endpoints can themselves reveal which intensity generated a sample. Here is a way to remove that information **exactly** without losing the limiting wave signal. It also shows which changes of the interior the leading covariance cannot distinguish.

## 1. The segment rule

Keep the cube, nominal count coefficients, normalisation, finite family of fixed smooth transverse gains and logarithmic band of RESPONSE. Use laboratory coordinates in window units, with centres $(0,0,0,0)$ and $(R,R,0,0)$. Let $G$ be a fixed real smooth function on a neighbourhood of the compact causal hull including both windows. Change the intensity to $\rho m$, $m=1+bG/X$, with the coefficient $b=b_T$ tending to a finite limit $b_\infty$. Positivity holds eventually. Put
$$
 \begin{split}
 P_\zeta(a)&=(-1/2+(R+1)a,\;1/2+(R-1)a,\;\zeta),\\
 \overline G(\zeta)&=\int_0^1 G(P_\zeta(a))\,da,\qquad \zeta=(y,z).
 \end{split}
$$
Then $|\mathbb E S_b(f)-\mathbb E S_0(f)|=O(|b_T|/X)$ and the vector of centred readings in units of the homogeneous standard deviation $\sigma_0$ with gain one converges to a centred normal vector with covariance
$$
 \Sigma_b(f,h)=\int f h\,\exp(\gamma b_\infty\overline G/2)\,d\nu,
 \qquad d\nu=p^4\,d^2\zeta/\int p^4,\qquad \gamma=2\sqrt R\,\lambda_* .
$$
The covariances themselves converge. As in RESPONSE, centring at the homogeneous mean is allowed at a fixed crossing offset. The averaging segment is **timelike** of proper length $2\sqrt R$. It joins the two extremal corners in time and longitudinal position for each transverse point. The centre-to-centre separation is null. This is a statement about weighted fluctuations in the inverse, not a trajectory of the mean field.

## 2. Smoothness of the average over a shrinking diamond

Extend $G$ smoothly with compact support, and express it in the fixed boosted coordinates divided by $T$, including the translation of origin. Call that function $g$. For rescaled tips $y,v$ (now four-vectors) let $w=v-y$, $c=(v+y)/2$, $\eta=\operatorname{diag}(1,-1,-1,-1)$ and $M=ww^\top-(w^\top\eta w)\eta$. For a timelike $w$, $M$ is positive semidefinite as a Euclidean matrix. Indeed, it is the sum of outer products of the three boosted rest spatial axes multiplied by the squared proper length.

For a uniform point in the centred unit diamond let $t$ have density proportional to $r(t)^3$, $r(t)=1/2-|t|$ on $[-1/2,1/2]$. Given $t$, its spatial position is uniform in the ball of radius $r(t)$. One component divided by $r(t)$ has density $3(1-u^2)/4$ on $[-1,1]$. After dilation, boost and translation, the diamond average of $e^{i\xi\cdot x}$ is therefore
$$
 \mathbb E_t\,e^{i\xi\cdot(c+tw)}
 H\big(r(t)^2\xi^\top M\xi\big),\qquad
 H(s)=\int_{-1}^1\tfrac34(1-u^2)\cos(u\sqrt s)\,du .
$$
The dot in the Fourier phase is Euclidean. All derivatives of $H$ are bounded on $s\ge0$, by the power series near zero and direct differentiation for $s\ge1$. Continue that series to negative $s$ and cut it off smoothly there, keeping a neighbourhood of zero unchanged. On compact tip sets each derivative of the displayed average is now bounded by a polynomial in $|\xi|$, even across the null boundary. Integrate against the rapidly decreasing Fourier transform of $g$ with its inversion constant. Multiply by identical smooth tip cutoffs equal to one near the hull. This gives a compact smooth symmetric extension $A(v,y)$, with diagonal $q(y)=A(y,y)$ equal to $g(y)$ on the hull. Symmetry follows from the even law of $t$. This argument avoids differentiating a singular boost at null separation.

In [QUADRUPOLE §§1–3](QUADRUPOLE.md) use this $A$ in rescaled tips and $m=1+(b/X)q$. Fourier inversion in the eight variables supplies separated phases. Their coefficient measure has every fixed polynomial moment finite in total variation. For $A^n$ the corresponding weighted bound is at most $C_j^n$ by convolution with a submultiplicative weight. The modulation, evaluation, derivative and reverse-time estimates there thus integrate absolutely. In particular the diagonal cancellation $m/(1+(b/X)A(y,y))=1$ is exact. This proves the mean bound and supplies all perturbed operator estimates used by [COLUMNS](COLUMNS.md), including for a translated starting point. The column proof itself uses only these weighted Fourier bounds, the diagonal and fixed-scale smoothness. Its signed first-order displacement density now carries $q$ at the entire starting event. Consequently RESPONSE §§2–3, through its summable bound (8), apply unchanged. Endpoint estimates use the same pulses. All extensions agree with the model at every relevant vertex and diamond.

## 3. Where the changed steps fall

Use the notation of [RESPONSE §4](RESPONSE.md#4-sum-the-paths-at-a-fixed-transverse-position). For a fixed number $r$ of changes let $d$ be the number of homogeneous increments and $j=d+r$. Make the same truncations to changed steps of length at most $KL$ and $|d-u/\mu_L|\le H\sqrt X$. Their errors vanish in the same order of limits by (7)–(8). Here $u/X\to D=2\sqrt R$, $d/X\to\gamma$, $\mu_L$ is the mean step time in units of $L$ and $\mu_L d/X\to D$.

The two longitudinal coordinates of each tilted endpoint concentrate at their respective corners in window units. This follows from [PROFILE §2](PROFILE.md) or by comparing an exponential penalty for any fixed distance from a face with the subexponential normalisation. The two end displacements divided by $T$ tend to zero. Bound (8) permits these restrictions before taking the central limit.

Repeat the two-list maximal estimate of RESPONSE for **all four** coordinates of unchanged steps, subtracting $(\mu_L,0,0,0)$ in boosted $L$ units. The spatial means vanish by symmetry. The cone and the exponential time bound give uniformly bounded second moments. In each list the probability of a centred partial sum longer than $\delta X$ is $O(d/(\delta X)^2)$. Use the other list's projected density bound $C/d$ at every shifted target. The bad contribution after summing the $O_H(\sqrt X)$ orders is $O_H(\sqrt X/(\delta X)^2)=o(X^{-1/2})$ in these units, including the bounded fixed-$r$ placement weight. The argument estimates densities and never divides by the probability of an exact endpoint.

On the good set the start of step $i$ differs from the start of the central path plus $(i-1)\mu_L$ in boosted time by at most $2\delta X+O_r(K+1)$ in four-vector norm in $L$ units. There are at most $r$ omitted drift terms. Divide by $X$, return by the fixed inverse boost, and let $\delta$ decrease to zero. The boosted time axis joins the two tilted tips. Thus uniformly over placements the factor at step $i$ can be replaced in the weighted integral by $G(P_\zeta((i-1)/j))$. The same continuity estimate replaces the receiver's transverse argument by $\zeta$. Bounded smooth extensions control the differences at the support boundary.

After these replacements the displacement convolution is common to all placements. For $F_\zeta(a)=G(P_\zeta(a))$ the remaining multiplier is
$$
 (b/X)^r\!\!\!\sum_{0\le i_1<\cdots<i_r<j}
 \prod_{\ell=1}^r F_\zeta(i_\ell/j)
 \ \longrightarrow\
 \frac{(\gamma b_\infty)^r}{r!}\,\overline G(\zeta)^r .
$$
Indeed the ordered sum equals $1/r!$ times the unrestricted product sum after removing repeats, which cost $O_r(j^{r-1})$ for $r\ge1$. The Riemann sums converge uniformly in $\zeta$. The common convolution supplies $2^{-r}$ from the signed masses by RESPONSE §4. Its fixed-$r$ limit follows for all three second moments with $Q$ replaced by $\overline G$. Bound (8) sums them and gives the same relative mean-square comparison. [NORMAL_RESPONSE](NORMAL_RESPONSE.md) allows every deterministic $m=1+O(1/X)$ on the box. Apply it to the comparison kernel, then polarise and take linear combinations as in RESPONSE §5. This proves the claim.

## 4. Two experiments with exactly unchanged endpoints

Let $Q=4(z^2-y^2)$ and choose a nonnegative smooth bump $\psi$ compactly supported in $(1/2,R-1/2)$, of integral one.

* For $G=(R+1)\psi(t)Q$, both signs have exactly homogeneous point processes in both windows. Even a joint observer of all endpoint coordinates has success $1/2$ with equal priors. Yet $\overline G=Q$. The inversion symmetry centres the odd readouts exactly. Their limiting success in [READOUT](READOUT.md) and the fixed positive noise comparison in [NOISE87](NOISE87.md) carry over without change. Concentrating the perturbation in the gap raises its required peak. Check positivity again before any finite run.
* For $G=\psi'(t)Q$, both windows still agree but $\overline G=0$. The leading centred covariance is homogeneous for every fixed gain. At a fixed crossing offset, fixed nondegenerate Gaussian output noise makes the two sign laws converge in total variation to the same law by the smoothing argument in NOISE87. This conclusion does not give a rate or rule out a finer noiseless statistic.

These examples separate the existence of a propagation effect from its longitudinal localisation. The limiting covariance sees segment averages. Many distinct profiles share those averages. The discontinuous outside-windows control of [the finite test](FINITE87.md) is a different intensity and is not covered by this smooth theorem.

## Review and scope

A separate AI reviewer checked the Fourier extension, reverse-time estimates and projected maximal inequality. A second derivation given only the smooth-profile question and earlier papers recovered the same segment and coefficient by spherical integration and ordered insertion times. These checks rely on the existing homogeneous estimates. No independent specialist has verified them. The first correction for profiles of zero segment average remains open.
