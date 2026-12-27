# Sampling the first covariance correction on the full inverse

D105 · 27 December 2026 · [Prior work and failure tests](PRIOR105.md) · [Population contrast](TURN103.md) · [Two separations](TWO103.md)

The population contrast is of order $1/X$ in homogeneous variance units. A Gaussian limit for one reading does not justify a sample covariance calculation on order $X^2$ independent realisations. Extremely rare readings might change the answer. We control that possibility by approximating the **centred random variable** to root mean square order $1/X$ with another variable whose fourth moments converge. We do not assume convergence of fourth moments of the full inverse.

## 1. Experiment and claim

Use the cube and logarithmic band of [BULK](BULK.md), with fixed smooth profiles and bounded perturbation coefficient as there. Assume the line averages vanish on the aperture, as in the centred axial views in [TURN103](TURN103.md). At one pose take fixed smooth gains $f_0=1,f_1,\ldots,f_{d-1}$. On one realisation measure all gains together. Use independent realisations within and between the perturbed group $g=p$ and homogeneous reference group $g=h$, and independently at different poses. Keep a common $X$ across groups. Each pose uses its own true homogeneous ordinary variance $\sigma_0^2>0$.

Let $C_g$ be the population covariance matrix before electronics, in physical units. Add independent centred Gaussian errors of known physical variances $d_{gi}^2$ across gains and samples. Assume $d_{gi}/\sigma_0\to\tau_{gi}<\infty$. This is a restriction on noise relative to each pose's signal. Fixed physical noise need not satisfy it on the whole logarithmic band. Use the sample covariance with divisor $n_g-1$ and separate sample means in each group, subtracting $\operatorname{diag}(d_{gi}^2)$ to give $\widehat C_g$. Define
$$
 B_X=\frac{X(C_{p}-C_h)}{\sigma_0^2},\qquad
 \widehat B=\frac{X(\widehat C_{p}-\widehat C_h)}{\widehat C_{h,00}} .
$$
Report a failed calibration if the divisor is nonpositive. Assume $B_X=B+o(1)$ from the deterministic first-correction calculation. All sampling assertions are conditional on the earlier G21 estimates cited below.

If $n_g/X^2\to c_g\in(0,\infty)$, calibration succeeds with probability tending to one and
$$
 \widehat B-B\ \Longrightarrow\ \mathcal N(0,V),\qquad
 V_{ij,kl}=\sum_{g\in\{p,h\}}\frac{
 \Sigma_{g,ik}\Sigma_{g,jl}+\Sigma_{g,il}\Sigma_{g,jk}}{c_g},
 \quad
 \Sigma_{g,ij}=\int f_i f_j\,d\nu+\mathbf1_{i=j}\tau_{gi}^2 . \tag{1}
$$
The normal law is on entries of a symmetric matrix and may be singular. The expression for ordinary-to-gain covariances is $V_{0i,0j}=\sum_g(\Sigma_{g,00}\Sigma_{g,ij}+\Sigma_{g,0i}\Sigma_{g,0j})/c_g$. A separate pose contributes an independent block. A shared group must be used only once, carrying its covariance through all subsequent contrasts.

Thus a fixed multiple of $X^2$ gives a **non-vanishing** limiting sampling error, adjustable by the multiplier. If all $n_g/X^2\to\infty$, then $\widehat B\to B$ in probability. These are pointwise sufficiency statements for this estimator. They supply neither a universal lower bound on samples nor a numerical onset of the asymptotics. In particular a ratio of recovered moments need not be Gaussian at fixed $c_g$.

## 2. A sharper approximation of the random reading

Here $L$ denotes the smearing parameter of [REDUCTION](REDUCTION.md), not the laboratory time span in TURN103. Write $\epsilon=L^{-2}$, $D=2\sqrt R$, $\alpha=\kappa T^{-6}L^4e^{\lambda_L DX}$, $\mathcal V=\sigma_0^2/\alpha^2=L^{2+o(1)}$ by [RESPONSE (6)](RESPONSE.md) and [LOCATION](LOCATION.md). The intensity is $\epsilon^{-1}m$ in boosted smearing units with $m=1+sG$, $s=b_T/X$. For each gain, on the same sample, we will obtain
$$
 Y=\frac{S-\mathbb ES}{\sigma_0}=U+E,\qquad
 \|E\|_2=O(X^{-1}). \tag{2}
$$
The error is centred. Independent electronics in these units will later be added to $U$.

Start with the ordered integral [RESPONSE (3)](RESPONSE.md#2-retain-the-full-signed-endpoints), against $M_m=\epsilon(N_m-\epsilon^{-1}m\,dx)$, divided by $\sqrt{\mathcal V}$ and multiplied by the sign of $\alpha$. The discarded terms in the full inverse have smaller root mean square than every inverse power of $X$ in these units by [EVEN91 §2](EVEN91.md#2-keep-the-ends-of-the-sampled-inverse). Define $U$ by keeping the **nominal signed** endpoints $A,B_f$ including both count terms, and replacing each interior column starting at $y$ by
$$
 R^{\rm f}_{s,y}(w)=e^{-\lambda_L w^0/L}\,r(m(y)^{1/4}w).
$$
Include also the order-three term with the empty interior product. All marks still use $M_m$. This differs from the surrogate used for weak convergence in RESPONSE. We need a bound on the shape error of each column, even when its norm is nearly correct.

Here are details of (2).

* The order-three term costs a superpolynomially small relative second moment by the half-damping estimate in [NORMAL_RESPONSE §1](NORMAL_RESPONSE.md#1-adjust-the-damping-before-iterating). Its mark factors have only bounded changes. For higher orders, restrict the number $j$ of interior columns to $cX\le j\le CX$ for sufficiently small $c$ and large $C$. For either type of column the squared displacement measure $\epsilon m(y)R_y(w)^2\,dw$ differs from the nominal $a=\epsilon\mathcal R^2$ by a displacement majorant of exponentially weighted mass $O(X^{-1})$ by [COLUMNS (1)](COLUMNS.md#1-column-estimate) and Cauchy–Schwarz. Thus [RESPONSE §3](RESPONSE.md#3-control-the-error-relative-to-the-small-overlap) gives exponentially small order tails for each integral. The endpoint estimates there include the density factors at the three remaining marks. In particular one can drop the tails separately before telescoping.
* Changing the two endpoints to their nominal versions costs relative squared norm $O(X^{-2})$. For each endpoint difference use both bounds in [COLUMNS (8)](COLUMNS.md#4-bounds-at-both-ends), gaining $O(1/X)$ in the unsquared norms. Apply the projected sum [RESPONSE (8)](RESPONSE.md) to the other factors. This is a bound on the squared difference of endpoint kernels, not a difference of variances. For an interior-only change the ends also agree exactly on the restricted face region of EVEN91.
* Telescope the product of $j$ columns in each remaining kernel. At the distinguished position [COLUMNS (1)](COLUMNS.md) gives
$$
 \epsilon\int e^{c_1 w^0/L}\sup_y m(y)
 |R_{s,y}(w)-R^{\rm f}_{s,y}(w)|^2\,dw
 \le C_1 (|s|/X+|s|^2)^2=O(X^{-4})
$$
for some $c_1>0$. Bound the square of the telescoping sum by $j$ times the sum of squares. In each square all other columns have the common positive majorant $a+h$, where $h$ has weighted mass $O(X^{-1})$. Summing the distinguished insertion over every position and the central orders costs $O(X^{-3})$ relative to $\mathcal V$ by [EVEN91 §3](EVEN91.md#3-a-bound-for-inserted-steps-and-partial-sums). Explicitly, with $r$ other insertions one has at most $(CX)^{r+1}/r!$ placements against $O(X^{-4})(C'/X)^r$ in displacement masses. When at least half the steps are unchanged, the projected density sum still costs $O(L^{-2}X^{-1/2})$ uniformly in the displacement shift, cancelling the same overlap factor in the normalisation. With fewer unchanged steps the binomial tail beats every polynomial even with the endpoint supremum bound. The extra $j\le CX$ from squaring leaves $O(X^{-2})$. Orthogonality between orders now proves (2).

## 3. Fourth moments of the frozen integral

For any fixed real linear combination of gains, use the corresponding combined $B_f$. Increase the damping parameter from $\lambda_L$ to $\lambda_L+a_*/X$ for a sufficiently large constant $a_*$. Every ordered kernel, including order three, is multiplied by $e^{-a_*D}$ because all dampings telescope. Restore that constant in normalisation. As in [NORMAL_RESPONSE §2](NORMAL_RESPONSE.md#2-use-a-common-compensated-noise), pass to $dM^\circ=m^{-1/2}dM_m$. The three kernels in the recursion [GAUSSIAN (2)](GAUSSIAN.md) become
$$
 \sqrt{m(z)}A(z,x),\quad
 \sqrt{m(z)} R^{\rm f}_{s,z}(x-z),\quad
 \sqrt{m(q)m(p)}B_f(q,p),
$$
respectively, at the increased damping. In particular every mark has exactly one factor $\sqrt m$.

The radial bound in [REDUCTION](REDUCTION.md#the-two-endpoint-kernels) persists for the frozen visit since $m$ stays in a compact positive interval and dilation changes squared proper time by $\sqrt{m(z)}$. This gives the same common envelope of [GAUSSIAN §2](GAUSSIAN.md#2-the-envelope-at-the-two-ends) up to constants and keeps the visit uniformly bounded. The positive kernel $K(x,z)=\epsilon m(z)R^{\rm f}_{s,z}(x-z)^2$ has row and column integrals at most
$$
 \beta^2(\lambda_L+a_*/X)+C/X\le 1-c_2/X .
$$
Indeed the weighted displacement bound above controls the supremum over starts before integration, also for a fixed arrival. Its constant is uniform on a fixed compact damping interval around $\lambda_*$. Use $\beta^2(\lambda)=\lambda_*^2/\lambda^2+O(L^{-1})$, $\lambda_L-\lambda_*=O(X^{-2})$, then choose $a_*$ large enough. Also $\sup K=O(L^{-2})$. These are the row, column and supremum bounds needed for the non-translation-invariant proof in NORMAL_RESPONSE. Its weighted square estimate uses only this common envelope, the isometry and bounded inverse intensity.

Let $M_t$ be the last compensated integral up to time $t$, normalised as in (2), with terminal value $U$. Write $Q$ for its continuous predictable bracket and use a subscript $*$ for terminal values. By NORMAL_RESPONSE the unnormalised bracket variance is $O(L^{2+o(1)})$, and the expected sum of fourth powers of jumps after normalisation is $O(L^{-6+o(1)})$. Since $\mathcal V=L^{2+o(1)}$ and (2) transfers the leading covariance from [BULK](BULK.md), we have
$$
 Q_*\longrightarrow v=\int f^2\,d\nu\quad\text{in }L^2,
 \qquad J_4=\mathbb E\sum_t(\Delta M_t)^4\longrightarrow0.
$$
By [GAUSSIAN (5)](GAUSSIAN.md#3-a-fourth-moment-estimate-for-compensated-integrals) with the bounded intensity correction, $\mathbb E U^4=O(1)$. We need the limit as well.

Put $H=M^2-Q$. This is a martingale by the compensated square identity. Integration by parts and continuity of $Q$ give
$$
 I:=\mathbb E\int M_{t-}^2\,dQ_t
   =\tfrac12\mathbb E Q_*^2+\mathbb E[H_* Q_*]
   \ \longrightarrow\ \tfrac12 v^2 .
$$
Indeed $\mathbb E H_*=0$, $\|H_*\|_2=O(1)$ and $\|Q_*-v\|_2\to0$. At each fixed $X$ the ordered integral construction in GAUSSIAN §1 bounds all needed moments by Poisson exponential moments, so the predictable integral of $Q$ against $H$ has mean zero. The jump expansion of $M^4$ has zero-mean linear term. Its quadratic term has expectation $6I$ by compensation. The absolute expected cubic contribution is at most $4\sqrt{I J_4}$ by Cauchy–Schwarz over jumps, and the fourth contributes $J_4$. Consequently
$$
 \mathbb E U^4\longrightarrow 3v^2. \tag{3}
$$
Equation (2) and BULK already give $U\Rightarrow N(0,v)$, including $v=0$. Hence (3) implies uniform integrability of the fourth powers along each sequence. Polarisation gives convergence of all mixed fourth moments. Adding the centred independent Gaussian electronics to $U$ preserves these statements with the corresponding variance added. From now on $Y$ and $U$ include that noise.

## 4. Transfer to sample covariances

For a group of $n$ independent realisations let $P_n$ denote their average, $P$ expectation, and use $Y_i,U_i,E_i$ for gain coordinates. With $n/X^2\to c>0$, the triangular array of products $U_i U_j$ has uniformly integrable squares by (3) and $2U_i^2U_j^2\le U_i^4+U_j^4$. Thus the Lindeberg condition holds for every fixed linear combination of their centred products. Their limiting covariance follows from Gaussian fourth moments, giving
$$
 \sqrt n(P_n-P)(U_iU_j)\ \Longrightarrow\ Z_{ij},
 \qquad \operatorname{Cov}(Z_{ij},Z_{kl})=\Sigma_{ik}\Sigma_{jl}+\Sigma_{il}\Sigma_{jk}
$$
jointly, with centred normal $Z$.

To replace $U$ by $Y$ compare **centred products**. The term $(P_n-P)(E_iE_j)$ is $O_{L^1}(X^{-2})$ by (2). For $U_iE_j$, the part with $|U_i|\le\sqrt X$ has second moment at most $X\mathbb E E_j^2=O(1/X)$, so its centred average has standard deviation $O((nX)^{-1/2})$. The tail has absolute mean at most
$$
 \|E_j\|_2\left(\mathbb E U_i^4/X\right)^{1/2}=O(X^{-3/2}).
$$
The same bounds apply with $i,j$ exchanged. This makes every centred replacement error $o_P(1/X)$, even though the **expectation** of a mixed term could be of order $1/X$. The proof never replaces the true deterministic first correction by the frozen one. Subtracting products of sample means and using divisor $n-1$ change the centred estimate by $O_P(1/n)$ since each centred coordinate has bounded second moment.

Set $D_g=(\widehat C_g-C_g)/\sigma_0^2$ and $e=D_{h,00}$. Subtracting known electronic variances leaves the preceding fluctuations unchanged. The exact calibration identity is
$$
 \widehat B-B_X=
 \frac{X(D_{p}-D_h)-B_X e}{1+e}. \tag{4}
$$
The same reference errors occur in both numerator and divisor. In particular, if the ordinary variance is a response entry, its reference fluctuation in the numerator of (4) has coefficient $-X-B_{X,00}$. Since $e=O_P(1/X)$ and $B_X=O(1)$, the extra divisor term vanishes at this accuracy. Independent group limits give (1). If $n_g/X^2\to\infty$, the centred frozen average is $O_P(n_g^{-1/2})$ and the previous remainder bounds still give $o_P(1/X)$, proving consistency.

## 5. A finite bound conditional on moment and bias budgets

At a particular $X$, suppose each gain in a group satisfies $\|U_i\|_4\le a$ and $\|E_i\|_2\le r$, including electronics in $U$. Define
$$
 F(n,a,r)=\frac{n}{n-1}\left[
 \frac{a^2}{\sqrt n}+\frac{4\sqrt2\,ar}{n^{1/4}}+2r^2+
 \frac{2(a+r)^2}{n}\right].
$$
Then $\mathbb E|D_{g,ij}|\le F(n_g,a_g,r_g)=F_g$. Indeed the frozen contribution costs at most $a^2/\sqrt n$ by variance. A mixed term split at $|U_i|\le t$ costs at most $tr/\sqrt n+2a^2r/t$ in centred mean absolute error. Use $t=\sqrt2\,a n^{1/4}$ for each mixed term, omitting them if $a=0$. The residual pair costs at most $2r^2$. The sample-mean product and the correction of the population covariance from divisor $n-1$ cost at most $(a+r)^2/n$ each inside the bracket.

For a predetermined linear functional $l$ on the measured entries, write $\|l\|_1$ for the sum of absolute coefficients. Suppose $|l(B_X-B)|\le\eta$ and $|l(B_X)|\le b_0$. For $0<d<1$, $t>0$, Markov's inequality and (4) bound the probability of failed calibration **or** $|l(\widehat B-B)|>\eta+t$ by
$$
 \frac{F_h}{d}+
 \frac{X\|l\|_1(F_{p}+F_h)+b_0F_h}{(1-d)t}.
$$
On $|e|\le d$ the divisor is at least $1-d$. The bound does not count denominator error as independent. It can be loose or vacuous. Sum failure probabilities over finitely many contrasts as needed. The analysis gives $a=O(1)$, $r=O(1/X)$ and $\eta=o(1)$ for a fixed profile. It does **not** provide certified numerical values at a prescribed finite $X$.

## What remains open

Can one give useful explicit values of the three budgets for a quantitatively bounded class of time profiles? Which gains minimise the limiting noise of a chosen moment under a common physical noise model? Equation (1) concerns independent samples of the random spacetime. Repeating the electronics measurement on the same realisation does not generate such samples.

