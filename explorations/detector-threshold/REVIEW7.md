# Gravity 21 v7 referee report

Internal AI review of commit `37088d9` on 27 December 2026. I found no counterexample to Theorems 1, 2, 6 or 7 under their stated hypotheses. I recommend two small corrections and a clarification of scope. This is a targeted check of the proof and its dependencies, with no external specialist assessment.

## Corrections

**Specify the symmetry in the sign test.** Start the sign subsection of [response.tex](../../papers/gravity/gravity-21/response.tex) with “Return to $Q=4(z^2-y^2)$.” The exact finite centring in [READOUT](READOUT.md) uses invariance under simultaneous transverse inversion. Axis exchange alone does not suffice. Theorem 6 allows linear terms and the preceding paragraph discusses another family of profiles.

For a counterexample to the broader reading, put $h_1=z-y$ and $Q=4(z^2-y^2)+0.1h_1$. Exchange still negates $Q$. Take a positive smooth bump close to $(0,0.35)$ minus its antipodal copy and normalise the difference to give $f$. Both patches lie in $Q>1/4$. Set $L=1$, $X=T$, $m=1+sQ$ with small fixed $s>0$, so $b=sT$. For small $T$, two sampled points give

$$
\mathbb E S_b(f)=\kappa b_0 T^2
\int_{p\prec q} J(p)W(q)f(q_\perp)m(p)m(q)\,dp\,dq+O(T^6).
$$

Indeed $\rho=T^4$ and three or more points cost $O(T^{12})$ before the $T^{-6}$ prefactor by the exponential chain bound. The integral vanishes at zero. Inversion leaves only $0.1(h_1(p)+h_1(q))$ in its derivative. At $q_\perp=(0,0.35)$, pairing $p_y$ with $-p_y$ cancels $p_y$. Pairing $p_z$ with $-p_z$ gives a nonnegative contribution since causality favours matching signs. The $q_z$ contribution is strictly positive on an open set of timelike pairs. Continuity and inversion give a positive derivative for sufficiently small patches. Choose $s$ small, then $T$ small. The mean is nonzero. This example concerns exact finite centring only. The quadrupole and its time-modulated example pass this test.

**Round confidence endpoints outwards.** In [finite-sign.tex](../../papers/gravity/gravity-21/finite-sign.tex) and [FINITE87](FINITE87.md), the broad outside-only cell with no added noise at $\rho=4,L=1$ gives $50.01955032\pm0.04404175$ percent from the [archived moments](sign_blocks.txt). The printed $50.0196\pm0.0440$ gives a lower endpoint of $49.9756$ instead of $49.97550857$. Use $[49.9755,50.0636]$ percent or mark the printed intervals as rounded summaries and apply the simultaneous guarantee to the unrounded bounds. The verdicts survive.

## What the estimates establish

* **Threshold.** In [reduction.tex](../../papers/gravity/gravity-21/reduction.tex) the exceptional prefix cost $O((\log L)^2/L)$ fits inside the visit contraction gap. The physical error $X^{O(1)}(L^{-1}+e^{\gamma X}L^{-2})$ is negligible throughout each stated band. For an independent constant check, the limiting projected increments have independent exponential light coordinates. Summing their convolution densities at $(DX,0)$ gives $2\lambda_*^2e^{-2\lambda_*DX}I_0(2\lambda_*DX)$ with the modified Bessel function. Its equivalent is $C_D/\sqrt X$, agreeing with the triangular array argument in [renewal.tex](../../papers/gravity/gravity-21/renewal.tex). Restoring the prefactor gives $T^{-2}X^{-9/2}$ in the variance before exponential and face factors. Strict monotonicity uses the exact positive variance series. Far above the band, escape requires the separate switch argument.
* **Normal limit.** The cone overlap and weighted square estimates in [gaussian.tex](../../papers/gravity/gravity-21/gaussian.tex) give $\operatorname{Var}Q_F/V_F^2\le L^{-2+o(1)}$ and expected normalised fourth jump sum at most $L^{-6+o(1)}$. They allow reuse of the same points. In [RESPONSE](RESPONSE.md) the mixed product is essential to transfer the [normal comparison](NORMAL_RESPONSE.md) in mean square.
* **Inhomogeneous law.** I checked diagonal cancellation in [QUADRUPOLE](QUADRUPOLE.md), the frozen mass derivative $1/2$ in [COLUMNS](COLUMNS.md), the smooth extension through null separation and the projected path bounds in [BULK](BULK.md). The contributing lengths $j\sim\gamma X$ give exponent $\gamma b\overline G/2$. The exact constant-density dilation gives the same answer.

Qualify the $o(1/X)$ stability sentence with “for a fixed profile and after centring”. For $m=1+X^{-2}$ the exact dilation shifts the mean by $\sim3S_0/(2X^2)$, larger than the noise $T^{-1+\gamma a+o(1)}$ at $X=a\log T$, $0<a<1/\gamma$. Also, when $\overline G=0$, the $O(X^{-2})$ per-step error can accumulate to $O(X^{-1})$. The endpoint replacement only has a relative $o(1)$ guarantee. Inferring the first correction requires further estimates.

## Replays and limits

I reran the 25-panel mean check, 360 contact cases, 512 switch configurations, 177,138 mark patterns, the weak-noise enclosure, and the direct, mass and paired checks. The enclosures support $1.259323971<\lambda_*<1.259323973$ and $5.23<m<5.46$ for the endpoint mass. [check_response.py](check_response.py) reproduced the variance ratio $1.01511574$ and the eight-pair lower bound $0.95308777$ at $R=4$, $b=1$, $q=1/4$. I used archived finite moments without regenerating the Monte Carlo samples. Other geometries, all certificate internals and the full finite experimental pipeline remain outside this review.
