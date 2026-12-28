# How much sampling noise reaches the timing estimate?

D105 · 27 December 2026 · [Sampling theorem](SAMPLING105.md) · [Offset proof](SCAN105.md) · [Code](check_design105.py)

These are **limiting design constants**, computed by quadrature. No simulations of the full inverse at these sample sizes were run. Both the finite bias constant and the onset of the normal approximation are unknown. The earlier pixel data concern a different experiment.

Let $N$ count all independent Poisson realisations, including references. Send $N/X^2\to C>0$ with equal group sizes. Different settings and their references use independent groups unless a common reference is specified. Measure simultaneous gains on the same realisation. Use peak at most one for each and independent additive Gaussian errors with known physical variance and standard deviation tending to $\tau$ times the ordinary homogeneous standard deviation at that separation. Use the actual sample means and the de-noised homogeneous divisor of [SAMPLING105](SAMPLING105.md). Equal relative noise at different separations may require different apparatus settings.

## Two known alternatives

Use Figure 6, $R=4$, $a_0=b^2\int H^2=1$, $d_1=0.5$, $d_2=1.11$, $h=d_2^2-d_1^2$. Assume the two alternative limiting means of each statistic are known. Compare the statistic with their midpoint. If the limiting difference is $\Delta$ and the error variance $V/C$, the limiting probability of a correct decision under **either** alternative is $\Phi(|\Delta|\sqrt C/(2\sqrt V))$. These designs use the whole centred reading, without any knowledge of the true mean of the raw signal.

For a single turned pose split $N$ equally between the unknown history and a homogeneous reference. Use the notation of [SCAN105](SCAN105.md) and $q=z^2$.

* For the corrected variance, $V=8(1+\tau^2)^2$. [TURN103](TURN103.md) gives $|\Delta|\ge0.3461\alpha h/16$, a very conservative bound. For the specific bump $\varphi(r)\propto\exp(1-1/(1-(r/0.22)^2))$ inside its support and zero outside, the actual gap is about $-0.52550$ (farther minus nearer). To reproduce this use the difference of the fourth time moments $h(d_1^2+d_2^2+6\rho^2)$ after normalisation, where $\rho^2=\int r^2(\varphi')^2/\int(\varphi')^2$. The changes of the other two integrals in the constant term are $hP_0$ and $-2(d_2-d_1)M^2$ from TURN103.
* For the covariance with $k=(q-\mu)/(1/4-\mu)$, $V=4(1+\tau^2)(\langle k^2\rangle+\tau^2)$ and $\Delta=2\alpha Bu h\langle qk\rangle\simeq0.00114552$. The ordinary and centred channel have zero leading covariance.
* For the five-setting scan use the estimator of $a_2$ below, with $\Delta=h$. We still count all six groups, including the reference and the setting needed only for $a_0$.

With $\tau=0.01$, the values of $C$ rounded **up** for at least 95% limiting accuracy are 314 for the specified bump and ordinary variance, 86,782 for the centred gain, and 166 for the scan. Using only the all-shape scalar bound would give 189,044 as a sufficient multiplier. The much lower actual scalar cost illustrates why a sufficient bound does not determine which measurement is best. The scan samples a wider region. A known alternative is a different inference problem from estimating the duration of an unspecified pulse.

## Two unknown moments

Let $V/C$ now denote the limiting covariance of the estimates of $(a_0,a_2)$.

**One separation.** Use (2) of SCAN105 at $R=4$, $l=1/2$, $v=1$, $t\simeq0.79474718$. Take five independent signal groups and one common homogeneous group. In the scan's two linear forms use vectors in the order $x(0),x(\sqrt l),x(1),y(0),y(\sqrt t),h$, where $h$ now denotes the reference. The rows for $D_x(l),D_x(v),D_y(t)$ in scaled units are the respective differences of basis vectors divided by $\alpha l,\alpha v,\alpha t$. Combine by (2) to form the matrix $W$. Every row sums to zero, so the common subtracted reference cancels and only calibrates the divisor. By the joint sampling law
$$
 V=12(1+\tau^2)^2 WW^\top .
$$
The rows are orthogonal for $l=v/2$. An analysis using independent errors for repeated appearances of the same variance would miss this. Dropping the calibration group for a pure ratio changes the 12 to 10 when the five groups divide the whole budget. The table keeps the reference.

**Two separations.** Take the original [six quantities](TWO103.md), powers $k_j=(4q)^j$ through degree three at $R_*$ and degree one at $R=4$. Each pose uses its own signal and reference groups, four groups in all. For each pose write $m_i=\langle k_j q^i\rangle$ in row $j$. In columns $a_0,a_2,p_0,bM$ and two independent intercepts, the row has first four entries
$$
 (-\alpha B m_2,\ 2\alpha Bu m_1,\ 4\alpha e w m_1,\
 -16jR m_0/(R+1)^2)
$$
and $m_0$ for that pose's intercept, zero for the other. This uses $z\partial_z k_j=2j k_j$ and $I=-2M/(R+1)^2$. Treating the two intercepts as free gives the same $a_0,a_2$ as solving for the other two moments afterwards. Let $W$ be the first two rows of the inverse. In each pose form $G_{ij}=\langle k_i k_j\rangle+\tau^2\delta_{ij}$. The block of the input error matrix is $8(G_{00}G_{ij}+G_{0i}G_{0j})$. Multiply the block-diagonal matrix on the left and right by $W,W^\top$ respectively to obtain $V$.

| Design | $\tau$ | $\sqrt{V_{00}}$ | $\sqrt{V_{22}}$ | $C$ for a marginal 95% half-width of 0.1 on $a_2$ |
|---|---:|---:|---:|---:|
| Scan | 0 | 6.381 | 3.842 | 5,671 |
| Six quantities | 0 | 31,823 | 804.8 | $2.49\times10^8$ |
| Scan | 0.01 | 6.381 | 3.843 | 5,672 |
| Six quantities | 0.01 | 663,980 | 16,279 | $1.02\times10^{11}$ |

Values are approximate. The last column uses $C=z_{0.975}^2 V_{22}/0.1^2$ with $z_p=\Phi^{-1}(p)$. The comparison concerns these designs. The second measures more quantities and permits every gain at one pose to share the same realisation. The scan requires transverse travel up to one window width, hence samples different values of the spatial polynomial. No optimality or apparatus-independent advantage follows. Changing coordinates after acquisition cannot change the propagated error.

## Squared duration when the energy is unknown

The moment ratio can have very long tails. For a proposed $r\in[0,2.25]$, keep it in a 95% limiting confidence set if
$$
 |\widehat a_2-r\widehat a_0|\le z_{0.975}
 \sqrt{(V_{22}-2rV_{02}+r^2V_{00})/C}.
$$
This is the usual [Fieller inversion](https://arxiv.org/pdf/0710.2024), applied to the two noisy moments. A set containing the whole physical interval is uninformative. A near-zero denominator is a reason to report uncertainty.

For a conservative planning example suppose $a_0\ge1$. With limiting probability at least 95%, both moment errors are within $z_{0.9875}\sqrt{V_{jj}/C}$ by a union bound. On that event the fitted denominator is positive and the absolute ratio error is at most 0.1 if
$$
 \sqrt C > z_{0.9875}(\sqrt{V_{22}}+2.35\sqrt{V_{00}})/0.1.
$$
Thus $C=178{,}294$ suffices for the scan with $\tau=0.01$ **pointwise** in this class. With a smaller known energy floor divide this multiplier by its square. In contrast to the 5,672 figure, this covers the unknown denominator too. Neither number authorises a confidence claim at a prescribed finite $X$. See [the impossibility result](LIMIT105.md).

## Reproduction

Run `python check_design105.py` here. The code checks direct aperture integrals before differencing, the two reconstruction matrices, two Gauss orders and midpoint quadrature. [Independent check](REFDESIGN105.md). Quantitative convergence for a fixed derivative budget and optimal designs at fixed accessible volume remain open.
