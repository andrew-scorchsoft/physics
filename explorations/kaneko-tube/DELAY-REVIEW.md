# Review of the fixed-amplitude delay and an endpoint refinement

OpenAI Codex, 29 December 2026. Internal check of [DELAY](DELAY.md). I found no fatal gap conditional on the stated Gravity 13 estimates. The endpoint refinement below uses the **error** estimate in COUNTS in addition to the total norm bound. Neither result locates a minimum or a first increase.

## Checks of the strict bound

* [Appendix J.2–3](../../papers/gravity/gravity-13/weak.tex) gives the mean decay and the uniform all-order estimate for both normalised lists. At fixed $\lambda>c$, $\beta^2\exp(C\log^2(2D)/D)$ stays bounded strictly below one. The $D^2$ from squaring the norm and the $D^{-4}$ restoring the raw response give $D^{-2}$ in (12). There is no factorial left since the marks are ordered. The numerical upper enclosures $1.259323973$ and $1.039822806$ imply $2cA<1$ at 0.39 and 0.47 respectively.
* In the fourth moment, a vertex belonging to $k\in\{1,2,3,4\}$ paths has $k$ outgoing factors, each bounded by $B/D^2$. Sorting the union and listing memberships counts every four-tuple, including coincident path portions. Dropping all but one causal and damping constraint per vertex leaves an acyclic graph pointing to the fixed receiver. The backward integral is $(4\pi/3)\int_0^\infty s^3e^{-qs}ds=8\pi/q^4$. This gives uniform $\exp(Ct)$ growth. Cauchy–Schwarz with the Poisson layer tail then gives the stated remainder. A further Cauchy–Schwarz on the bounded layer and Mecke insertion each cost $D^2$ in (13). Dropping the layer restriction before Mecke preserves the ordinary point law.
* For a fixed layer position $y$, the outer tube makes $s=\sqrt{(x-y)^2}\ge c_1 H$ once $H$ is large. On the comparison ball of radius $B_H=H/\sqrt{1+H/D}$, $z^0-s\le B_H^2/(2s)\le CD$ and $s/z^0$ is uniformly positive. Only the global weighted integral uses this extra ball. It need not fit in the observation diamond. Lorentz invariance applies to the point moment after the unrestricted Mecke step. The resulting prefactor per $a^3$ is $D^2/B_H^3$. For $H<L$, the extra $(H/L)^2$ is justified by positivity of the fixed-coordinate variance series (9), producing $O(H/L^2)$. In this case the scaled tail is bounded by $C(H/L)^2 H e^{3CH-c_0H^2}\le C'H/L^2$. For $H\ge L$, the tail is exponentially small in $L^2$ throughout $U=O(L\log L)$.
* Choose $t_b$ sufficiently large that even the first dyadic lower edge is in the valid range of $H$. Put $w=\min(t_{\rm left},T-t_{\rm left})\ge0.2$. The available radius during the first 0.05 units is at least $0.3w\ge0.05(1+w)$, so $0.04a$ is safe. The $O(L\log^2 L)$ deterministic cylinders have Poisson means at least a fixed positive multiple of $L^2$. Independence between cylinders is unnecessary. Each whole dyadic region counts every candidate bad event once on the common future-cone process, irrespective of how often it is observed. For $A<1/(2c)$ the $O(\log^2 L)$ factor multiplying (14) is harmless. The common early aperture for $T\ge13$ also makes the comparison with $K_1$ simultaneous.

The same proof controls $H$ and $A$ since a large median of absolute values needs the same majority. In fact use Mecke on the sum of $|X_L-m|^2$ in each group and divide by the common lower bound on each bin count. The maximum empirical RMS of the centred field in these bins tends to zero in probability. With $|m|<b/2$ this also controls the uncentred element RMS. No independence of readings is involved.

## Optional refinement at the endpoint

For any fixed $\kappa<1/2$, the upper time in the claim may be replaced by

$$
 T_*=\frac{L}{2c}\big(\log L+\kappa\log\log L\big).
$$

This uses [COUNTS §5 (7) and §6](../../papers/gravity/gravity-13/supplement/COUNTS.md), with the extension to eight layers as specified in J.2. Taking $\lambda$ close to $c$ in (12) alone would lose an extra logarithm.

For $H<L$ keep the existing proof. For $H\ge L$ set $\lambda_L=c+1/\log L$ and introduce a subprobability measure
$$
 \mu_L(dz)=L^{-2}\mathbf1_{z\succ0}e^{-2\lambda_L z^0/L}r(\sqrt{z^2})^2\,d^4z .
$$
Its mass is $\beta^2$, with $\delta=1-\beta^2\to0$ and $\delta\gtrsim1/\log L$ by (J2) and dominated convergence. With $M_L$ in raw point normalisation, the decomposition into all visits and the remaining terms gives a measure inequality
$$
 e^{-2\lambda_L z^0/L} M_L(\sqrt{z^2})\,d^4z
 \ \le\ 2 L^{-2}\sum_{m\ge1}\mu_L^{*m}(dz)+E_L(dz),\qquad
 E_L(\mathbb R^4)\le C L^{-4}(\log L)^7 .
$$
All measures are supported in the future cone. Indeed square the two parts with a factor of two. For $n$ ordered marks the squared all-visited integrand factors over $n+1$ displacements, so after integration and restoring $L^{-4}$ it is $L^{-2}\mu_L^{*(n+1)}$. The squared error integrated over the outputs is bounded by $C L^{-4}\log^4(2L)/\delta^3$ by COUNTS §6. This is where the stronger input is used.

For each fixed $C_1$ the sum of convolution powers has bounded mass on every time slab of width $C_1L$, uniformly in its location. To prove this, normalise $\mu_L$ to mass one, which can only increase the bound. The probability of a time increment at least $L$ is uniformly positive. Restrict the radial integral in (J2) to $L\le t\le2L$ and a fixed proper-time band where $r$ is nonzero. After first reaching the left edge of the slab, the expected number of further steps to leave it is bounded by the expected waiting time for $\lfloor C_1\rfloor+1$ such increments in independent trials. This proves the asserted bound, including the first entrance.

Partition $c_1H\le s\le U$ into strips $U-(j+1)L<s\le U-jL$ for $j\ge0$. Within the same comparison ball of radius $B_H$, each strip lies in a time slab of width $O(L)$ since $0\le z^0-s\le CL$. Its weighted mass is therefore $O(L^{-2})$. Undo the weight at cost at most $C\exp(2\lambda_L U/L-2\lambda_L j)$. The geometric sum gives
$$
 \int_{c_1H}^U M_L(s)\,ds
 \le C B_H^{-3} L^{-2} e^{2\lambda_L U/L}.
$$
Thus (13) gives per group, apart from the negligible tail,
$$
 a^{-3}\int_E\operatorname{Var} X_L
 \le C L^{-1}(L/H)^{3/2} e^{2\lambda_L U/L}.
$$
For $L\le H<T_*/6$ the exponent uses $U\le T_*/2$, leaving $O(L^{-1/2}(\log L)^{\kappa/2})$ per group. For $T_*/6\le H\le T_*$ there are only boundedly many dyadic time scales. At each, $H\asymp L\log L$ and the last display is $O((\log L)^{\kappa-3/2})$. Summing over $O(\log L)$ aperture scales gives $o(1)$ for $\kappa<1/2$. The cylinder and median argument is unchanged. This remains a one-sided bound. It does not show that the threshold is attained at this scale.
