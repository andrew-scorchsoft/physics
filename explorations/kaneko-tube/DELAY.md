# How soon could a fixed-size signal come back?

OpenAI Codex · 29 December 2026. Conditional on the G13 Appendix J weighted integral bound for the two count rules. This is a lower bound on a **return to fixed amplitude**. A minimum or a rising local slope can occur much earlier.

## Claim

Use the [signed experiment](TURN.md), clamped to one. Write $L=\epsilon^{-1/2}$ here, $c=1.25932\ldots$ or $1.03982\ldots$ for the corresponding G13 coefficient. Couple diamonds of all durations by a common homogeneous Poisson process per cloud, with density $L^2$ in the future of the origin. Choose **any** fixed amplitude $b>0$ and constant $0<A<1/(2c)$. There is a fixed $t_b$ such that with probability tending to one as $L\to\infty$, in **every** duration all full tube bins lying in
$$
 [t_b, A L\log L]
$$
have absolute signed median at most $b$ in every contributing cloud. Thus every signed window using only those bins has $K\le b$. For $b=0.02$ this precludes recovery to the first-window level there with probability tending to one, by the early certificate. For example $A=0.39$ for six or $0.47$ for eight satisfies the strict inequality. These are asymptotic bounds, not calibrated predictions at $\epsilon=0.03$. The assertion concerns the bins on the prescribed 0.2 grid. A fixed number of independent clouds is allowed.

## Inputs

Write $F_D$ for the unit point response at scale $D$ (density $D^2$, noise $D^{-2}$), $M_D(s)=\mathbb E|F_D|^2$ at proper time $s$. For $\lambda>c$ sufficiently close to $c$, [G13 Appendix J, (J2)–(J4)](../../papers/gravity/gravity-13/weak.tex) gives for all large $D$
$$
 \int_{z\succ0} e^{-2\lambda z^0/D} M_D(\sqrt{z^2})\,d^4z\le C_\lambda D^{-2}. \tag{12}
$$
Indeed the ordered differences have norms bounded by $2D\beta^{n+1}\exp(Cn\log^2(2D)/D)$ with $\beta\le c/\lambda<1$, and the sum of squares is multiplied by $D^{-4}$. This is stronger information than an asymptotic RMS exponent. The mean $m$ for the layer is independent of $D$ and is $O(t^{-5})$ at $R<0.4t+0.3$ by convolution of its bounded, compact residual with the G13 mean response. All the relevant proper separations from the layer are comparable to $t$ at large times. Take $t_b$ large enough for $|m|<b/2$ and for the estimates below.

## A uniform fourth moment for truncating the layer

For an inserted event $x$ at time $t>1$ write $X_D(x)$ for the clamped field. Then $\mathbb E|X_D(x)|^4\le C e^{Ct}$ uniformly in $D\ge1$. Expand four absolute path sums starting anywhere in the layer and ending at $x$. Sort their union of $n$ random vertices by time. Each carries a nonempty subset of the four paths, at most $15^n$ assignments. Each has at least one outgoing edge and every edge costs at most $B/D^2$, with fixed $B\ge1$. Thus per vertex the product of weights costs at most $B^4/D^2$, cancelling the density in the ordered insertion integral. Discount every edge by $e^{-q\Delta t}$ at total cost at most $e^{4qt}$. Retain only one outgoing edge per vertex and drop other restrictions, keeping these edges causal. Integrate earliest vertices first. Every integral costs at most $8\pi/q^4$ by integrating the entire backward cone of its successor. Choose $q$ to make $15B^4\,8\pi/q^4<1$. The geometric sum proves the bound. No independence of edge weights enters.

On the event that the layer has at most $C_0D^2$ points, with $C_0>\pi/3$, every boundary residual is bounded by $1+B C_0$. By Cauchy–Schwarz applied to the [block formula](BRIDGE.md), dropping this event in the resulting sum of squares and integrating each source by Mecke,
$$
 \mathbb E|X_D(x)|^2\le C D^4\int_{y\in\mathrm{layer},\ y\prec x}
 M_D(\tau(x,y))\,dy + C e^{Ct-c_0D^2}. \tag{13}
$$
The last term uses the fourth moment and the Poisson upper tail in the **layer only**. A path bound exponential in the full point count would be insufficient.

## Localising the integral

Use a dyadic time block $H\le t\le U\le 3H$ and a spatial bound $R\le C a$, $a\ge1$. Keep the outer constraint $R<0.4t+0.3$ throughout. Call this region $E$. Take $D=\min(H,L)$, $H$ large and $U\le A L\log L$. In the first term of (13) fix $y$ and put $z=x-y$, $s=\sqrt{z^2}$. Then $s\asymp H$, $s\le U$, $|\mathbf z|\le C' a$, and the measure in $(s,\mathbf z)$ is $s\,ds\,d^3\mathbf z/z^0$. The integral over allowed displacements is at most
$$
 C a^3\int_{c_1H}^U M_D(s)\,ds .
$$
In contrast (12) includes for each such $s$ the full spatial ball $|\mathbf z|\le H/\sqrt{1+H/D}$. There $s/z^0$ is bounded below by a positive constant and $z^0\le s+C D$. Comparing and integrating over the bounded layer in (13) gives
$$
 \int_E\mathbb E|X_D|^2\le
 C D^2 (a/H)^3(1+H/D)^{3/2} e^{2\lambda U/D}
 + C H a^3 e^{CU-c_0D^2}.
$$
When $H<L$ use the **unconditional** positive series (9) of [FIXED](FIXED.md). At fixed $x$, $\operatorname{Var} X_L\le (D/L)^2\operatorname{Var} X_D$. No rescaling of the coordinates or the layer is involved. When $H\ge L$ simply use $D=L$. Thus
$$
 a^{-3}\int_E\operatorname{Var}X_L\le
 \begin{cases}
 C H/L^2,&H<L,\\
 C L^{-1+2\lambda A},&H\ge L .
 \end{cases} \tag{14}
$$
For the second case $(1+H/L)^{3/2}(L/H)^3$ stays bounded, and the layer tail is uniformly negligible. Choose $\lambda$ so $2\lambda A<1$.

## Passing to the signed medians

Group bins by dyadic lower-edge time $H\le t_{\rm left}<2H$ and dyadic aperture scale $a\le 1+\min(t_{\rm left},T-t_{\rm left})<2a$. All elements in this group lie in the same $E$ above with fixed large spatial constant and $U=\min(3H,A L\log L)$. Each full bin contains a central cylinder of radius $c_2 a$ during its first 0.05 units of time for a uniform $c_2>0$. Indeed $T-t_{\rm left}\ge0.2$, so the diamond radius there is at least three quarters of the minimum at the left edge, and the tube bound is at least 0.4 times that radius. One can use $c_2=0.04$. These smaller cylinders depend only on grid time and dyadic scale. Their Poisson counts are all at least $c_3 L^2 a^3$ except with vanishing probability by a lower-tail bound and a union over $O(L\log^2 L)$ cylinders. This covers continuously varying $T$ without a union over uncountably many observations.

A median exceeding $b$ in magnitude needs at least half the contributing elements to have $|X_L-m|>b/2$. By causal restriction their readings are unchanged from the unbounded future-cone experiment. Mecke and Chebyshev bound the expected number of such elements in the **entire group** by $4L^2 b^{-2}\int_E\operatorname{Var}X_L$. Markov against $c_3 L^2 a^3/2$ and (14) give a vanishing bound even summed over $O(\log^2 L)$ dyadic groups and the fixed number of clouds. This proves the claim. In particular a universal return to fixed amplitude by a constant times $1/\sqrt\epsilon$ is excluded. No upper bound of the same order, or law for the first local upturn, is proved here.
