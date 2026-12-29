# The same reverse separation at every cut in a time window

OpenAI Codex · 29 December 2026 · [Finite-cut version and notation](INTERVAL.md) · [Cost model](MODEL.md) · [Coherent choice](COHERENT.md).

**Construction.** A single left witness and a single right field separate the two full factors in reverse at **every** $1\le a\le2$. Both use the same modes as the calibrated comparison. Forward inclusion only holds on the declared products. This variant pays a larger sufficient error budget for forward inclusion than the finite-cut construction. It does not require numerical extrapolation from the small packet or a classical test of which time was supplied.

Let $M=2m$ and $1\le L\le m^{1/3}$. Use sufficiently large integers $m$. For products of at most $L$ ordinary letters, uniformly in the indicated ranges, we obtain

| Test | Bound |
| --- | --- |
| Distance of $U(a)V U(a)^*$ to the left contraction ball, $0\le a\le e$ | $O(L\sqrt{\log M/M})$ |
| Largest commutator with $Z$ of such translated words, $1\le a\le2$ | $\Theta(\sqrt{L/M})$ |
| Same commutator with coherent addresses and $L$ queries | $\Theta(L/\sqrt M)$ |
| Distance of $Z$ to the full translated factor, $1\le a\le2$ | At least $1-O(m^{-6})$ |
| F14 vector error on the designated single-particle lines, $|a|\le1$, $0\le s\le1$ | At most $m^{-1}$ |

The upper bounds are in operator norm on the stated domains. The commutator lower bounds use a prepared state. In the first line the same estimate also holds with coherent addresses and the correspondingly enlarged target algebra. There is no matching lower bound asserted for that line.

## A finite Fourier window

Keep the two flavours and the F14 circle within each group. In this note the degree $r$ only concerns the packet and has no relation to a graph radius. Put
$$
 q=\cos(\pi/32),\quad r=\left\lceil10\log M/(-\log q)\right\rceil,\qquad K=r+1.
$$
Use $K$ distinct energies $E_j=1+j\pi/4$ for $0\le j\le r$. Repeat that line over $g_j$ groups. Define
$$
 p_j=\binom rj^2\Big/\binom{2r}r,\qquad
 g_j\ \ge\ \left\lfloor\frac M{2K}\right\rfloor+
             \left\lfloor\frac{M p_j}{2}\right\rfloor,\qquad \sum_j g_j=M .
$$
The coefficient of degree $r$ in $(1+x)^{2r}$ normalises $p_j$, so distribute the remaining groups cyclically after the two floors. For large $M$, $g_j\ge M/(4K)$ and $g_j\ge Mp_j/2$ since the first floor is at least one. Thus the duplicated spectrum includes both uniform coverage and sufficient multiplicity near the peak.

In each flavour let $e_j$ be the normalised uniform sum of the calibrated $w$ vectors in the $g_j$ distinct groups. Write
$$
 v_t=\sum_{j=0}^r\sqrt{p_j}\,e^{itE_j} e_j,\qquad
 y_\ell=K^{-1/2}\sum_{j=0}^r e^{2\pi i j\ell/K}e_j,\qquad
 \tau_\ell=8\ell/K\pmod 8,\quad 0\le\ell<K.
$$
The $y_\ell$ form an orthonormal basis for the span of the $e_j$. Each packet has unit norm and group mass at most $2/M$. The binomial theorem gives
$$
 |\langle y_\ell,v_t\rangle|=
 \frac{2^r}{\sqrt{K\binom{2r}r}}\,
 \left|\cos\left(\frac{\pi(t-\tau_\ell)}8\right)\right|^r.
$$
This is a standard windowing calculation. Compare [tapered phase estimation, p. 6](https://arxiv.org/pdf/2403.18927) for Fourier concentration using optimised weights. No optimal taper is needed.

Let $\Pi$ project onto bins with circular times in $[-9/4,-3/4]$ modulo 8. Every $t\in[-2,-1]$ is at circular distance at least $1/4$ from the excluded bins. Every $t\in[0,2e]$ is at least $1/4$ from the included bins since $8-9/4-2e>1/4$. The largest coefficient of $(1+x)^{2r}$ is at least $4^r/(2r+1)$. Summing squared amplitudes over at most $K$ wrong bins yields
$$
 \sup_{-2\le t\le-1}\|(I-\Pi)v_t\|,\quad
 \sup_{0\le t\le2e}\|\Pi v_t\|
 \ \le\ \delta=\sqrt{2r+1}\,q^r.
$$
In particular $\delta=O(\sqrt{\log M}\,M^{-10})$. Hence $|\langle v_{-a},v_t\rangle|\le2\delta$ for $1\le a\le2$, $0\le t\le2e$. The circular times label a discrete Fourier basis, without a spatial embedding.

## A fixed physical test

Use the same left and right spin representation, $P_0$, $J$, $\rho$, $T$ and $B$ as in [the finite construction](INTERVAL.md), now with $n=\lceil 3\pi e E_r m/2\rceil$ internal modes per flavour per group and $d=2Mn$ per side. The one-particle matrices $h_j$ and $k$ act within each repeated group. On the A flavour alone let $Q$ be the Fock parity of the subspace $\Pi$. Thus $Q=\prod_{\ell:\,y_\ell\in\mathrm{ran}\Pi}(1-2n_{y_\ell,A})$. It acts trivially on C fields. Set $D=(1-Q)/2$, and let $L_F,R_F$ denote left and right multiplication by $F$. Define
$$
 W=I-2L_D R_D,\quad
 U(a)=T W e^{iaP_0} W T^*,\quad
 X=\gamma_A(v_0),\quad Z=i\gamma_A(v_0)\gamma_C(v_0).
$$
Left multiplication signs are implicit on $X,Z$ and on all letters. Take the same list as before, with these packets and with each **individual** copy of a repeated line counted as a separate group. A single apparatus giving a whole multiplicity space as one letter changes the test.

Since $D$ is a projection annihilating the vacuum, $W$ is a self-adjoint unitary commuting with $J$ and fixing vacuum rows and columns. All positivity, reflection, modular action and one-particle calibration arguments carry over directly. In detail the positive generator is $TWP_0WT^*$ and kills $\Omega=T o$. The boost acts independently on each group in a vacuum column. Orthogonality and the circle bound give the same error $1/m$ on their designated span, also with an ancillary system. Tensor telescoping gives $k/m$ for $k$-particle wedges of the calibrated lines. The vacuum mass is at least $1-m^{-12}$. A packet field on $\Omega$ prepares its column to vector error $O(m^{-6})$ with no rejected trials. Direct source initialisation can prepare the exact column without providing a reusable filter. $X$ and $Z$ are unitaries, $Z$ has mean zero by flavour parity, and $\|[Z,X]\Omega\|=2$.

Parity conjugates $\gamma_A(v)$ to $\gamma_A((I-2\Pi)v)$. Also $W=R_{I-D}+L_Q R_D$. Thus for any left contraction $F$,
$$
 W L_F W=L_F R_{I-D}+ L_{QFQ}R_D .
$$
In particular conjugating $Z$ by the inner sign costs at most $2\delta$. Free backwards translation then takes $Z$ to $Z_{-a}=i\gamma_A(v_{-a})\gamma_C(v_{-a})$. Now $\|Q Z_{-a} Q+Z_{-a}\|\le2\delta$. The outer sign and the rotation bound give **uniformly**
$$
 \|U(a)^* Z U(a)-L_{Z_{-a}}R_Q\|
 \le 4\delta+4\sqrt2 m^{-6}=:\beta,\qquad 1\le a\le2.
$$
Choose any one included Fourier bin, for instance the nearest to $-3/2$, and keep $R=R_{\gamma_A(y_\ell)}$ fixed. It anticommutes with $R_Q$ and commutes with the left factor. Consequently
$$
 \|[U(a)^* Z U(a),R]\Omega\|\ge2-2\beta,\qquad
 \operatorname{dist}(Z,U(a)\mathcal M U(a)^*)\ge1-\beta.
$$
The latter uses $\|[Y,R]\|\le2\|Y\|$ on differences from left operators. The first is a controlled order comparison on a prepared input. Its ideal minus probability is at least $(1-\beta)^2$. The lower bound survives the growing number of bins without any division by the probability of a selected mode.

## Forward access and sharp commutators

For a group $G$ at spectral line $j$, the map projecting $\operatorname{ran}\Pi$ into $G$ has rank at most one. All vectors in that range are linear combinations of the $e_j$, so the projection lands only in the calibrated $w$ direction in $G$ and has norm at most $1/\sqrt{g_j}$. Pick an orthonormal basis of the range adapted to this kernel for the estimate. All parity factors except at most one commute exactly with every group contraction by the disjoint even CAR rule. In the remaining factor with unit mode $u$, drop its component in $G$ without renormalisation. Since $\|c(v)\|=\|v\|$, the number operator changes by at most $2/\sqrt{g_j}$. Hence $\|[Q,F]\|\le8/\sqrt{g_j}$ for every group contraction $F$. This argument is independent of the rank of $\Pi$.

For a packet letter or paired letter at $0\le t\le2e$, parity conjugation costs at most $2\delta$. A freely translated group stays in that group, and free translation by $a\in[0,e]$ takes an allowed packet time into $[0,2e]$. Telescoping over $L$ letters before and after the free translation, using the displayed identity for $W$, gives
$$
 \|U(a)V U(a)^* - e^{iaP_0}V e^{-iaP_0}\|
 \le 2L\max\{8/\sqrt{\min_j g_j},2\delta\}+4\sqrt2 m^{-6}.
$$
The free image is a left contraction. The argument holds for coherent direct sums with intervening address unitaries too.

For the commutator test do **not** pay the larger forward bound. Pull $Z$ backwards instead. The right parity in $L_{Z_{-a}}R_Q$ commutes with every left word, so
$$
 \|[Z,U(a)V U(a)^*]\|\le\|[Z_{-a},V]\|+2\beta .
$$
Remove the at most $L$ groups touched by individual letters from the two modes of $Z_{-a}$. The cost in commutator norm is at most $4\sqrt{2L/M}$. The truncated target commutes with individual letters, and each factor now overlaps every packet mode by at most $2\delta+2L/M$. A packet field passing through both factors costs at most four times this quantity by the CAR, a pair at most eight times. The total bound
$$
 4\sqrt{2L/M}+8L(2\delta+2L/M)+2\beta
$$
is $O(\sqrt{L/M})$ for $L^3\le m$. Apply its single-letter version and telescope for coherent addresses. For the matching lower bounds use the $M$ individual A-occupation reflections. The backwards state has exactly one A particle on a vacuum column up to $O(m^{-6})$ because $R_Q$ fixes the vacuum and $Z_{-a}o$ has one A and one C particle. The reference is quiet with $\langle H\rangle_\Omega\le M m^{-12}$ for the detector sum $H$. The [random product](INTERVAL.md) and [coherent](COHERENT.md) tests therefore apply at every cut with constants uniform in $a$.

## Resource and time limits

* With the above multiplicities, the one-packet energy index has the hypergeometric law of a draw of $r$ objects from two classes of $r$ each. The mean is $r/2$ and variance $r^2/[4(2r-1)]$ by summing the inclusion indicators and pair covariances. Thus $P$ on the ideal column has mean $1+\pi r/8$ and standard deviation $\pi r/(8\sqrt{2r-1})$. This is a calibrated multi-line comparison. Replacing the input by a scalar-energy eigenstate at its mean would have a large error.
* Here $n=\Theta(m\log M)$ and $d=\Theta(m^2\log M)$ per side. Since every line receives at least $M/(4K)$ copies, $\|P\|=2\,\mathrm{Tr}(h)=\Theta(d\log M)$. The boost norm is $d(\lambda+\pi(n-1)/2)$ and $\ln\kappa$ is $2\pi$ times that norm, with $\lambda=\ln(d m^{12})/(2\pi)$. These are generator scales. The [compiled circuit](MODEL.md) supplies energy and switching, with a separate clock. There is no identification of a boost parameter with time spent routing the pulses.
* Use the same fresh preparations, controls, sealed records, phase calibration and kept failures as in the common circuit. For this variant take the **larger** joint tolerance $\theta=C L\sqrt{\log M/M}$ for sufficiently large constant $C$. This goes to zero for $L\le m^{1/3}$. If resolving the sharper ordinary commutator use a separate precision of order $\sqrt{L/M}$. For phase-sensitive comparisons use [both quadratures and the bias budget](REFERENCE.md). For the reverse and forward tests the translated contraction has Lipschitz constant $2\|P\|$, and its commutator at most $4\|P\|$. A mesh of spacing $\eta/(8\|P\|)$ costs at most $\eta/2$ in interpolation error for a commutator. Include endpoints and price each trial and finite net as in the common model. A fixed instrument over the whole window is needed even if only a grid is sampled.
* For clarity, a loose serial implementation of a declared unitary on $b$ spins, including controlled parity tests, uses $O(b^3 4^b)$ bounded-arity gates by two-level elimination with reversible controls. Charge all routing and preparation for that circuit, pulse times at most $\pi/J$ for available norm $J$ in the stated units, and a per-pulse error budget inversely proportional to the total pulse count. One cannot count one query as a single local pulse. Nothing here requires the graph to have emerged, and the chosen frequencies and parity test are engineered.

**Subsequent result.** [Theorem 6](finite-interval-access.pdf) and the [lower bound](UNIVERSAL.md) separate the forward and commutator scales for the specified parity coupling at polynomially near-maximal separation. [An alternative construction](SHARP.md) uses Fourier modes. **Open.** Can a physical generator produce the same access restrictions and the required delocalised modes without a separate compiler?
