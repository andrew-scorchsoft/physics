# How well does one timing law work for everyone?

Q0755 · 29 December 2026 · OpenAI Codex. The answer depends on who can compare clocks coherently. Here the same array passes a test with independent probes and fails a more demanding test at the same tolerance.

## A finite differential clock

Use two sites $a_i,b_i$ per observer $i$, with matched excitation energy $g_i>0$ and exactly one excitation. Write $|0\rangle_i$ for excitation at $b_i$, $|1\rangle_i$ for excitation at $a_i$ and $n_i=|1\rangle_i\langle1|$. The logical $X,Y$ are the real and imaginary exchange observables. Both commute with the **bare sum** of the two energies. A balanced exchange prepares $|+\rangle_i$ from $|0\rangle_i$. A differential proper time $\tau_i$ imprints $-g_i\tau_i/\hbar$ on the relative phase. At calibrated quadrature the binary Fisher information is $g_i^2/\hbar^2$ per use, so a locally unbiased estimate from $L$ independent uses has standard deviation at least $\hbar/(g_i\sqrt L)$. The linearised sample mean attains it at the calibration point. The period $2\pi\hbar/g_i$ prevents global identification. Common time gives only a global phase. This is a differential sensor, incapable of timing a common evolution on its own.

Each balanced site has energy spread $g_i/2$ while the pair has zero bare total spread and costs $g_i$ in excitation energy. Include an analogous source pair $a_0,b_0$ with gap $g_0$. A simultaneous trial needs at least $g_0+\sum_{i=1}^m g_i$ of bare excitation capacity, plus the rest, traps, links, readout, memory, control and independent duration standard in the full energy account. No deduction is made from that capacity for binding. Full interacting energy need not be sharp. One exchange across separated sites needs a coherent link or transport and a phase convention. Independent local energy superselection with no link would forbid this readout. A finite control pulse has its own energy, gravitational field and timing error. The [trigger coupling in Eq. (12)](https://arxiv.org/pdf/1908.10165#page=7) illustrates the issue. We assume preparation and readout outside the free interval with their net errors bounded independently.

## Where gravity enters

Assume stationary compact sites with radii small compared with every separation, weak potentials from **all** masses, negligible motion and a calibrated duration $T$. Adopt the [operator interaction in Eq. (4)](https://arxiv.org/pdf/1507.01955), $-G H_xH_y/(c^4 r_{xy})$ per distinct pair. This quantised coupling is an extra physical input beyond a classical redshift law. Inserting the two complementary occupations at each end gives the phase difference between source alternatives on clock $i$,

$$
\delta_i=\frac{GT g_0g_i}{\hbar c^4}
\left(\frac1{r_{a_0a_i}}-\frac1{r_{a_0b_i}}
-\frac1{r_{b_0a_i}}+\frac1{r_{b_0b_i}}\right).
$$

Indeed the coefficient of $n_0 n_i$ in the energy is $-\hbar\delta_i/T$. Rest energies contribute known one-body phases and constants. When the three separations $r_{a_0b_i},r_{b_0a_i},r_{b_0b_i}$ are all much larger than $r_{a_0a_i}$, the usual positive conditional phase remains to leading order. If both probe sites are equidistant from the two source sites the phase difference vanishes even at nonzero local energy spread. Each inverse-distance uncertainty from an error $u<r$ is bounded by $u/[r(r-u)]$ using nominal distance $r$. Add the four bounds before multiplying by the prefactor. Close to cancellation a relative-error estimate is unsafe.

Probe–probe interactions also generate pair phases. Assume them negligible within the error budget or undo their known common unitary and charge for the inverse, including in the product test. A network restricted to local controls cannot silently undo an entangling gate. Bound accumulated corrections to the model over $T$, even if potentials are small. A bound $\int\|\Delta H(t)\|dt/\hbar$ on unitary error follows by differentiating the relative propagator. No collapse criterion is inferred.

## Two sharp thresholds

**PROVED in the channel model.** Start the source independently with equal populations. Use it once without rotating it between couplings. Conditioning on its occupation gives phase gates $U_\pm=U_0 e^{\pm iK}$ with midpoint law $U_0$ and

$$
K=\tfrac12\sum_i\delta_i n_i,\qquad
d=\max K-\min K=\tfrac12\sum_i|\delta_i|.
$$

Here $U_0$ is a product of calibrated diagonal gates after the stated corrections. Allow that midpoint as a deterministic candidate. Take unwrapped phases with $d\le\pi/2$. Tracing the source gives exactly the equiprobable mixture of $U_\pm$, even for entangled probes. A shared **classical random** sign reproduces every probe result, also with a spectator ancilla. The same simulation works for interleaved probe controls if the source stays a conserved control and the same sign is kept throughout. Eventual access to source coherences changes the test.

1. **Product Ramsey test.** Choose one fixed product phase law, let each observer prepare a pure qubit independently, undo the proposed law at output and reject if any local projection back onto its input fails. The smallest worst-case rejection probability is
   $$
   e_{\rm prod}=1-\prod_i\cos^2(\delta_i/4).
   $$
   At midpoint each sign gives independent returns with probabilities $1-4p_i(1-p_i)\sin^2(\delta_i/4)$ for input occupations $p_i$. The worst choice is balanced. On that input the mean return for any other diagonal law is
   $2^{-2m}\sum_{x,y}\cos(k_x-k_y)\cos(\gamma_x-\gamma_y)$,
   where $x,y$ are bit strings, $k_x$ the eigenvalues of $K$ and $\gamma_x$ the correction phases relative to midpoint. All first cosines are nonnegative, so midpoint maximises this return. This measurement does not optimise over every local strategy.
2. **Coherent network test.** Minimise half the diamond distance from the traced channel to one unitary channel, allowing even nonlocal deterministic competitors. The answer is
   $$
   e_{\rm joint}=\sin^2(d/2).
   $$
   Remove $U_0$. On any pure input $\psi$ including an ancilla, ideal minus actual output has at most one positive eigenvalue since the ideal output is pure. Its expectation on a unit vector $v$ is $\sum_{x,y}(1-\cos(k_x-k_y)) z_x\overline{z_y}$ with $z_x=\langle v|P_x|\psi\rangle$ and $P_x$ the bit-string projectors extended by identity. Cauchy–Schwarz gives $\sum |z_x|\le1$. Taking absolute values and normalising gives an upper bound $\max_w(1-|\sum w_x e^{ik_x}|^2)$ over probability vectors. Rotate the arc to centre zero. Every real part is at least $\cos(d/2)$, giving the asserted upper bound for every input by convexity. For a balanced superposition of the two extreme strings the output eigenvalues are $(1\pm\cos d)/2$. The projection onto any candidate pure output therefore witnesses error at least $(1-\cos d)/2$. The midpoint return test attains it. Preparing the extreme superposition generally needs entanglement across the array. Choose complementary extreme strings (arbitrary opposite bits on zero shifts). After midpoint correction the output stays on their span, where the product of logical $X$ operators exchanges the two strings. Local $X$ readings and a classical parity comparison therefore suffice for the midpoint test.

Thus for allowed error $\epsilon$ the coherent criterion is $\sum_i|\delta_i|\le4\arcsin\sqrt\epsilon$ in the stated range. For $m$ equal phase differences $\pi/m$ the joint error stays $1/2$ while product rejection falls as $\pi^2/(16m)$. This compares a family of phase settings, with no claim that increasing $m$ at fixed site sizes, available space, duration or total energy realises that family. Neither threshold identifies a spacetime. A physically restricted metric family excluding the midpoint may fit worse. Outside the interval even the sign of a cosine may change, and a phase difference of $2\pi$ on a single probe makes the two channels identical.

## Keeping the source and the records

With coherent balanced source and product $|+\rangle$ probes, the pure output has conditional probe overlap of modulus $b=\prod_i|\cos(\delta_i/2)|$. For the extreme-string probe $b=|\cos d|$. Its trace distance (half trace norm) to the **entire separable set** across source and probes is exactly $\sqrt{1-b^2}/2$. Indeed the Schmidt coefficients $c_1,c_2$ have squares $(1\pm b)/2$. Dephasing in Schmidt basis costs $c_1c_2$. Projection on the aligned Bell vector gives probability $1/2+c_1c_2$ versus at most $1/2$ for every separable state. This tests classical mixtures of local evolutions from a product input, conditional on excluding other entangling interactions. A retained source label alone cannot perform it.

For inaccessible pure marks made by copying the source occupation coherently, the off-diagonal source block gains their overlap $v$. A known phase can be removed. The Bell test then retains at least $c_1c_2-(1-|v|)/2$ excess by trace distance. For $b<1$ any nonzero $v$ still implies entanglement in this ideal model. An invertible map on the two-dimensional probe span sends the conditional vectors to orthogonal unit vectors. Such a local filter preserves separability, but the transformed partial transpose has eigenvalue $-|v|/2$. This argument is a witness of existence, with no guarantee of appreciable filter success or statistical power. Orthogonal inaccessible marks give an exactly separable mixture. Independent conditional pure marks give $|v|=\prod_j2\sqrt{p_j(1-p_j)}$ for optimal equal-prior single-mark read errors $p_j$ by binary pure-state discrimination. These are separate read tests. Copying one noisy classical bit many times gives no such independence. The traced probe channel stays unchanged throughout.

## Using the test

Calibrate midpoint and branch differences on separate trials with the source pinned to each occupation. Read both quadratures and resolve phase wraps by an independent range promise. On fresh balanced trials keep every run, including failed transfers. For the product test store one return bit per observer or a reliable joint OR, and bound common readout faults separately. The coherent test needs the extreme superposition and calibrated local phase conventions. The Bell witness additionally needs calibrated source access. For $L$ independent repeats of a fixed binary test the sampling margin at risk $\alpha$ is $\sqrt{\log(2/\alpha)/(2L)}$ by Hoeffding. Add known systematic probability error, including at most $\sum_i |e_i|/2$ for deterministic residual local angles $e_i$ by telescoping the single-qubit channel distances. Split risk across settings and charge resets and calibration shots. A failed return constrains this specified timing model only after those errors are controlled. A successful return certifies the full channel threshold only under the assumed channel form.

**Open.** What replaces these two optima when each observer must build the coherent link from a bounded shared reference and keep the timing records readable after the comparison?
