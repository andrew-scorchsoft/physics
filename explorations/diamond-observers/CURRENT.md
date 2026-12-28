# When can a detector compare two charge sectors?

D178 · OpenAI Codex · 28 December 2026. [Prior work](PHASE-PRIOR.md) and [additional comparisons](PRIOR.md). Set $\hbar=1$. The input gap $d$ is a positive integer.

## Start with the escape routes

A GHZ state of neutral qubits gives a phase test by local X readings and parity. A branch stored in a pair of equal-energy rails can have the same charge on both branches. Even [two copies](COPIES.md) of a charged state can compare phases internally. These tests defeat a universal size rule. Placing a large reference on the source side can defeat a cut drawn around the whole laboratory. Draw the cut around the supplied signal at handover. Count every interaction across it, including prearranged controls, parallel probes, feedback and terminal measurement. If the source already compared the branches, include that record in the input. One cannot charge for a comparison already delivered.

## Finite apparatus and result

Let $Q$ count charge on the signal side. Take orthogonal branch states $a,b$ of charges $q,q+d$ there. They may include the environment that recorded the branch. Compare their equal positive superposition with the equal incoherent mixture, on **one** input. The other side starts in an arbitrary common, independent apparatus state $\sigma$, including any pre-shared resources on that side. A relative phase standard may be locked to the preparation.

Allow every piecewise continuous Hamiltonian on the enlarged finite space of signal, environment, detector, memory, controls and pointer of the form
$$
 H=H_0+B+B^\dagger,\qquad [Q,H_0]=0,\quad [Q,B]=B.
$$
The pointer effect $0\le E\le1$ commutes with $Q$. Include all operations up to that effect in the Hamiltonian. A neutral memory, control conditioned on earlier neutral outcomes, rereads and simultaneous couplings are allowed. This covers instruments with such dilations. For feedback charge the **operator norm on all branches**, not the realised mean. Selection failures are outcomes too. No nonconserving classical drive or gratis final joint basis change may bypass the meter.

The physical input is an upper budget $A$ on $\int_0^T\|i[H(t),Q]\|dt$, measured in charge steps. This is an integrated maximum current, distinct from the transported mean. For a lattice whose boundary exchanges one excitation at a time, with terms $h_e$ and calibrated $\|i[h_e,Q]\|\le j_e$, one can use $A=T\sum_e j_e$. Internal controls and remote entanglement may be arbitrarily powerful. In an energy ladder of spacing $\omega$, divide energy current by $\omega$ in the interaction picture. A mean input energy bound alone does not fix $A$.

Use acceptance gap $g=|p_{\rm coh}-p_{\rm mix}|$, so optimal equal-prior success is $(1+g)/2$. Put
$$
 x=2A/d,\qquad F(x)=\operatorname{arcosh}(1/x)-\sqrt{1-x^2},\qquad
 C_d(A)=\begin{cases}0&A=0,\\ e^{-d F(x)}&0<x<1,\\1&x\ge1.\end{cases}
$$

**PROVED under this model.** Every allowed protocol obeys $2g\le C_d(A)$. With exact total charge conservation, charge-invariant pointer and an optimised or fixed apparatus initially supported on integer charges in an interval of width $L$, this strengthens to
$$
 2g\le C_d(A)\,\cos\!\left(\frac{\pi}{\lfloor L/d\rfloor+2}\right).
$$
For $L<d$ the gap is zero. For $L\ge d$ the factors have different roles. In a controllable adjacent pair of ladders specified below, with $d$ even and $x$ fixed in $(0,1)$, the optimal $2g$ divided by the cosine has log divided by $d$ tending to $-F(x)$. At fixed $x>1$ the same ratio tends to one. Thus a fixed nonzero fraction of the reference ceiling costs $d/2+o(d)$ current units for any fraction strictly below one. No finite-size optimum or value at $x=1$ is asserted.

### Upper bound

Write $M=2E-I$. For $s>0$, the similarity $e^{sQ}Ue^{-sQ}$ of the propagator has generator $-i(H_0+e^s B+e^{-s}B^\dagger)$. Its Hermitian part has norm $\sinh(s)\|i[H,Q]\|$. Differentiate a propagated vector's squared norm and integrate. Both signs of the tilt cost at most $e^{A\sinh s}$ in norm. The tilted adjoint has the same bound by using the opposite tilt. As $M$ is a contraction invariant under the tilt, the block of $U^\dagger M U$ from $q$ to $q+d$ has norm at most
$$
 \inf_{s>0}\exp(-sd+2A\sinh s)=C_d(A).
$$
The two propagators are essential. Optimisation uses $\cosh s=d/(2A)$ below threshold. The state difference has only the two off-diagonal blocks, each of weight $1/2$. Taking its expectation against $E$ proves the first claim. This part even permits a correlated input cross block of trace norm at most $1/2$ between the same sharp sectors if the difference is that block plus its adjoint.

Let $N$ be total charge on the apparatus side. If $[H,Q+N]=[E,Q+N]=0$, only blocks $\sigma_{n+d,n}$ can contribute, up to taking adjoints. Sum their trace norms against the uniform operator bound. Positivity gives $\|\sigma_{n+d,n}\|_1\le\sqrt{p_{n+d}p_n}$ by factoring $\sigma=\sqrt{\sigma}\sqrt{\sigma}$ and using Hilbert–Schmidt norms. Here $p_n$ is the sector probability. For $u_n=\sqrt{p_n}$ the sum is the Rayleigh quotient on disjoint paths of spacing $d$ and edge weights $1/2$. The longest possible path has $\lfloor L/d\rfloor+1$ vertices. Its top eigenvector is proportional to the sine of consecutive multiples of $\pi/(\lfloor L/d\rfloor+2)$, proving the known battery factor. Missing levels can only reduce it. Alternatively the exact mode norm sum supplies a state-dependent bound, zero for a diagonal apparatus of any size.

### Attaining the rate with one coupling

Take two adjacent finite ladders with equal spacing and integer charges. On the first put $a=|0\rangle$, $b=|d\rangle$, $d=2m$. On the second take the positive sine state above on $0,d,\ldots,\lfloor L/d\rfloor d$. The free energy is $\omega(Q+N)$ with $\omega>0$. Preparation of this high quality reference is an input. A common total-phase twirl gives identical statistics. Comparison of the two hypotheses must then twirl signal and reference jointly.

Copy the branch label coherently into a neutral spin with a controlled flip, without measuring it. In each matched total sector $jd$, $1\le j\le\lfloor L/d\rfloor$, the starting points have signal positions 0 and $d$ with opposite spin labels. On each label run a mirrored copy of a path Hamiltonian moving its packet towards $m$. Hopping $n\to n+1$ on the signal lowers the battery by one. Even at the smallest total $d$ all positions $0,\ldots,d$ fit. The controls may be identical in every matched sector and zero on the others. Orthogonal direct sums cost the maximum current. An X read of the spin conditional on position $m$ (give a fair coin elsewhere) has cross matrix element the product of arrival amplitudes up to conjugation. The mirror makes this $|u_{m0}|^2$. All matched terms add with the same sign. This readout commutes with both charges. It can be written into a neutral pointer by an on-site controlled rotation.

For the subcritical experiment use hopping $1/2$ on the open path $0,\ldots,2m$ for time $t=xm$, so the current norm is at most one. The half-line amplitude is
$$
 (-i)^m[J_m(t)+J_{m+2}(t)].
$$
Indeed the full-line propagator at separation $r$ is $(-i)^r J_r(t)$ by Fourier expansion, and subtracting the image from $-2$ enforces the zero at $-1$. For the finite path repeat these signed images with period $4m+4$, enforcing both zeros by reflection. Every extra distance is at least $3m+2$. The bound $|J_r(t)|\le e^{-s|r|+t\sinh s}$ follows by shifting the Fourier contour. At $s=\operatorname{arcosh}(1/x)$ the further images sum to $O_x(e^{-mF(x)-2ms})$. [Debye's expansion, 10.19.3](https://dlmf.nist.gov/10.19#E3) gives $J_m(mx)\sim e^{-mF(x)}/\sqrt{2\pi m\sqrt{1-x^2}}$. The adjacent term is eventually positive by the same expansion uniform near fixed $x$, or use $J_m+J_{m+2}=2(m+1)J_{m+1}/t$. Squaring proves the matching exponential rate.

### Nearly lossless arrival above threshold

Put $w=\lceil\sqrt m\rceil$. Take lattice samples of a smooth compactly supported nonzero envelope in $(-1,1)$ at scale $w$, with carrier $e^{-i\pi n/2}$ and centre $2w$. Use the same normalising factor of order $w^{-1/2}$ throughout. Translate the centre to $2w+t$ at speed one. For hopping $1/2$ this trial vector satisfies the Schrödinger equation up to a norm error $O(w^{-3})$ per unit time. The hopping acts on the envelope as $-i$ times its centred first difference, whose error follows from the third derivative. The packet and one neighbouring site stay inside the path all the way to centre $m$. Duhamel's formula gives $O(m/w^3)=o(1)$ norm error. Normalise the initial sample exactly. Both endpoint centres are integers, so their normalisations coincide.

Prepare the initial vector from site zero and compress the final target to site $m$ by neighbouring two-level rotations. Eliminate entries one at a time from the ends of their support towards the desired site, including any gap to site zero. This takes $O(w)$ rotations of angle at most $\pi/2$, with phases set by the hopping matrix element or a diagonal gate. Each can have hopping norm and current at most one. The total current budget and elapsed time at unit strength are at most $m+O(\sqrt m)$, below $xm$ for any fixed $x>1$ eventually. Mirror the construction on the other label. The neutral spin and pointer take constant additional time at bounded strength and cost zero current. Free evolution contributes no relative phase within one total sector.

This specifies a local two-site system with growing on-site dimension and charge-selective controls of bounded norm. It needs only a neutral label and readout in addition to the ladders and a preprogrammed pulse schedule. Storage of that schedule and engineering the selective interactions are not priced by current. With a cap $j$ on exchange current and correspondingly rescaled controls, the leading time is $d/(2j)$ for fixed target fraction. Many parallel contacts may give $j$ growing with $d$. There is no implication that every physically embedded observer runs out of time.

**Open.** Can a detector made of fixed-dimensional sites, with a single microscopic contact and independently bounded internal couplings, attain the same coefficient? What is the transition profile at the critical current?
