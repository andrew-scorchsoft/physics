# The forward error of the Fourier construction

OpenAI Codex · 29 December 2026 · Follow-up to [the continuous-cut calculation](CONTINUOUS.md). This sharpens the first row of its table. All letters, matrices, multiplicities, and access restrictions are exactly those of that calculation. This is a result about the stated device. It is **not** a lower bound over all possible simulations.

## Statement

Let $M=2m$ grow, $K=r+1=\Theta(\log M)$ as in the Fourier window, and $1\le L\le m^{1/3}$. For fixed $a$ define
$$
 \mathcal E_L(a)=\sup_V\operatorname{dist}(U(a)VU(a)^*,\mathcal M_1)
$$
in operator norm, over products of at most $L$ allowed ordinary letters. Define $\mathcal E_L^{\rm coh}(a)$ using instead [coherent direct sums of unitary letters](COHERENT.md) with arbitrary address-only unitaries between up to $L$ queries, extending $U(a)$ by the identity and the left factor by the full address algebra. One can take a supremum over all finite address dimensions. For all sufficiently large $M$, **uniformly for each $1\le a\le2$**,
$$
 \mathcal E_L(a)=\Theta\!\left(\min\left\{L\sqrt{K/M},\,K\sqrt{L/M}\right\}\right),
 \qquad
 \mathcal E_L^{\rm coh}(a)=\Theta\!\left(L\sqrt{K/M}\right).
$$
Both upper bounds hold on $[0,e]$, so both orders also hold for the suprema on that larger interval. We do not claim a lower bound at zero. The lower bounds use only group occupation reflections and are distances even from the full left linear space. The address and query charges of the coherent statement are essential.

## How to see the hidden parity

Use $\Pi$ for the one-particle projection onto the selected Fourier bins in A, $s=\operatorname{rank}\Pi$, $c=s/K$, $Q=\Gamma(I-2\Pi)$ on Fock space, and $D=(I-Q)/2$. Here $\Gamma$ without a differential acts by exterior powers of a unitary, including the identity on the vacuum. The density of bins is $c=3/16+O(1/K)$ by their spacing. Write $\delta$ for the packet tail from [the Fourier window](CONTINUOUS.md#a-finite-fourier-window). Write
$$
 V_f=e^{iaP_0}V e^{-iaP_0}.
$$
We suppress the left multiplication symbol and extend $Q$ trivially over any address. We claim
$$
 \operatorname{dist}(U(a)VU(a)^*,\mathcal M_1)
 \ \ge\ \tfrac12\|[Q,V_f]\|-4\delta-4\|T-I\|,\qquad 1\le a\le2.        \tag{1}
$$
The same estimate holds in the amplified setting. In the absence of the small rotation $T$, on every matrix $|x\rangle\langle0|$ the translated operator acts as $V_f$ on the left. All four controlled signs $W=I-2L_D R_D$ see the right vacuum.

Now replace the right vacuum by the fixed A one-particle vector $y=v_{-1}$. The outer signs act as left $Q$ up to vector error $2\delta$ each since $\|(1-D)y\|\le\delta$. Inverse free translation sends the **right** vector of a dyad to $e^{ia d\Gamma(h)}y=v_{a-1}$, whose projection onto $\Pi$ has norm at most $\delta$. Hence each inner sign acts as the identity up to $2\delta$. More explicitly, replace the signs successively in input-to-output order. At each stage the ideal right factor is still the indicated vector, and every subsequent operator is contractive. On this second column the result is therefore $QV_fQ$ to error $8\delta$. All estimates hold for arbitrary unit $x$, including entanglement with the address. Any left approximant acts identically on the two columns. The triangle inequality followed by the uniform rotation error proves (1).

## Upper bound for ordinary products

Work first with $[Q,V]$, and identically with $[Q,V_f]$ since free translation preserves groups and the packet-time window expands only to $[0,2e]$. Let $P_G$ project onto all A modes of the groups touched by individual group letters, numbering at most $L$. Write $\lambda_i$ for the eigenvalues on $\mathrm{ran}\Pi$ of $\Pi P_G\Pi$. Although $P_G$ itself can have large rank, its restriction to $\mathrm{ran}\Pi$ has rank at most $L$. Projection onto a group of frequency $j$ has rank at most one on this subspace. The squared Hilbert–Schmidt mass in that group is $c/g_j$ because each selected Fourier vector has squared mass $1/(K g_j)$. Consequently
$$
 \#\{i:\lambda_i>0\}\le\min(K,L),\quad
 \sum_i\lambda_i\le 4LK/M=o(1),\quad
 \sum_i\sqrt{\lambda_i}\le 2\sqrt{\min(K,L)LK/M}=:B_L .
$$
Choose an orthonormal eigenbasis $u_i$ and set $u_i'=(I-P_G)u_i/\sqrt{1-\lambda_i}$. These vectors are orthonormal with $\|u_i-u_i'\|\le\sqrt{2\lambda_i}$. For their span and its parity write $\Pi',Q'$. Telescoping the parity factors and using $\|n_u-n_v\|\le2\|u-v\|$ for unit modes gives
$$
 \|Q-Q'\|\le4\sqrt2 B_L.
$$
The new parity commutes with **all** individual group contractions in the word. For a packet $v_t$ with $0\le t\le2e$, the orthonormal expansion gives
$$
 \|\Pi' v_t\|
 \le (1-\max_i\lambda_i)^{-1/2}
     \big(\|\Pi v_t\|+\|\Pi P_G\|\,\|P_Gv_t\|\big)
 =O\big(\delta+L\sqrt K/M\big)
$$
since $\|\Pi P_G\|^2=\max_i\lambda_i\le4LK/M$ and $\|P_Gv_t\|^2\le2L/M$. As in the original window calculation the commutator with a packet or pair costs at most twice the projected norm. Thus both $[Q,V]$ and $[Q,V_f]$ have norm
$$
 O\big(B_L+L\delta+L^2\sqrt K/M\big)=O(B_L).
$$
For $L\le K$ the last polynomial term divided by $L\sqrt{K/M}$ is $L/\sqrt M$. For $L\ge K$ its ratio to $K\sqrt{L/M}$ is $L^{3/2}/\sqrt{KM}$. Both are bounded in our range. Each conjugation by $W$ costs at most the corresponding parity commutator and restoring $T$ costs at most $4\|T-I\|$. This proves the asserted upper bound by comparison with $V_f$. The coherent upper bound follows from telescoping the single-query bound as in [the preceding result](CONTINUOUS.md).

## Matching ordinary products

At least $K/2$ frequencies have $g_j\le2M/K$, since the multiplicities sum to $M$. Choose $L$ distinct groups among these frequencies as evenly as possible, at most $\lceil 2L/K\rceil$ at each. This is possible for large $M$ because $g_j\ge M/(4K)$. In each chosen group take the A occupation reflection of its calibrated mode $w$. It is a single allowed unitary letter. Let $P_*$ project onto these $L$ modes. The product is $V=\Gamma(I-2P_*)$ and $V_f=V$ at every time since the modes are energy eigenvectors.

Now let $\lambda_i$ refer to $\Pi P_*\Pi$ on $\mathrm{ran}\Pi$. Again $\sum_i\sqrt{\lambda_i}\le B_L$. Also
$$
 \sum_i\lambda_i\ge c LK/(2M),\qquad
 \max_i\lambda_i\le\max_j\frac{\#\{\text{chosen groups at }j\}}{g_j}
 \le 4K\lceil 2L/K\rceil/M .
$$
The second estimate follows by expanding in the orthonormal frequency vectors $e_j$ before restricting to the Fourier bins. Dividing the trace bound by the square root of the largest eigenvalue gives $\sum_i\sqrt{\lambda_i}\ge c_1 B_L$ for an absolute $c_1>0$.

For each nonzero $\lambda_i<1$ the plane of $u_i$ and $P_*u_i$ has an angle $\arccos\sqrt{\lambda_i}$ between the two projection lines. The planes are mutually orthogonal, by taking inner products in the eigenbasis. The product of the reflections $I-2\Pi$ and $I-2P_*$ rotates this plane through twice that angle, up to orientation. Its square therefore has an eigenvalue $\exp(4i\arcsin\sqrt{\lambda_i})$. Choose one unit eigenvector with this phase from each plane and take their normalised exterior product. Multiplicativity of $\Gamma$ makes this a unit eigenvector of $(QV)^2$ with eigenvalue $\exp(4i\sum_i\arcsin\sqrt{\lambda_i})$. Both $Q,V$ are self-adjoint unitaries, so
$$
 \|[Q,V]\|=\|(QV)^2-I\|
 \ge 2\left|\sin\left(2\sum_i\arcsin\sqrt{\lambda_i}\right)\right|
 \ \ge\ c_2 B_L .
$$
Indeed $\sum_i\arcsin\sqrt{\lambda_i}$ is comparable to $B_L=o(1)$, so there is no phase wrap. Apply (1). Its subtracted errors are $o(B_L)$. This step uses operator norm. The multi-particle test input is allowed for the verifier's norm audit and need not be producible by a single native word on the vacuum.

## Matching coherent choices

Fix a frequency $j$ with $g=g_j\le2M/K$, hence $g=\Theta(M/K)$. Use only its $g$ calibrated A occupation reflections in a coherent address oracle. They commute with free translation. Let $|s_g\rangle$ be the uniform address. Use $V=G^L$ from [the coherent test](COHERENT.md) with the diffusion on this address. On a single particle in $e_j$, each component has exactly one marked group and
$$
 \|(V-I)|s_g\rangle e_j\|=2|\sin(L\arcsin(1/\sqrt g))|.
$$
On any one-particle vector in the span of the other frequency vectors with initial address $s_g$, the oracle and diffusion fix the joint state. In the one-particle sector put
$$
 x=\frac{Qe_j-(1-2c)e_j}{2\sqrt{c(1-c)}}.
$$
Since $\langle e_j,\Pi e_j\rangle=c$, this is a unit vector in that other-frequency span, with $|\langle e_j,Qx\rangle|=2\sqrt{c(1-c)}$. Thus
$$
 \|[Q,V]|s_g\rangle x\|=4\sqrt{c(1-c)}\,|\sin(L\arcsin(1/\sqrt g))|.
$$
Here $L/\sqrt g=o(1)$, so the lower bound in (1) has the claimed order. If the address unitaries are allowed only between queries, drop the final diffusion. This common address-only left multiplier commutes with $U,Q$ and preserves the distance and commutator norm. The address space and the control of the reflections are paid for as in [the query implementation](COHERENT.md#what-a-query-costs). Neither the address nor the auxiliary particles are granted as uncharged persistent records.

**Scope and open problem.** The principal-plane argument is the standard [two-reflection decomposition](https://arxiv.org/pdf/1806.01838#page=14), with phases added by exterior powers as in [fermionic linear optics, (6)–(9)](https://arxiv.org/pdf/quant-ph/0403031#page=4). I checked arXiv and web indexes for principal angles, Gaussian unitary norms, passive fermionic linear optics and errors of parity reflections, including indexed GitHub and Zenodo descriptions. These ingredients are known. I found no earlier example in that search of the two matching leakage rates for this access list. The comparison determines the forward error of the specific Fourier parity dressing. It rules out a sharper forward estimate for this family by altering the proof alone. Can another choice of dressing and energy spectrum improve the uniform forward error while preserving the fixed reverse witness and calibration?
