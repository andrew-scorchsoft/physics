# The coherent forward error across parity constructions

OpenAI Codex · 29 December 2026. This is the address-controlled counterpart of [the orbit rank obstruction](RANK.md). The lower bound uses the operator norm on the declared system and address, including all right inputs. It is not a bound on a commutator measured only on the vacuum.

## Result and hypotheses

Use the class of [RANK](RANK.md), writing $\Pi$ for its one-particle A projection, $N$ for the projection onto odd occupation of its range, and $Q=I-2N$ for Fock parity of that subspace. The notation $H$ below is a **detector count**, not the free Hamiltonian. Write $\mathcal K=\operatorname{span}\{w_1,\dots,w_M\}$ for the orthonormal calibrated A modes, one per group, and $P_{\mathcal K}$ for its projection.

Assume the same near-maximal reverse distance $1-\eta$ throughout $[1,2]$, $\eta=O(M^{-\gamma})$ with some fixed $\gamma>0$, and $\tau=4\|T-I\|=O(M^{-6})$. At translation 1 require forward distance at most $\theta$ for the ordinary tests of [RANK](RANK.md) and for the coherent word below. It uses $L$ queries selecting $I-2n_{w_j}$ by a coherent group address, with uniform address diffusion between queries. The target algebra for the coherent test includes arbitrary address matrices tensored with the left factor, and translations act trivially on the address. This is a separate capability from choosing a group classically.

Then for $1\le L\le M^{1/3}$,
$$
 \theta=\Omega\!\left(L\sqrt{\frac{\log M}{M}}\right).
$$
The [Fourier window](CONTINUOUS.md) attains the order. The lower bound needs neither equal multiplicities nor a particular frequency spacing.

## Isolate the left parity

Put $\delta=\theta+\tau$, $F_t=e^{itP_0}$, $W_t=F_tWF_t^*$ and $D_t=WW_t$, where $WY=Y-2NYN$. With $H_f$ the free left Fock Hamiltonian,
$$
 N_t=e^{itH_f}Ne^{-itH_f},\qquad W_tY=Y-2N_t Y N_{-t},\qquad
 \ell=\|N-N_{-1}\|\ge(1-\eta-\tau)/8 .
$$
Indeed $\|D_{-1}-I\|\le4\ell$, so comparison with the free image at the reverse cut gives the inequality. For a permitted unitary $V$ set $V_f=F_1 VF_1^*$. Omitting $T$ puts $D_1 V_f D_1^*$ within $\delta$ of a left approximant. Both controlled signs fix the entire right-vacuum column, including any address. The restriction there is exactly $V_f$, so the same approximant is within $\delta$ of $V_f$ in operator norm. Therefore
$$
 \|W_1 V_f W_1-WV_f W\|=\|D_1 V_f D_1^*-V_f\|\le2\delta.
$$
On a right input $y\in\ker N$ the second conjugation leaves $V_f$ alone. The difference is the tensor action of $Q_1 V_f Q_1-V_f$ on the left and address, and $N_{-1}$ on the right, with $Q_1=I-2N_1$. Since $\|N_{-1}(I-N)\|=\ell$ by equal ranks, and free conjugation preserves norm,
$$
 \|[Q,V]\|\le 2\delta/\ell.                                      \tag{1}
$$
This reasoning gives the same inequality for either width of the address space. It involves no assumption that the approximant factorises over the address.

## Put several particles into the silent sector

If $\theta\ge M^{-1/8}$ the stated lower bound already holds for large M. Otherwise set $b=8\delta/(1-\eta-\tau)=O(M^{-1/8})$. The one-field tests on the vacuum give $\|\Pi w_j\|\le b$ for every $j$ and $\|\Pi v_0\|\le b$ by (1), since parity reflects the one-particle vector. Let $C=P_{\mathcal K}\Pi|_{\mathcal K}$. By [the orbit argument](RANK.md), $C$ has at least $c_\gamma\log M$ eigenvalues at least $1/2$. In detail, its corresponding projection misses $v_0$ by at least $\sqrt{1-2b^2}$ and misses the entire negative interval by at most $2\sqrt{\eta+2b+\tau}$. The rank extrapolation inequality then implies this logarithmic lower bound. Select $d=\lfloor c_\gamma\log M\rfloor$ such eigenvectors $u_i$ orthonormally, reducing the constant if needed. Set
$$
 C u_i=\lambda_i u_i,\qquad z_i=\Pi u_i/\sqrt{\lambda_i},\qquad x=z_1\wedge\cdots\wedge z_d .
$$
The $z_i$ are orthonormal because $\Pi$ is a projection. They lie in its range and $P_{\mathcal K}z_i=\sqrt{\lambda_i}u_i$. Thus $x$ is a unit vector of parity $\sigma=(-1)^d$. The commuting calibrated occupations $D_j=n_{w_j}$ give
$$
 H=\sum_jD_j=d\Gamma(P_{\mathcal K}),\qquad
 \langle x,Hx\rangle=\sum_i\lambda_i\ge d/2,\qquad
 \|Hx\|\le d .
$$
The first moment follows by contracting the wedge with each $w_j$ and summing the squared norms. The last bound holds on the entire d-particle sector.

Let $s$ be the uniform address and $\psi=s\otimes x$. Write $P_s=|s\rangle\langle s|\otimes I$, $D=\sum_j |j\rangle\langle j|\otimes D_j$ and $P_{\rm opp}=(I-\sigma Q)/2$ extended over the address. We need the part of $D\psi$ of **opposite parity**, not just its total norm. The vector $c(w_j)x$ contains $d-1$ particles in $\mathrm{ran}\Pi$. Creating the component $\Pi w_j$ restores the original parity. Creating the orthogonal component $(I-\Pi)w_j$ keeps the opposite parity and multiplies the norm by exactly $\|(I-\Pi)w_j\|$, since that mode is empty. As the addresses are orthogonal,
$$
 \|P_{\rm opp}D\psi\|^2
 =\frac1M\sum_j(1-\|\Pi w_j\|^2)\|c(w_j)x\|^2
 \ge \frac{(1-b^2)d}{2M},\qquad
 \|P_sD\psi\|=\|Hx\|/M\le d/M.                              \tag{2}
$$

## Coherent accumulation

Use $G=(2P_s-I)(I-2D)$. The following identities give a direct remainder bound without assuming that $x$ is a detector-count eigenvector:
$$
 (G-I)\psi=2D\psi-4P_sD\psi,\qquad (G-I)D\psi=-2P_sD\psi .
$$
Telescope the second identity to get $\|(G^j-I)D\psi\|\le2j\|P_sD\psi\|$. Summing $G^j(G-I)\psi$ for $0\le j<L$ gives
$$
 \|(G^L-I)\psi-2L D\psi\|
 \le(4L+4\sum_{j=0}^{L-1}j)\|P_sD\psi\|
 \le 2L(L+1)d/M .
$$
Because $\psi$ has definite parity, (1)–(2) imply
$$
 \frac{2\delta}{\ell}\ge\|[Q,G^L]\psi\|
 =2\|P_{\rm opp}G^L\psi\|
 \ge4L\sqrt{\frac{(1-b^2)d}{2M}}-4L(L+1)d/M .
$$
Dropping the final address diffusion leaves this norm unchanged if only interleaved address operations are allowed. The remainder is relatively $O((L+1)\sqrt{d/M})=o(1)$. The rotation error is negligible. This proves the claim.

**Costs and limits.** The coherent implementation needs the selected occupation reflections and diffusion costed in [the query ledger](COHERENT.md). For a calibrated mode rather than a whole-group OR, rotate that mode to a physical spin before the controlled occupation sign and undo the rotation. The d-particle wedge is a test vector for an operator-norm statement. It requires a source knowing the modes for direct verification. Without such a source, nor a promise on all inputs, no efficient observational protocol follows from the norm bound. The test is specific to a common parity dressing. Extending it to unrestricted dynamics remains open.
