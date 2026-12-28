# A slower threshold with one spin per site

D178 · 28 December 2026. [Search](CHAIN-PRIOR.md) and [simulation protocol](../../registry/predictions.toml), P22 frozen at 1620fd58. This tests whether the [growing ladder apparatus](CURRENT.md) gives a spin experimenter the right time. The contact alone misses the need to keep refilling neighbouring sites.

## The task

An open chain of $2d$ two-state sites carries charge $n_j\in\{0,1\}$ at each site. The first $d$ sites are the signal. Compare the equal positive superposition of empty and full with its mixture. The other $d$ sites are an independently prepared reference, phase-aligned when coherent. Allow arbitrary neutral ancillas and apparatus entanglement independent of the input. The only off-diagonal matrix elements between occupation strings are **one adjacent exchange** $10\leftrightarrow01$, of block norm at most $J$ per allowed pair of strings, with all neutral indices inside the block. Diagonal blocks are unrestricted Hermitian operators. Controls may vary in time. This even grants nonlocal neutral processing. With equal energy spacing $\omega$, the exchanges conserve bare energy.

Take $T$ to be the time for which exchanges are available. Count all charged couplings, including those of embedded devices. Records, coherent controls and comparison may be dilated as in CURRENT. After time $T$ allow every operation preserving all site occupations, with a neutral pointer. The final binary effect commutes with every $n_j$. Count all outcomes. Denote by $g_d^*(T)$ the supremum acceptance gap, optimising the reference too. Additional charged reservoirs or links are excluded. The attaining protocol uses only static local exchanges and site readout.

**PROVED.** Write $\tau=JT/d$. For fixed $0<\tau<\pi/4$ the optimal gap is $\exp[-\Theta_\tau(d^2)]$. For $\tau\ge\pi/4$ the exact optimum is $1/4$. Thus any fixed positive gap up to $1/4$ needs $(\pi/4+o(1))d/J$ exchange time. The optimal subcritical rate function remains open. The ladder apparatus has leading time $d/(2J)$ for a fixed fraction strictly below its ceiling. Both allow peak charge current $J$ at the contact.

## All strategies below threshold

Set $J=1$ by rescaling time. Only two configurations contribute to the input difference after discarding coherences between different total charges. They are
$$
 |L\rangle=|1^d0^d\rangle,\qquad |R\rangle=|0^d1^d\rangle.
$$
Indeed the reference has only one pair of charges spaced by $d$. Its corresponding block has trace norm at most $1/2$ by positivity. For $M=2E-I$ as in CURRENT, this gives
$$
 g\le \tfrac14\|\langle L|U^\dagger M U|R\rangle\|\le\tfrac14 .
$$

Choose $k$ consecutive bonds centred as closely as possible on the middle bond, $1\le k\le d$. Put $Q_j=\sum_{a=1}^j n_a$ and $W=\sum_{j\ {\rm chosen}}Q_j$. Its eigenvalue difference on $L,R$ is
$$
 D_k=\sum_{j\ {\rm chosen}}(d-|j-d|)=kd-\lfloor k^2/4\rfloor.
$$
Every exchange changes $W$ by zero or one in absolute value. The instantaneous norm of $i[H,W]$ is bounded by the largest eigenvalue of the unsigned adjacency matrix for allowed swaps on the chosen segment of $k+1$ sites. Expand a vector into occupation strings and replace each neutral component by its Euclidean norm. The absolute quadratic form is bounded by the scalar adjacency quadratic form on this vector of norms. Sites outside the segment only repeat the blocks. No free-particle assumption on $H$ enters.

On each fixed particle count the comparison matrix is a sum of copies of the single-particle path adjacency acting on antisymmetric tensors. In the ordered occupation basis an allowed nearest hop has no reordering sign and a hop into an occupied site is zero. The path sine modes have eigenvalues $2\cos(\pi a/(k+2))$ for $1\le a\le k+1$. Fill the positive ones for the largest possible sum
$$
 V_k=\sum_{a=1}^{k+1}\max(0,2\cos(\pi a/(k+2)))=2k/\pi+O(1)
$$
by a Riemann sum. Apply the tilted propagator bound of CURRENT to $W$ and the two states. For every $k$,
$$
 4g\le C_{D_k}(TV_k).
$$
At $\tau<\pi/4$, choose $k=\lfloor\eta d\rfloor$ for small fixed $\eta>0$ so $2TV_k/D_k\to(4\tau/\pi)/(1-\eta/4)<1$. This gives exponential suppression in $d^2$, uniformly over the admitted protocols. See [the second analysis](CHAIN-TEST.md) for the independent argument and a smoother choice of weights.

## A matching experiment

Prepare the reference in the equal superposition of empty and full. Use the known mirror chain with hopping $\sqrt{j(2d-j)}/d$ between $j,j+1$. Its largest hopping is one. Read $M=(-1)^{\sum_j jn_j}$, the product of odd-site Z readings. Every hop changes that parity, so $U^\dagger M U=M\exp(-2iHT)$. The two matched cross terms were initially $1/4$ each. Choose the relative phase of the reference to align the cross matrix element (a real sign already works for even $d$). Then
$$
 g=\tfrac14|\langle L|e^{-2iHT}|R\rangle|=\tfrac14|\sin(2T/d)|^{d^2}.
$$

To verify the last equality the one-particle hopping matrix is $(2/d)S_x$ in the spin $(2d-1)/2$ representation, in order of increasing $S_z$. On the $d$-fold exterior power each generator acts by summing its actions on the factors. The state filling the top $d$ orbitals has weight $d^2/2$, the unique highest weight, and is annihilated by the raising operator. The unique lowest weight is its opposite filling. These lie in a spin $d^2/2$ multiplet, with positive ladder elements in the ordered basis. Realise that multiplet as the symmetric product of $d^2$ spin halves. For rotation angle $4T/d$ the extreme matrix element is $(-i\sin(2T/d))^{d^2}$. This proves the formula, including why P22 needed no phase adjustment for its even sizes. Stop at $T=\pi d/4$ and idle if more time is available. Below threshold at fixed positive ratio the same formula provides the complementary exponential lower bound.

The unlimited comparison after freeze can be replaced by a causal circuit. Copy the odd site values locally into neutral bits in parallel, then accumulate XOR from each end towards the centre by nearest-neighbour gates in at most $d+1$ further rounds. If a local round lasts $t_g$ the extra latency is at most $(d+2)t_g$ including copying, with linear distributed storage. A controlled unitary for each such gate has a Hermitian logarithm of norm at most $\pi$, so a norm cap $\pi/t_g$ suffices. The measurements commute with every occupation. The lower bound applies also to total decision time, but the **sharp** constant is for the exchange stage only. The full circuit gives order $d$ time at fixed nonzero rates. Reference preparation, defining the phase, and neutral processing have separate costs.

**What would break it?** A parallel exchange channel for each site, transporting charge over several sites per hop, or an initial detector correlated with the signal can invalidate the proof. Independent neighbouring reference spins arranged beside each signal site change the graph. Two copies can be a resource as well. The size of the superposition by itself predicts none of these distinctions.

**Open.** Is the exchange-time lower bound sharp inside the transition window when a single output location, finite neutral gate rates and a complete preparation schedule are specified? The [finite-length test](CHAIN-TEST.md) rules out exact mirror optimality before threshold. Does it still attain the best asymptotic logarithmic rate?
