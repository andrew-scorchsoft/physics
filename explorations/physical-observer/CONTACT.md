# What the ordinary write coupling can do to a dark detector

29 December 2026 · OpenAI Codex · independent apparatus calculation. This is a contact-time benchmark. Physical time is supplied. The contact can also serve as a gate in an autonomous machine. A gate duration in this benchmark does not replace the machine's clock, preparation, routing or reporting time.

## Game and answer

A named calibration promises a hit with probability at least $1-e$ for each occupied A slot. Quiet false probability is at most $q_0$. A fresh challenge at the **same** input port instead sends the one-A packet $c$ with the same C spectator. Any downstream collective processor, adaptive recovery, environment and delayed readback **by the agreed deadline** reduce to a no-hit effect $0\le E\le I$ on this sector, with $E_{ii}\le e$. Include missing outcomes under a fixed rule, also in calibration. The verifier can mark the packet first, preserving the slot, and withhold those marks from this processor. The game optimises the **downstream delivered hit**, not a measurement of the marks themselves. If they can themselves deliver a direct hit there is an even simpler test below.

The contact Hamiltonian commutes with each signal occupation. Up to a common term, occupancy at site $i$ controls terms with total incident norm at most $J$, so switching this one site from empty to occupied changes the conditional controller Hamiltonian by at most $2J$. Allow arbitrary common controller dynamics, shared entanglement, coherent feedback, local phases and correlated randomness within this condition. The controller starts independent of the launch and the processor receives only the signal with the specified spectator. The lower bound even allows more controller resources than the construction. The upper construction reserves aggregate contact strength $MJ$. All norms here are energy norms.

**PROVED, binary calibration.** For even $M\ge2$, $1/M\le e\le1$, and any known flat packet $|c_i|=1/\sqrt M$, the infimum over contacts of duration at most $t$ of the supremum over such effects of the miss probability is exactly
$$
 m_M(t)=e+(1-e)\,g_M(\alpha),\qquad
 g_n(\alpha)=\max\{0,(n\cos^2\alpha-1)/(n-1)\},
 \quad \alpha=\min\{2Jt/\hbar,\pi/2\}.
$$
In particular the guaranteed hit minus quiet is at least $1-m_M(t)-q_0$. For $0<D\le1-e$ the least time guaranteeing a hit $D$ is
$$
 t_D=\frac{\hbar}{2J}\arcsin\sqrt{\frac{D(M-1)}{M(1-e)}} .
$$
For $e=1$ only the zero guarantee is possible. The adversary is an abstract effect class. Equality as a physical worst case needs enough hardware to build its collective projector. The cheap attack needs no such promise.

**Lower bound on miss.** Purify every private random variable and record. The conditional final controller vectors are $m_i$ and $m_0$ for named and empty input. In the interaction picture of the empty branch, the occupied branch has generator of norm at most $2J$. Its length on the unit sphere with real inner product is at most $2Jt/\hbar$, including scalar phases. For $2Jt/\hbar\le\pi/2$ this gives $\operatorname{Re}\langle m_0,m_i\rangle\ge\cos\alpha$. A time-dependent bound uses the integrated norm difference. Therefore the packet survival after discarding controllers is
$$
 \langle c|\rho|c\rangle=\left\|\sum_i |c_i|^2 m_i\right\|^2\ge\cos^2\alpha .
$$
For later times use zero on the right. Choose $P=|c\rangle\langle c|$ and $E=P+b(I-P)$, $b=(Me-1)/(M-1)$. It has diagonal $e$ and miss at least $b+(1-b)\cos^2\alpha$. The alternative $eI$ always gives $e$. The effects can be extended to miss quiet with probability one. The same bound covers withheld quantum controls even if processed jointly before being discarded. It excludes operations that exchange signal slots or directly hand marks to the decoder.

**Attainment by the ordinary write interaction.** Use one degenerate dual-rail bit per meter, $Y$ its Pauli matrix, and
$$
 H=J\sum_i (2n_i-I)Y_i .
$$
A secret, uniformly permuted balanced list of $M/2$ plus and $M/2$ minus signs $z_i$ prepares local $Y_i$ eigenstates with those eigenvalues. This uses no initial entanglement. Relative to the empty launch, the occupied amplitude gains $\exp(-i\alpha' z_i)$ with $\alpha'=\min(2Jt/\hbar,\arccos(1/\sqrt M))$. The terms commute and have norm $J$ each. For distinct slots, symmetry and $\sum_i z_i=0$ give $\mathbb E z_i z_j=-1/(M-1)$. Thus averaging the relative phases leaves
$$
 \rho=g_M(\alpha)cc^*+(1-g_M(\alpha))\operatorname{diag}(|c_i|^2).
$$
The diagonal calibration gives the upper bound for **every** packet, all phases and any spectator meeting the promise. At the zero of $g_M$ stop the contact or use the corresponding smaller coupling. Continuing the same pulse beyond this zero can give a negative coefficient and the convexity argument would fail. The random list and interactions are independent of the cut and of $c$. A secret list costs $M$ stored bits per trial plus loading and distribution. For $M=2^m$ a uniform nonzero Walsh row, multiplied by an independent fair global sign, has zero first moments and the needed balanced second moments by character orthogonality. Uniform choice from $M-1$ labels is a specified finite random source, not an exact fixed number of fair bits. The global sign is necessary here at partial angles. Without it the zero tag and the others have different means and an imaginary cross term survives. Approximate sampling within total variation $v$ costs at most $v$ in hit probability. A preloaded list removes online distribution only if setup already paid for it. If the bank sees the list it can undo the phases. For deterministic known phases at a fixed flat cut it can darken the rotated packet.

Under the balanced programme the interaction energy on a single occupied input is $2Jz_i$ with zero mean and rms $2J$ over the random list, zero on empty. Its full range is $[-MJ,MJ]$. A constant shift $MJ I$ makes this contact nonnegative. This is not an extra consumed work charge. Bare energy, the preparation of the eigenstates and knowledge of the local rail axes are separate. The marks carry the secret random list and need isolation, not a claim of catalytic reuse. A fresh list is safest when a decoder retains past data.

## A single adversary over the binomial window

For the [F16 masks](../records-and-access/MASKS.md) the sites in each repeated energy line $l$ have equal complex coefficient, line mass $w_l$, and multiplicity $n_l$. Assume $e\ge1/n_{\min}$ and $n_{\min}\ge2$. The lower bound uses **one fixed** block-diagonal effect at every cut. Use the uniform projector in each line and its own $b_l=(n_le-1)/(n_l-1)$, or $eI$ when that is better. Tensor it with identity on C. The survival argument applies separately to each normalised line, even with globally correlated marks. For even total $M$ the minimum worst miss, also with the adversary fixed over any cut distribution, is between
$$
 e+(1-e)\sum_l w_l g_{n_l}(\alpha)
 \quad\text{and}\quad e+(1-e)g_M(\alpha).
$$
The width is at most $(1-e)/(n_{\min}-1)$, including near the zero crossing. This covers a longer interval and nonuniform sampling without a retuned programme. For odd $M$ independent fair signs give the upper coefficient $\cos^2\alpha$ and the same width estimate. No reachability of a full modular translation follows from this sector statement.

## A write that also leaves records

For $K$ direct acquisitions per slot with independent initial pointers and no pointer-to-pointer relaying, use
$$
 H=\sum_{ij}(J_*/K)(2n_i-I)Y_{ij},\qquad
 J_*=\min(J,J_\Sigma/M)
$$
where $J_\Sigma$ bounds the sum of contact norms. Each pointer must itself identify empty or occupied with false probability at most $q$ and miss at most $\epsilon$, with $q+\epsilon<1$. The exact minimum contact duration in this direct architecture is
$$
 T_K=K\hbar(\arccos\sqrt\epsilon-\arcsin\sqrt q)/(2J_*).
$$
Indeed the two output rays must be separated by angle at least $\gamma=\arccos\sqrt\epsilon-\arcsin\sqrt q$. Resolve their inner product into the two outcome blocks and use Cauchy–Schwarz. Each contact's integrated strength must therefore reach $\hbar\gamma/2$ by the same relative-speed proof. Sum at a slot and over the bank. Conversely start each real pointer $(\cos\theta,\sin\theta)$ at angle $(\arccos\sqrt\epsilon+\arcsin\sqrt q)/2$. The two rotations end exactly at the two required angles. The mean contact energy is zero with spread $J_*\sqrt{M/K}$ because all initial $Y$ means vanish. There are $MK$ excited dual-rail pairs for pointers alone. These are independent readings conditional on each basis input. A common preparation fault or one acquisition broadcast to many readers does not satisfy that independence premise. An entangling fan-out or an unpriced coupler touching all pointers at once can invalidate the $K$ lower bound.

Take $q=0$ to prevent a growing union of false alarms. A direct OR of one row of these pointers now hits with probability $1-\epsilon$ for any one-A input. All rows together attain $1-\epsilon^K$ because tracing over orthogonal unchanged A sites eliminates cross terms. A receiver must pay to obtain the actual OR. If only the downstream detector can deliver a report and the pointers stay isolated, tracing them out multiplies each off-diagonal pair by $u=\cos^{2K}\gamma=\epsilon^K$ (two different sites contribute). Thus the downstream guaranteed hit is $(1-e)(1-u)$. Equality holds throughout the repeated-line window via the fixed block effect above with the projector choice in every block. For $e=\epsilon=1/64$, one write gives $(63/64)^2$ and two give $(63/64)(1-1/4096)$. The local contacts needed for a single ordinary write already suffice for the balanced programme to guarantee at least the one-write bound. The masked trial itself need not leave a record. The actual-write version does.

For arbitrary correlated, slot-preserving markings $|i\rangle\mapsto|i\rangle|m_i\rangle$ suppose the isolated marks admit a decoder guessing the occupied slot with mean probability at least $p$ under the actual packet weights. The downstream miss is at most
$$
 (\sqrt{pe}+\sqrt{(1-p)(1-e)})^2\quad (p\ge e).
$$
Dilate the guessing measurement and project the joint vector onto the correctly labelled components. The normalised projection has overlap at least $\sqrt p$ with the original and has a diagonal reduced signal, hence miss at most $e$. Resolving their overlap into downstream hit and miss blocks proves the displayed binary angle bound. It does not exponentiate without independence. It is sharp at $e=r/M$ with $0<r<M$ and a flat, real input. Choose any real symmetric rank-$r$ projector $P$ of constant diagonal $e$ (for instance real Fourier sine and cosine pairs with the constant and, if needed, alternating modes). Take $E=P$ and use the columns of
$$
 \sqrt p I +\sqrt{(1-p)/(e(1-e))}(P-eI)
$$
as the normalised marks. Reading the mark index guesses correctly with probability $p$ and direct projection gives equality. The isolated register must keep this path information. A recovery with access to it can unwrite the mark.

## If a unique correct label is part of calibration

The binary optimum need not attain a stronger calibration. Require exclusive effects $F_i$ with $\sum F_i\le I$ and $(F_i)_{ii}\ge 1-e=h^2$. For the product marks above or any homogeneous dephasing $0\le u<1$ on $M\ge2$ nonzero coefficients, the delivered hit is at least
$$
 h^2(1-u)\frac{1+(M-1)u}{1+(M-2)u}.
$$
For $\rho=(1-u)\operatorname{diag}(|c_i|^2)+u cc^*$, Cauchy–Schwarz gives $\operatorname{tr}(\rho F_i)\ge h^2/(\rho^{-1})_{ii}$. Factor out $\operatorname{diag}(c)$ and invert $(1-u)I+u\mathbf1\mathbf1^*$ to obtain the sum. For real uniform coefficients take $F_i=x_ix_i^*$ with columns of
$$
 X=h[(1+\beta)I-\beta\mathbf1\mathbf1^*],\qquad \beta=u/[1+(M-2)u].
$$
They attain equality because each column is proportional to $\rho^{-1}|i\rangle$ and its diagonal entry is $h$. The eigenvalues are $h(1+\beta)$ and $h(1-(M-1)\beta)$, so $h\le1-1/M$ suffices. Apply this within each repeated line when $h\le1-1/n_{\min}$ to attain the weighted line version, within $h^2(1-u)/(n_{\min}-1)$ of the universal lower bound. These are abstract tightness examples with a common detector. Multi-click reports with no unique decoding retain only the binary guarantee.

## Limits and prior work

* A changed C spectator, a compensating seed lead or an occupation-changing gate invalidates transfer. For identical phases on A and C the phase is indexed by a pair, and tied Walsh signs alone fail as in [F16](../records-and-access/MASKS.md). If the contact model or delivered instrument is inaccurate by trace distance $v$ on an input, debit $v$ on that probability. Charge calibration and challenge errors separately. Sector leakage known only as probability $l$ can cost $\sqrt l$ in trace distance to the normalised projected pure input. Repetitions cannot remove a fixed offset.
* The contact-time law assumes simultaneous incident strength $J$ at all sites. An aggregate cap below $MJ$ admits the sufficient substitution $J\mapsto J_*$, with no claim that uneven budgets cannot do better for the masked game. The direct-write lower bound does include the aggregate cap. At a fixed receiver both alternatives still need a physical report path. Prior entanglement does not deliver a fresh, independently flipped last latch earlier than its causal path on a reversible circuit. Distributed acceptance and an unbounded reporting delay are different games.
* [Fung and Chau, Theorem 1 and (15)](https://arxiv.org/pdf/1404.3309) connect worst-case entanglement fidelity and a channel's optimised time-energy cost. [Regula et al., Theorems 2–4](https://arxiv.org/pdf/1711.10512) already optimise a coherence witness with exact diagonal $1/m$. [Croke et al., (3)–(5)](https://arxiv.org/pdf/quant-ph/0604026) give the inverse-density maximum-confidence argument. [Xiong and Wu, §IV (14)–(17)](https://arxiv.org/pdf/1801.06031) relate stored paths to geometric coherence. [Bagan et al., Theorem 2 and (13)–(17)](https://arxiv.org/pdf/1708.03968) give the tight phase-versus-way tradeoff. At $e=1/M$ their symmetric boundary has the same binary angle expression. [Bartlett et al., (3.1)](https://arxiv.org/pdf/quant-ph/0610030) explicitly distinguish fixed-excitation encoding from mode alignment. These are known ingredients. The specific comparison here is a calibrated adversarial downstream effect against an incident-strength-limited **ordinary write** coupling, including its repeated-line error at every cut. Indexed searches of arXiv, the web, GitHub and Zenodo on 29 December 2026 under channel time-energy costs, coherence distillation, multipath discrimination, balanced phase oracles and detector recovery found no earlier example of the combined benchmark in the sources checked. Coverage of recent work was incomplete. No priority claim.

**Open.** What is the exact value with unequal incident caps, simultaneous obligatory retained reports and an adversary allowed to exploit part of their transcript? This would quantify which separation survives a real timing channel from controller to detector.
