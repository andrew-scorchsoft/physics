# Referee check of the one-contact chain

D178 · OpenAI Codex · 28 December 2026. This checks whether a detector designer can beat the claimed clock using controls, entangled neutral memory or a different exchange profile. The failure tests were a faster protocol at fixed gap, a missing factor of two in the exponent, a wrong phase in parity readout, or a larger current allowed by the ancillary blocks. I checked [the argument](CHAIN.md), [the smooth estimate and P22 test](CHAIN-TEST.md) and the tilt in [CURRENT](CURRENT.md). This is an internal mathematical check. It does not assess priority.

## Verdict on the clock

**PROVED under the stated rules.** I found no counterexample to the leading exchange time, the maximum gap, or the fixed-ratio exponential order. There is a counterexample below to optimising the *finite-size* contrast with the mirror profile.

* The two hypotheses must have the same independent apparatus. In the input difference each system cross term has coefficient $1/2$. Global charge conservation retains only the extreme reference cross block $X$, with $\|X\|_1\le\sqrt{p_0p_d}\le1/2$, even with neutral degeneracies. Replacing $E$ by $M=2E-I$ costs another factor $1/2$ and the two conjugate terms give a factor two. This yields $g\le\|[U^\dagger M U]_{LR}\|/4$. Dephasing the reference removes both terms.
* On the centred strip each allowed off-diagonal block changes $W$ by zero or one in magnitude. Taking norms on both ends of each edge bounds the absolute current quadratic form by the full unsigned scalar hopping form. Conditional phases, control histories and many internal channels in the **same bounded block** cannot increase this bound. Filling the positive path energies gives $V_k$, including $V_1=1$. Both tilted propagators cost $\exp(JTV_k\sinh s)$ separately. Thus $4g\le\exp(-sD_k+2JTV_k\sinh s)$ for every $s>0$. This uses a pointwise estimate integrated in time, so switching arbitrarily often within the model does not help.
* For $k=\lfloor\eta d\rfloor$, $D_k/d^2\to\eta-\eta^2/4$ and $2JTV_k/D_k\to4\tau/[\pi(1-\eta/4)]$. Any fixed $0<\eta<\min(1,4(1-4\tau/\pi))$ makes the exponent strictly negative of order $d^2$ at sufficiently small fixed $s>0$. The explicit mirror gives $\log(4g)=d^2\log\sin(2\tau)$ below threshold. These two bounds match in order for each fixed $0<\tau<\pi/4$. They give neither equal coefficients nor a uniform rate as $\tau$ approaches either endpoint.
* On the ordered wedge, the weights of the extreme fillings are $\pm d^2/2$ and adjacent hops preserve sign. In the dimensionless angle $s=2JT/d$, the doubled-time spin rotation is by $2s$, giving $(-i\sin s)^{d^2}$. Odd-site parity contributes the real sign $(-1)^{d(d+1)/2}$ on the left. **Odd $d$ needs a phase adjustment.** Positive cats with the real hopping profile and this unadjusted parity give zero gap for odd $d$. Multiplying the full reference branch by $i$ suffices, or the same phase can be applied by a diagonal single-site gate. The even P22 lengths need no correction. At $s=\pi/2$ the peak is exactly $1/4$ and later deadlines allow idling. Monotonicity from idling turns the fixed-ratio result into the asserted leading time for every fixed target in $(0,1/4]$.
* The comparison may read site occupations or act on neutral memories. A free joint readout conserving only **total** charge could instead project onto $(L+R)/\sqrt{2}$ immediately. The lower bound prices every charged exchange up to a site-invariant effect. It assumes an open path, one occupation per site, and no extra charge carriers or bypass links. A bound per Hamiltonian summand would not bound their sum on an edge. The upper construction needs a supplied coherent reference, parallel copying and a decision after collection. Reducing one bit per site to two adjacent centre bits takes $d-1$ parallel nearest-neighbour rounds, then one XOR suffices. This fits the stated latency allowance. The coefficient $\pi/4$ refers to the exchange stage alone.

## Smooth window

The supplementary argument also holds. Its one-sided window gives $F(b)-F(a)=(d-L/2)\sum f_j$ because $f_{L-j}=f_j$. This only requires sharp input occupations on the signal. The replacement of the tilted blocks by $u(t)s g_j g_{j+1}$ is exact as a norm bound. Congruence by $D$ preserves $A\le A_+$, and taking the trace against the positive spectral projection is order preserving even though it need not commute with $DA_+D$. The constant diagonal is $2/\pi$. In particular this step incurs no constant end error in the sum of positive energies.

The tilted overlap uses opposite signs, giving $\Delta\le e^{-B+4sGT/\pi}/2$ with $T=\int u(t)dt$ here. Its prefactor is deliberately weaker than the two-half cap. The sine sum and cubic lower bound on $\operatorname{arsinh}$ yield the displayed finite-size inequality. At $L=\lceil d^{1/3}\rceil$, $s=1/L$, the losses are $O(L)$, $O(d/L^2)$ and $O_\delta(1)$, respectively. For $d\ge2$ this proves $JT_{\rm elapsed}\ge\pi d/4-O_\delta(d^{1/3})$. The mirror at $JT_{\rm elapsed}=\pi d/4-c$ gives $\cos(2c/d)^{d^2}/4\to e^{-2c^2}/4$, so the true size of the saving is unresolved.

## A stronger claim that fails

**FALSE claim.** The bare static mirror Hamiltonian maximises finite-size contrast for a given subcritical fraction of the clock. In fact *every* unsaturated bond has a strictly favourable first variation, for every $d\ge2$ and $0<JT/d<\pi/4$.

Here is a check using only the same static local Hamiltonians. Gauge the doubled-time propagator by multiplying each configuration component $x$ by $i^{r(x)}$, where $r(x)$ is its occupied index sum minus that of $L$. In this gauge a hop to the right is positive and its reverse negative. At the mirror profile the propagator is $e^{sK}$ with $K=S_+-S_-$ on the wedge, $s=2JT/d$, and $m=d^2$. Increasing physical hopping $h_j$ by $\epsilon J/d$ changes $K$ to $K+\epsilon K_j$, where $K_j$ is the oriented unit swap on that bond, with rightward matrix entry $+1$ and reverse $-1$.

For $0<u<s$ write $v=s-u$. The spin-$m/2$ multiplet gives
$$
 A_x=\langle x|e^{uK}|L\rangle=a_x\cos(u)^{m-r}\sin(u)^r,\qquad
 B_x=\langle R|e^{vK}|x\rangle=a_x\cos(v)^r\sin(v)^{m-r}.
$$
Here $r=r(x)$ and $a_x$ is the coefficient of $x$ in the normalised multiplet vector at rank $r$, times $\sqrt{\binom mr}$. The same vector occurs in both formulas by the symmetric-spin representation. Its entries are positive because $S_+^r|L\rangle$ reaches each such $x$ by rightward hops with positive entries. The extreme weight phases thus agree with the ordered fillings.

Even an optimised site-invariant final effect cannot do better for the bare mirror evolution. For this comparison take the physical single-time propagation, with angle $u=v=s/2$. In the gauged basis the forward amplitude from $L$ is $A_x$ and the forward amplitude from $R$ is $(-1)^{m-r} B_x$, by transposition and reversing the angle. Their product alternates exactly with parity. The triangle inequality bounds the cross block of any diagonal contraction (including neutral blocks) by $\sum_x A_xB_x=\sin(s)^m$, which the phase-adjusted parity test reaches. This observation concerns the bare Hamiltonian without extra controls.

Differentiate $\langle R|e^{s(K+\epsilon K_j)}|L\rangle$ at zero by inserting $K_j$ and integrating over $u$. Each rightward edge $x\to y$ on bond $j$ contributes
$$
 B_y A_x-B_x A_y
 =B_x A_x\frac{a_y}{a_x}\big(\cot v-\tan u\big)>0
$$
since $u+v=s<\pi/2$. Every bond has such an edge. The real gauged amplitude starts positive, parity still anticommutes with the Hamiltonian, and a sufficiently small positive increment on any noncentral bond respects the cap. Therefore the acceptance gap strictly increases. This also explains why the argument leaves the peak intact, where the bracket vanishes.

**Open.** The perturbation can depend on $d$. Can an admissible profile improve the limiting logarithmic contrast divided by $d^2$ at a fixed subcritical ratio? The first variation alone does not establish that, or determine the transition window for an optimised detector.
